"""`db compare --view phenotype` (Cs3): every listed class ranked by the
phenotype match of its gene.

The scorer is `db trio --hpo`'s (cli/trio_phenotype.load_phenotype, method
ic): a gene scores the information content of the query terms it carries
over that of all the query terms, 0..1, after the term check of `annotations
hpo-check`. A row takes the best score of the genes at its position (the
first symbol on a tie). No new scorer.

The query is --hpo / --hpo-file when typed, else the union of the affected
samples' `hpo_terms` in the compare file. Each affected sample with terms of
its own also gets its own score of the row's gene (`per_sample`, an array:
no JSON object is keyed by a sample id).

Rows of the classes shared, excluded_by_unaffected, near_shared, private and
partial are listed (`other` is counted elsewhere, never listed), each with
its class. `moi_compatible` reads the gene's inheritance modes (gene_disease,
the M11 knowledge of `db rank`) against the affected carriers' genotypes: a
single het in a gene known only as recessive is not compatible. An
incompatible row is ranked after the compatible ones, never dropped.
--hpo-min (0..1) drops the rows scoring below it.

Blocked, never refused: needs_hpo (no HPO gene data), needs_hpo_terms (no
term, or none usable), needs_genes (no gene table), needs_rarity_filter
(no population frequency filter ran: every common variant would be scored).
More than --max-sql-rows candidate rows refuse --view phenotype only; beside
another view the phenotype view is blocked as too_many_variants.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import click

from cli import compare_analysis as ca
from cli import sample_verdict as sv

# the reasons of `moi_compatible`, a closed vocabulary
MOI_REASONS: tuple[str, ...] = (
    "no_gene",  # no gene at the site
    "no_known_mode",  # the gene has no inheritance mode in gene_disease
    "fits_mode",  # a known mode fits the affected carriers' genotypes
    "homozygous",  # every affected carrier is hom-alt: fits any known mode
    "possible_compound_het",  # two het rows of the gene in each het carrier
    "single_het_in_recessive_gene",  # het only, every known mode recessive
    "sex_chromosome",  # chrX: zygosity is not interpreted (null)
    "no_affected_carrier",  # no affected sample carries the row (null)
)


# the HPO scoring methods `db compare --view phenotype` supports
HPO_METHODS: tuple[str, ...] = ("ic", "resnik", "disease")


@dataclass
class PhenotypeInput:
    """The phenotype part of a request."""

    typed: tuple[str, ...] = ()  # --hpo values and @FILE of --hpo-file
    min_score: float | None = None
    method: str = "ic"
    # (sample, HPO ids, problem or None) from the compare file, every
    # sample that has the key (sample_terms_of)
    sample_terms: tuple[tuple[str, tuple[str, ...], str | None], ...] = ()

    @property
    def asked(self) -> bool:
        return bool(self.typed) or self.min_score is not None or self.method != "ic"


@dataclass
class _Ctx:
    phenotype: Any
    per_sample: list[tuple[str, Any]] = field(default_factory=list)


def sample_terms_of(
    doc: dict | None,
) -> tuple[tuple[str, tuple[str, ...], str | None], ...]:
    """(sample, HPO ids, problem) of every compare-file sample with
    `hpo_terms`. Never refuses (the reader is tolerant): a value that is not
    a list, or an entry that is not an HPO id, is left out and named in
    `problem`. An entry is never read as a path (`@FILE` is not an id)."""
    from annotations.loaders.hpo import HPO_ID

    out = []
    for s in (doc or {}).get("samples") or []:
        terms = s.get("hpo_terms")
        if terms is None:
            continue
        if not isinstance(terms, list):
            out.append((s["sample"], (), "hpo_terms is not a list"))
            continue
        good = tuple(
            dict.fromkeys(
                t for t in terms if isinstance(t, str) and HPO_ID.fullmatch(t)
            )
        )
        bad = [t for t in terms if not (isinstance(t, str) and HPO_ID.fullmatch(t))]
        problem = f"not HPO ids, left out: {len(bad)}" if bad else None
        out.append((s["sample"], good, problem))
    return tuple(out)


def has_sample_terms(inp: PhenotypeInput, design: ca.Design) -> bool:
    affected = {design.members[i].sample for i in design.affected}
    return any(t for s, t, _ in inp.sample_terms if s in affected)


def hpo_loaded(method: str = "ic") -> bool:
    """True when the annotation store has the HPO data `method` reads."""
    from annotations.db import AnnotationStoreUnavailable, read_connection

    table = "disease_terms" if method == "disease" else "hpo_gene_terms"
    try:
        conn = read_connection()
    except AnnotationStoreUnavailable:
        return False
    try:
        return conn.execute(f"SELECT 1 FROM {table} LIMIT 1").fetchone() is not None
    except Exception:  # noqa: BLE001 - a store without the table
        return False
    finally:
        conn.close()


def _load(
    values: Sequence[str],
    min_score: float | None,
    method: str = "ic",
    quiet: bool = False,
):
    # db trio first: importing cli.trio_phenotype registers its candidate
    # decorator, which must stay after db trio's other ones
    import cli.db_trio  # noqa: F401
    from cli.trio_phenotype import load_disease_phenotype, load_phenotype

    if method == "disease":
        ph = load_disease_phenotype(tuple(values), quiet=quiet)
        ph.min_score = min_score
        return ph
    return load_phenotype(tuple(values), min_score, method, quiet=quiet)


def _is_disease(phenotype) -> bool:
    return getattr(phenotype, "method", "ic") == "disease"


def _empty_hit(phenotype) -> tuple:
    from cli.trio_phenotype import NO_MATCH

    if _is_disease(phenotype) and getattr(phenotype, "ranking", None) is not None:
        return phenotype.ranking.empty_hit()
    return NO_MATCH


def _hit_better(hit: tuple, best: tuple, disease: bool) -> bool:
    if disease:
        return (hit[0], hit[4]) > (best[0], best[4])
    return hit[0] > best[0]


def _hit_matched(hit: tuple, disease: bool) -> bool:
    if disease:
        return hit[2] is not None and round(hit[0], 6) > 0
    return round(hit[0], 6) > 0


def query(inp: PhenotypeInput, design: ca.Design) -> tuple[list[str], str]:
    """(the query values, "flags" or "compare_file"). Typed values win."""
    if inp.typed:
        return list(inp.typed), "flags"
    affected = [design.members[i].sample for i in design.affected]
    by = {x[0]: x[1] for x in inp.sample_terms}
    terms: list[str] = []
    for s in affected:
        terms += [t for t in by.get(s, ()) if t not in terms]
    return terms, "compare_file"


def _best_gene(phenotype, index, chrom: str, pos: int) -> tuple[str | None, tuple]:
    """(gene, hit): the best-scoring gene at the site, the first symbol on a
    tie (cli/trio_phenotype.Phenotype._site); with no match the first gene
    there, or None."""
    disease = _is_disease(phenotype)
    empty = _empty_hit(phenotype)
    symbols = sorted({g.gene_symbol for g in index.at(chrom, pos)})
    best: str | None = symbols[0] if symbols else None
    best_hit: tuple | None = None
    for s in symbols:
        hit = phenotype.gene(s)
        if best_hit is None or _hit_better(hit, best_hit, disease):
            best, best_hit = s, hit
    return best, (best_hit if best_hit is not None else empty)


def moi_compatible(
    gene: str | None,
    states: Sequence[int],
    design: ca.Design,
    two_het: bool,
    knowledge,
    is_x: bool = False,
) -> dict:
    """{compatible: true|false|null, reason, modes} for one row."""
    from cli.rank_analysis import MODEL_MOI

    if gene is None:
        return {"compatible": None, "reason": "no_gene", "modes": []}
    if is_x:
        return {"compatible": None, "reason": "sex_chromosome", "modes": []}
    modes = sorted(
        {
            r["moi"]
            for r in knowledge.of(gene)
            if r["moi"] not in (None, "unknown", "other")
        }
    )
    if not modes:
        return {"compatible": None, "reason": "no_known_mode", "modes": []}
    carriers = [states[i] for i in design.affected if states[i] in sv.CARRIES]
    if not carriers:
        return {"compatible": None, "reason": "no_affected_carrier", "modes": modes}
    known = set(modes)
    if all(s == sv.HOM_ALT for s in carriers):
        return {"compatible": True, "reason": "homozygous", "modes": modes}
    if known & MODEL_MOI["het"]:
        return {"compatible": True, "reason": "fits_mode", "modes": modes}
    if two_het and known & MODEL_MOI["comphet_unphased"]:
        return {"compatible": True, "reason": "possible_compound_het", "modes": modes}
    if known & MODEL_MOI["hom"] and any(s == sv.HOM_ALT for s in carriers):
        return {"compatible": True, "reason": "fits_mode", "modes": modes}
    if known <= (MODEL_MOI["comphet_unphased"] | {"XLR"}):
        return {
            "compatible": False,
            "reason": "single_het_in_recessive_gene",
            "modes": modes,
        }
    return {"compatible": True, "reason": "fits_mode", "modes": modes}


def _knowledge():
    from cli.rank_analysis import GeneKnowledge, gene_knowledge

    try:
        return gene_knowledge()
    except Exception:  # noqa: BLE001 - a store without gene_disease
        return GeneKnowledge({}, {})


def phenotype_view(
    sess,
    req,
    plan,
    links,
    gnomad_on: bool,
    rarity_on: bool,
    genes_loaded: bool,
    clinvar_blb: dict | None = None,
) -> tuple[dict, dict | None]:
    """(the `phenotype` view, the top-level `hpo` block or None)."""
    from cli import compare_clinvar as cc
    from cli.compare_run import (
        SUMMARY_ROWS,
        CompareError,
        _blocked_view,
        _fetch,
        row_json,
    )
    from cli.trio_analysis import _gnomad_filter
    from cli.trio_output import decorate_rows, open_render

    inp: PhenotypeInput = req.phenotype
    design = plan.design
    method = inp.method or "ic"
    if method not in HPO_METHODS:
        raise CompareError(f"--hpo-method must be one of {', '.join(HPO_METHODS)}")
    if not hpo_loaded(method):
        hint = (
            "load HPO disease data and ontology: `vcfclick annotations "
            "load-gene-disease` and `vcfclick annotations load-hpo-ontology hp.obo`"
            if method == "disease"
            else "load HPO gene data: `vcfclick annotations load-hpo "
            "phenotype_to_genes.txt`"
        )
        return _blocked_view("needs_hpo", hint), None
    values, source = query(inp, design)
    if not values:
        return _blocked_view(
            "needs_hpo_terms",
            "give --hpo HP:nnnnnnn or --hpo-file, or hpo_terms for an affected "
            "sample in the compare file",
        ), None
    if not genes_loaded:
        return _blocked_view(
            "needs_genes", "load gene annotations: `vcfclick annotations load-genes`"
        ), None
    if not rarity_on:
        return _blocked_view(
            "needs_rarity_filter",
            "the phenotype view needs a rarity filter: type --max-af, or give "
            "--gnomad-max-af (gnomAD loaded) or --max-other-alleles",
        ), None
    try:
        # terms from the compare file: the `hpo` block reports unknown_terms
        # and term_check, and stderr notes would name an --hpo nobody typed
        phenotype = _load(
            values, inp.min_score, method=method, quiet=source == "compare_file"
        )
    except click.ClickException as e:
        msg = e.message
        reason = (
            "needs_hpo"
            if any(
                tok in msg
                for tok in (
                    "load-hpo",
                    "load-gene-disease",
                    "disease_ic",
                    "hp.obo",
                    "annotation store",
                )
            )
            else "needs_hpo_terms"
        )
        return _blocked_view(reason, msg), None
    ctx = _Ctx(phenotype)
    per_sample_doc = []
    cache: dict[tuple[str, ...], Any] = {}
    by_sample = {x[0]: x[1:] for x in inp.sample_terms}
    for i in design.affected:  # the column order, whatever the file's order
        sample = design.members[i].sample
        if sample not in by_sample:
            continue
        terms, problem = by_sample[sample]
        entry: dict[str, Any] = {"sample": sample, "terms": list(terms)}
        if not terms:
            if problem:
                entry.update(
                    usable=False, problem=problem, scored_terms=[], unknown_terms=[]
                )
                per_sample_doc.append(entry)
            continue
        if terms not in cache:
            try:
                # quiet: the entry reports unknown_terms itself, and the
                # stderr notes would name --hpo once per term set
                cache[terms] = _load(terms, None, method=method, quiet=True)
            except click.ClickException as e:
                cache[terms] = e.message
        loaded = cache[terms]
        if isinstance(loaded, str):
            entry.update(
                usable=False, problem=loaded, scored_terms=[], unknown_terms=[]
            )
        else:
            entry.update(
                usable=True,
                problem=problem,
                scored_terms=list(loaded.terms),
                unknown_terms=list(loaded.unknown),
            )
            ctx.per_sample.append((sample, loaded))
        per_sample_doc.append(entry)

    min_status = req.values.get("min_status", sv.COMPATIBLE)
    rows = _fetch(
        sess,
        plan,
        ca.SQL_CLASSES,
        mask=None,
        limit=req.max_sql_rows + 1,
        sort=req.sort,
        min_status=min_status,
    )
    if len(rows) > req.max_sql_rows:
        message = (
            f"--view phenotype: more than {req.max_sql_rows} rows carry a variant "
            "of a labelled sample; add a gene list, --max-af or a preset"
        )
        if req.view == "phenotype":
            raise CompareError(message)
        # the view rides along (--view all, or --hpo with another view):
        # the requested views still return
        return _blocked_view("too_many_variants", message), None
    if plan.scope is not None and plan.panel_filter:
        rows = [r for r in rows if plan.scope.contains(r["chrom"], int(r["pos"]))]
    if gnomad_on and rows:
        keys = [
            (r["chrom"], int(r["pos"]), r["ref"], r["alt"], i)
            for i, r in enumerate(rows)
        ]
        kept = {k[4] for k in _gnomad_filter(keys, req.values["gnomad_max_af"])}
        rows = [r for i, r in enumerate(rows) if i in kept]
    if clinvar_blb and rows:
        rows = cc.filter_benign(rows, clinvar_blb)
    from annotations.db import GeneIndex

    index = GeneIndex()
    disease = _is_disease(phenotype)
    n = len(design.members)
    scored = []
    for r in rows:
        gene, hit = _best_gene(phenotype, index, r["chrom"], int(r["pos"]))
        states = tuple(int(r[f"st_{i}"]) for i in range(n))
        scored.append((r, gene, hit, states))
    n_rows = len(scored)
    scored = [x for x in scored if phenotype.keep(x[2][0])]
    # het rows per (gene, affected sample): a second one makes a compound
    # het possible (phase unknown)
    hets: dict[tuple[str, int], int] = {}
    for _, gene, _, states in scored:
        if gene is not None:
            for i in design.affected:
                if states[i] == sv.HET:
                    hets[(gene, i)] = hets.get((gene, i), 0) + 1
    knowledge = _knowledge()
    moi = []
    for r, gene, _, states in scored:
        het_carriers = [i for i in design.affected if states[i] == sv.HET]
        two = bool(het_carriers) and all(
            hets.get((gene, i), 0) >= 2 for i in het_carriers
        )
        moi.append(
            moi_compatible(gene, states, design, two, knowledge, bool(int(r["is_x"])))
        )
    # matched rows first; among them an incompatible mode of inheritance
    # ranks after the compatible ones, so a demoted match still precedes the
    # rows with no match at all
    order = sorted(
        range(len(scored)),
        key=lambda k: (
            not _hit_matched(scored[k][2], disease),
            moi[k]["compatible"] is False,
            -round(scored[k][2][0], 6),
            -(scored[k][2][4] if disease else 0.0),
        ),
    )
    limit = SUMMARY_ROWS if req.view == "summary" else req.limit
    top = order[:limit]
    outs = [row_json(scored[k][0], design, links, plan.scope) for k in top]
    keys = [
        (scored[k][0]["chrom"], int(scored[k][0]["pos"]), scored[k][0]["ref"],
         scored[k][0]["alt"])
        for k in top
    ]  # fmt: skip
    with open_render(None, limit) as render:
        outs = decorate_rows(outs, keys, render) if outs else []
    col = {m.sample: i for i, m in enumerate(design.members)}
    for out, k in zip(outs, top, strict=True):
        _, gene, hit, states = scored[k]
        out.update(phenotype.keys(hit))
        out["phenotype_gene"] = gene
        out["moi_compatible"] = moi[k]
        out["per_sample"] = [
            {
                "sample": sample,
                "carries": states[col[sample]] in sv.CARRIES,
                **ph.keys(ph.gene(gene) if gene else _empty_hit(ph)),
            }
            for sample, ph in ctx.per_sample
        ]
    by_class = [
        {
            "compare_class": c,
            "count": sum(1 for x in scored if ca.SQL_CLASSES[int(x[0]["cls"])] == c),
        }
        for c in ca.SQL_CLASSES
    ]
    hpo = {
        **phenotype.document(),
        "method": method,
        "source": source,
        "per_sample": per_sample_doc,
    }
    view = {
        "count": len(scored),
        "blocked": False,
        "blocked_reason": None,
        "by_class": by_class,
        "n_rows_scored": n_rows,
        "n_matched": sum(1 for x in scored if _hit_matched(x[2], disease)),
        "n_below_min": n_rows - len(scored),
        "n_moi_incompatible": sum(1 for m in moi if m["compatible"] is False),
        "listed": len(outs),
        "truncated": len(scored) > limit,
        "truncated_reason": f"limit {limit}" if len(scored) > limit else None,
        "candidates": outs,
    }
    return view, hpo
