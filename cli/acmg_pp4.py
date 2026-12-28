"""PP4 from the proband's phenotype (`--acmg-pp4-phenotype`, opt-in).

Richards 2015 Table 3 PP4: "Patient's phenotype or family history is
highly specific for a disease with a single genetic etiology". vcfclick
reads it from the proband's HPO terms with the disease similarity `db rank`
scores (annotations/phenosim.py, the LIRICAL-style log10 likelihood ratio
of each gene's best disease, `rank_analysis.hpo_ranking`) and the
gene-disease table `db rank` reads (`rank_analysis.gene_knowledge`).

PP4_Supporting when all four hold for one of the variant's genes:

1. the proband has HPO terms the scorer used;
2. the gene's best disease is linked to it (validity Definitive, Strong or
   Moderate where a validity is loaded for that link, else the link
   itself: HPO / Orphanet annotation), no gene scores higher, and its
   log10 LR is at least FLOOR_LOG10_LR;
3. single aetiology: at most MAX_GENES genes (this one included) score
   within MARGIN_LOG10 of it;
4. the variant's inheritance model fits the disease's mode
   (`rank_analysis.moi_fit`) when both are known.

The floor is on the Kass and Raftery 1995 Bayes-factor scale (JASA 90:773):
log10 above 2 is "decisive". The sweep found it nearly inert on this score
scale: raising it from 2 to 6 moves precision by under 0.5 points at every
margin, because the median top score is 9.17. The margin is measured. It was
chosen on the train split of the Phenopacket Store literature cases (HPO-only
`lr` scores, leave-publication-out) and checked once on the held-out split.
With one gene allowed, margin 1 fired on 2,189 train cases (20.4% causal)
and margin 6 on 258 (49.2% causal). On held-out, margin 1 gave 15.1% causal
and margin 6 34.0%. The drop of 15 points from train to held-out says the
margin is partly fit to train. Tables, method and caveats: docs/BENCHMARK.md,
section "PP4 from the phenotype"; `scripts/pp4_phenotype_sweep.py` repeats it.

The rule computes; it never registers PP4. `cli/acmg_user_evidence.pp4`
calls `evaluate` and keeps the one-assessment rule, the evidence-file
precedence and the CSpec hooks in one place.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

Key = tuple[str, int, str, str]

RULE_VERSION = "pp4-phenotype-2"
FLOOR_LOG10_LR = 2.0  # Kass and Raftery 1995: decisive; the sweep found it inert
# a competing gene within 10**6 is not excluded: set on the train split (precision
# 20.4% at 1.0, 49.2% at 6.0), checked once on held-out (15.1% and 34.0%)
MARGIN_LOG10 = 6.0
MAX_GENES = 1  # single genetic aetiology: this gene alone within the margin
VALIDITY = ("Definitive", "Strong", "Moderate")
SOURCE = (
    "Richards 2015 Genet Med 17:405, Table 3 PP4 (doi:10.1038/gim.2015.30); "
    "phenotype similarity of `db rank` (annotations/phenosim.py); thresholds "
    "on the Kass and Raftery 1995 JASA 90:773 Bayes-factor scale"
)
RULE = (
    "PP4_Supporting from the proband's HPO terms: the gene's best disease "
    f"(validity {'/'.join(VALIDITY)} where loaded, else its HPO annotation) "
    f"scores log10 LR >= {FLOOR_LOG10_LR:g} and no gene scores higher; at most "
    f"{MAX_GENES} gene(s) within {MARGIN_LOG10:g} log10 of it; the variant's "
    "inheritance model fits the disease's mode when both are known "
    f"({RULE_VERSION})"
)
NO_TERMS = "the proband's HPO terms (--hpo)"
CSPEC_MISSING = "the CSpec's PP4 conditions (free text the engine does not read)"


@dataclass(frozen=True)
class PhenotypeEvidence:
    """One run's phenotype for PP4: the proband's scored terms, the rank's
    per-gene hits and gene-disease rows, and the rank models of each
    variant (a singleton's variants have no `db trio` model)."""

    terms: tuple[str, ...] = ()
    excluded: tuple[str, ...] = ()
    hpo_release: str | None = None
    hits: object = None  # rank_analysis.PhenotypeHits, None without terms
    knowledge: object = None  # rank_analysis.GeneKnowledge
    models: Mapping[Key, tuple[str, ...]] = field(default_factory=dict)
    # (log10 LR, gene) of every gene with a disease, highest first
    scored: tuple[tuple[float, str], ...] = ()

    def summary(self) -> dict:
        """The `pp4_phenotype` entry of a run's settings."""
        return {
            "rule_version": RULE_VERSION,
            "floor_log10_lr": FLOOR_LOG10_LR,
            "margin_log10": MARGIN_LOG10,
            "max_genes": MAX_GENES,
            "validity": list(VALIDITY),
            "terms": list(self.terms),
            "excluded": list(self.excluded),
            "hpo_release": self.hpo_release,
        }


def build(
    hpo: Sequence[str] = (),
    excluded: Sequence[str] = (),
    weights: Sequence[str] = (),
    *,
    models: Mapping[Key, Sequence[str]] | None = None,
    hits=None,
    block: Mapping | None = None,
    knowledge=None,
) -> PhenotypeEvidence:
    """The PhenotypeEvidence of a query: scored with `db rank`'s
    `hpo_ranking` unless the caller passes the rank's own `hits` and HPO
    `block` (db case reads them from its rank run)."""
    from cli import rank_analysis as ra
    from cli.acmg_user_evidence import norm_key

    if block is None:
        hits, block = ra.hpo_ranking(tuple(hpo), tuple(excluded), tuple(weights))
    if hits is not None and knowledge is None:
        knowledge = ra.gene_knowledge()
    scored: tuple = ()
    if hits is not None:
        scored = tuple(
            sorted(
                ((float(v[0]), g) for g, v in hits.hit.items() if v[2] is not None),
                key=lambda x: (-x[0], x[1]),
            )
        )
    return PhenotypeEvidence(
        terms=tuple(block.get("observed") or ()),
        excluded=tuple(block.get("excluded") or ()),
        hpo_release=block.get("hpo_release"),
        hits=hits,
        knowledge=knowledge,
        models={norm_key(k): tuple(v) for k, v in (models or {}).items()},
        scored=scored,
    )


def _models(ctx, ev: PhenotypeEvidence) -> list[str]:
    """The variant's inheritance models: the `db trio` models its INH items
    list, else the rank's (a singleton's het / hom / comphet_unphased)."""
    from cli.acmg_user_evidence import norm_key
    from cli.evidence_analysis import INH_CODE

    listed = [
        m
        for m, code in INH_CODE.items()
        if (ctx.items.get(code) or {}).get("met") == MET
    ]
    return listed or list(ev.models.get(norm_key(ctx.key), ()))


def _link_basis(links: list[dict]) -> tuple[bool, str]:
    """(linked, basis) of a gene's rows for its best disease."""
    graded = [r for r in links if r.get("validity")]
    good = sorted({r["validity"] for r in graded if r["validity"] in VALIDITY})
    if good:
        return True, f"validity {'/'.join(good)}"
    if graded:
        return False, "validity " + "/".join(sorted({r["validity"] for r in graded}))
    sources = sorted({r.get("source") or "unknown" for r in links})
    return True, "annotation " + ("/".join(sources) or "phenotype")


def _gene(gene: str, ev: PhenotypeEvidence, models: list[str]) -> dict:
    """One gene's reading: met, not_met with the failed condition."""
    from cli.rank_analysis import moi_fit

    lr, _gap, disease, matched = ev.hits.of(gene)
    out: dict = {"gene": gene, "disease_id": disease, "matched_terms": list(matched)}
    if disease is None:
        return {**out, "met": NOT_MET, "failed": "no_disease",
                "why": f"{gene} has no disease the proband's terms score"}  # fmt: skip
    links = _links(ev, gene, disease)
    name = next((r["disease_name"] for r in links if r.get("disease_name")), None)
    higher = [g for v, g in ev.scored if v > lr]
    near = [g for v, g in ev.scored if v >= lr - MARGIN_LOG10 and g != _canon(gene, ev)]
    out.update(
        disease_name=name,
        log10_lr=round(lr, 4),
        rank_among_genes=len(higher) + 1,
        genes_scored=len(ev.scored),
        competing_genes=near[:10],
        competing_count=len(near),
    )
    linked, basis = _link_basis(links)
    out["link"] = basis
    if not linked:
        return {**out, "met": NOT_MET, "failed": "validity",
                "why": f"{gene}-{disease} {basis}, below Moderate"}  # fmt: skip
    if higher:
        return {**out, "met": NOT_MET, "failed": "not_top",
                "why": f"{len(higher)} gene(s) score higher ({', '.join(higher[:3])})"}  # fmt: skip
    if lr < FLOOR_LOG10_LR:
        return {**out, "met": NOT_MET, "failed": "floor",
                "why": f"log10 LR {lr:.2f} is below {FLOOR_LOG10_LR:g}"}  # fmt: skip
    if len(near) + 1 > MAX_GENES:
        return {**out, "met": NOT_MET, "failed": "heterogeneous",
                "why": f"{len(near)} other gene(s) within {MARGIN_LOG10:g} log10 "
                f"({', '.join(near[:3])}): not a single genetic aetiology"}  # fmt: skip
    fits = [moi_fit(m, links) for m in models]
    modes = sorted(
        {r["moi"] for r in links if r.get("moi") not in (None, "unknown", "other")}
    )
    out["models"], out["disease_moi"] = models, modes
    if fits and max(fits) < 0:
        return {**out, "met": NOT_MET, "failed": "moi",
                "why": f"model {'/'.join(models)} does not fit the disease's mode "
                f"{'/'.join(modes)}"}  # fmt: skip
    out["moi_fit"] = None if not fits or max(fits) == 0 else True
    return {**out, "met": MET, "failed": None,
            "why": f"{gene}: {name or disease} log10 LR {lr:.2f}, top of "
            f"{len(ev.scored)} genes, no other gene within {MARGIN_LOG10:g} log10"}  # fmt: skip


def _links(ev: PhenotypeEvidence, gene: str, disease: str) -> list[dict]:
    """Every gene_disease row of `gene` that reaches `disease`: its own id
    and the ids (MONDO) it is an exactMatch of. `GeneKnowledge.links` stops
    at the direct rows; the validity and mode sit on the MONDO rows of
    GenCC and ClinGen, the phenotype on the hpoa OMIM / ORPHA row, and PP4
    reads both."""
    k = ev.knowledge
    if k is None:
        return []
    return [
        {**r, "via": None if r["disease_id"] == disease else r["disease_id"]}
        for r in k.of(gene)
        if r["disease_id"] == disease or disease in k.xref.get(r["disease_id"], ())
    ]


def _spec(view, action: str) -> dict:
    """`inputs.cspec` as `cli/acmg_cspec._change` writes it."""
    return {"spec_id": view.spec.spec_id, "version": view.spec.version,
            "action": action, "from": None}  # fmt: skip


def _canon(gene: str, ev: PhenotypeEvidence) -> str:
    key = gene.strip().upper()
    return ev.hits.aliases.get(key, key)


def evaluate(ctx) -> dict | None:
    """{met, strength, inputs, missing, reason} of the computed PP4, None
    when the run did not ask for it."""
    ev = ctx.settings.inputs.get("pp4_phenotype")
    if ev is None:
        return None
    base = {"rule_version": RULE_VERSION, "terms": list(ev.terms)}
    view = ctx.settings.inputs.get("cspec_view")
    spec_pp4 = (view.criteria.get("PP4") if view is not None else None) or None
    # a spec that does not use PP4 decides before the HPO terms: no term
    # can make PP4 apply
    if spec_pp4 and not spec_pp4.get("applicable"):
        return {
            "met": NOT_MET,
            "inputs": {**base, "cspec": _spec(view, "not_applicable")},
            "missing": None,
            "reason": f"{view.label}: PP4 is not used by this specification",
        }
    if ev.hits is None or not ev.terms:
        return {
            "met": NOT_EVALUABLE, "inputs": base, "missing": NO_TERMS,
            "reason": "the proband has no scored HPO term",
        }  # fmt: skip
    if spec_pp4:
        return {
            "met": NOT_EVALUABLE,
            "inputs": {**base, "cspec": _spec(view, "conditions_not_read")},
            "missing": CSPEC_MISSING,
            "reason": f"{view.label} defines PP4 with conditions the engine "
            "cannot read; an evidence-file PP4 row applies at the spec's strength",
        }
    models = _models(ctx, ev)
    genes = [_gene(g, ev, models) for g in dict.fromkeys(ctx.genes)]
    inputs = {**base, "genes": genes}
    if not genes:
        return {"met": NOT_MET, "inputs": inputs, "missing": None,
                "reason": "the variant is in no gene"}  # fmt: skip
    best = next((g for g in genes if g["met"] == MET), None)
    if best is None:
        best = min(genes, key=lambda g: g.get("rank_among_genes") or 10**9)
        return {"met": NOT_MET, "inputs": inputs, "missing": None,
                "reason": f"not applied: {best['why']}"}  # fmt: skip
    inputs.update(
        gene=best["gene"],
        disease_id=best["disease_id"],
        log10_lr=best["log10_lr"],
        rank_among_genes=best["rank_among_genes"],
        competing_genes=best["competing_genes"],
    )
    return {"met": MET, "strength": "Supporting", "inputs": inputs,
            "missing": None, "reason": f"phenotype: {best['why']}"}  # fmt: skip


__all__ = [
    "FLOOR_LOG10_LR",
    "MARGIN_LOG10",
    "MAX_GENES",
    "RULE",
    "RULE_VERSION",
    "SOURCE",
    "PhenotypeEvidence",
    "build",
    "evaluate",
]
