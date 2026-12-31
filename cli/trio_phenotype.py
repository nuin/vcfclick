"""`db trio --hpo`: score each candidate by the phenotype match of its gene.

The score is the gene's `annotations.loaders.hpo.gene_scores` value for the
query terms (information content of the matched terms over that of all the
known terms, 0..1). A variant row takes the best score of the genes it lies
in (the gene table, `annotations load`); a compound-het entry takes its
gene's. A row with no gene, or a gene with no match, scores 0 with no terms.

With --hpo the candidates of each model are ordered by score, highest first;
equal scores keep the model's own order (a stable sort). --hpo-min-score drops
what scores below it. Without --hpo nothing here runs and the output is the
same as before.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field

import click

from cli.trio_output import register_candidate_decorator

SCORE_DECIMALS = 6  # phenotype_score in JSON, and the --hpo-min-score test
NO_MATCH: tuple[float, tuple[str, ...]] = (0.0, ())


@dataclass
class Phenotype:
    terms: list[str]  # the query, as typed (deduplicated, in order)
    unknown: list[str]  # query terms the store has no genes for
    release: str  # hpo_meta's release(s), comma-joined
    min_score: float | None
    # {UPPER-CASE symbol: (score, matched terms)}: GENCODE and HPO may differ
    # in case only
    scores: dict[str, tuple[float, tuple[str, ...]]]
    genes_loaded: bool
    method: str = "ic"
    ontology_release: str | None = None  # hp.obo release, with method resnik
    # {UPPER symbol: UPPER approved HGNC symbol} for a gene store symbol HPO may
    # spell otherwise (empty without `annotations load-hgnc`)
    aliases: dict[str, str] = field(default_factory=dict)
    _index: object | None = field(default=None, repr=False)
    _sites: dict = field(default_factory=dict, repr=False)
    # annotations.hpo_check.TermCheck of each term mapped or dropped
    term_check: list = field(default_factory=list, repr=False)

    def _term_check(self) -> dict:
        """`term_check` for the document, only when a term was mapped or
        dropped: a query that needs no remap prints the same bytes as
        before the check existed."""
        if not self.term_check:
            return {}
        return {"term_check": [c.as_dict() for c in self.term_check]}

    def gene(self, symbol: str) -> tuple[float, tuple[str, ...]]:
        key = symbol.upper()
        hit = self.scores.get(key)
        if hit is None and key in self.aliases:
            hit = self.scores.get(self.aliases[key])
        return hit or NO_MATCH

    def site(self, chrom: str, pos) -> tuple[float, tuple[str, ...]]:
        """The best match of the genes at chrom:pos (first symbol on a tie)."""
        if not self.genes_loaded:
            return NO_MATCH
        key = (chrom, int(pos))
        if key not in self._sites:
            self._sites[key] = self._site(chrom, int(pos))
        return self._sites[key]

    def _site(self, chrom: str, pos: int) -> tuple[float, tuple[str, ...]]:
        if self._index is None:
            from annotations.db import GeneIndex

            self._index = GeneIndex()
        best = NO_MATCH
        for symbol in sorted({g.gene_symbol for g in self._index.at(chrom, pos)}):
            hit = self.gene(symbol)
            if hit[0] > best[0]:
                best = hit
        return best

    def keep(self, score: float) -> bool:
        """At or above --hpo-min-score, compared at the 6 decimals the JSON
        shows, so a row printed as 0.5 survives `--hpo-min-score 0.5`."""
        return self.min_score is None or round(score, SCORE_DECIMALS) >= self.min_score

    def rank_rows(self, rows: Iterable, site: Callable[[object], tuple]) -> list:
        """`rows` ordered by score (stable), those below --hpo-min-score
        dropped. `site(row)` gives (chrom, pos)."""
        scored = [(self.site(*site(r))[0], r) for r in rows]
        kept = [(s, r) for s, r in scored if self.keep(s)]
        kept.sort(key=lambda sr: -sr[0])
        return [r for _, r in kept]

    def rank_genes(self, genes: Iterable[str]) -> list[str]:
        """Gene symbols by score, then symbol; below --hpo-min-score dropped."""
        kept = [g for g in sorted(genes) if self.keep(self.gene(g)[0])]
        return sorted(kept, key=lambda g: -self.gene(g)[0])

    def keys(self, score_terms: tuple[float, Sequence[str]]) -> dict:
        score, terms = score_terms
        return {
            "phenotype_score": round(score, SCORE_DECIMALS),
            "phenotype_terms": list(terms),
        }

    def document(self) -> dict:
        return {
            "terms": list(self.terms),
            "unknown_terms": list(self.unknown),
            "hpo_release": self.release,
            "min_score": self.min_score,
            # only a non-default method adds keys: the default document is unchanged
            **(
                {"method": self.method, "hp_obo_release": self.ontology_release}
                if self.method != "ic"
                else {}
            ),
            **self._term_check(),
        }

    def text(self, score_terms: tuple[float, Sequence[str]]) -> str:
        score, terms = score_terms
        return f"  phenotype={score:.3f}" + (f" [{','.join(terms)}]" if terms else "")


def _with_aliases(
    scores: dict[str, tuple[float, tuple[str, ...]]],
    aliases: dict[str, str],
    entrez: dict[str, str],
    hpo_ids: dict[str, str],
) -> None:
    """Add each scored HPO gene under its approved HGNC symbol too (by Entrez
    id first, then by previous symbol or alias), so a gene store that spells
    it the current way finds it. The better score wins a collision."""
    for symbol, hit in list(scores.items()):
        approved = entrez.get(hpo_ids.get(symbol, "")) or aliases.get(symbol)
        if approved and approved != symbol:
            if approved not in scores or scores[approved][0] < hit[0]:
                scores[approved] = hit


def load_phenotype(
    values: tuple[str, ...],
    min_score: float | None,
    method: str = "ic",
    quiet: bool = False,
) -> Phenotype:
    """Parse --hpo, score every gene against it from the annotation store.
    Raises ClickException with no HPO data loaded, or no known term, or
    method resnik without the ontology (`annotations load-hpo-ontology`).
    quiet drops the stderr notes: a caller that reports `unknown` and
    `term_check` itself (db compare's per-sample terms)."""
    from annotations.db import AnnotationStoreUnavailable, read_connection
    from annotations.loaders.hpo import (
        alias_map,
        entrez_map,
        gene_entrez,
        known_terms,
        releases,
        scores_for,
    )
    from annotations.loaders.hpo_ontology import has_ontology
    from annotations.loaders.hpo_ontology import release as ontology_release
    from cli.annotations import _hpo_terms, check_hpo_terms, term_index

    typed = _hpo_terms(values)
    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    try:
        if conn.execute("SELECT 1 FROM hpo_gene_terms LIMIT 1").fetchone() is None:
            raise click.ClickException(
                "--hpo needs HPO data: run `vcfclick annotations load-hpo "
                "phenotype_to_genes.txt` first (the file is on the HPO releases "
                "page)"
            )
        terms, checked = check_hpo_terms(typed, "--hpo", term_index(conn), quiet=quiet)
        if not terms:
            raise click.ClickException(
                f"none of the --hpo terms is usable: {', '.join(typed)} (obsolete "
                "with no replacement, unknown to hp.obo or outside Phenotypic "
                "abnormality)"
            )
        known = known_terms(conn, terms)
        unknown = [t for t in terms if t not in known]
        if not known:
            raise click.ClickException(
                f"none of the --hpo terms has genes in the loaded HPO file: "
                f"{', '.join(terms)} (unknown or obsolete)"
            )
        onto = None
        if method == "resnik":
            if not has_ontology(conn):
                raise click.ClickException(
                    "--hpo-method resnik needs the HPO graph: run `vcfclick "
                    "annotations load-hpo-ontology hp.obo` first (hp.obo is on "
                    "the HPO releases page)"
                )
            onto = ontology_release(conn)
        scores = {
            g.upper(): (s, tuple(ts))
            for g, (s, ts) in scores_for(conn, terms, method).items()
        }
        aliases = alias_map(conn)
        _with_aliases(
            scores,
            aliases,
            entrez_map(conn),
            {g.upper(): i for g, i in gene_entrez(conn).items()},
        )
        release = ", ".join(releases(conn))
        genes_loaded = (
            conn.execute("SELECT count(*) FROM refseq_genes").fetchone()[0] > 0
        )
    finally:
        conn.close()
    if unknown and not quiet:
        click.echo(
            f"note: --hpo terms with no genes in the loaded HPO file, ignored: "
            f"{', '.join(unknown)}",
            err=True,
        )
    if not genes_loaded and not quiet:
        click.echo(
            "note: no gene table loaded (`vcfclick annotations load`): variant "
            "candidates have no gene and score 0",
            err=True,
        )
    return Phenotype(
        terms,
        unknown,
        release,
        min_score,
        scores,
        genes_loaded,
        method,
        onto,
        aliases,
        term_check=checked,
    )


@dataclass
class DiseasePhenotype(Phenotype):
    """`--hpo-method disease` (annotations/phenosim.py): a gene scores the
    best log10 likelihood ratio of its diseases; equal scores are ordered by
    the log10 sum of the gene's disease likelihood ratios. A hit is
    (log10 LR, matched terms, best disease, unmatched terms, tie-break)."""

    excluded: list[str] = field(default_factory=list)
    weights: dict[str, float] = field(default_factory=dict)
    disease_ic_release: str = ""
    ranking: object | None = field(default=None, repr=False)

    def gene(self, symbol: str) -> tuple:
        key = symbol.upper()
        hit = self.ranking.gene_hit(key)
        if hit is None and key in self.aliases:
            hit = self.ranking.gene_hit(self.aliases[key])
        return hit or self.ranking.empty_hit()

    def site(self, chrom: str, pos) -> tuple:
        if not self.genes_loaded:
            return self.ranking.empty_hit()
        return super().site(chrom, pos)

    def _site(self, chrom: str, pos: int) -> tuple:
        if self._index is None:
            from annotations.db import GeneIndex

            self._index = GeneIndex()
        best = None
        for symbol in sorted({g.gene_symbol for g in self._index.at(chrom, pos)}):
            hit = self.gene(symbol)
            if best is None or (hit[0], hit[4]) > (best[0], best[4]):
                best = hit
        return best or self.ranking.empty_hit()

    def rank_rows(self, rows: Iterable, site: Callable[[object], tuple]) -> list:
        scored = [(self.site(*site(r)), r) for r in rows]
        scored.sort(key=lambda hr: (-hr[0][0], -hr[0][4]))
        return [r for _, r in scored]

    def rank_genes(self, genes: Iterable[str]) -> list[str]:
        return sorted(sorted(genes), key=lambda g: (-self.gene(g)[0], -self.gene(g)[4]))

    def keys(self, hit: tuple) -> dict:
        score, matched, best, unmatched, _ = hit
        return {
            "phenotype_score": round(score, SCORE_DECIMALS),
            "phenotype_terms": list(matched),
            "best_disease": best,
            "matched_terms": list(matched),
            "unmatched_terms": list(unmatched),
        }

    def document(self) -> dict:
        from annotations.phenosim import attribution

        return {
            "terms": list(self.terms),
            "unknown_terms": list(self.unknown),
            "hpo_release": self.release,
            "min_score": self.min_score,
            "method": self.method,
            "hp_obo_release": self.ontology_release,
            "excluded_terms": list(self.excluded),
            "weights": dict(self.weights),
            "disease_ic": self.disease_ic_release,
            "score": "log10 likelihood ratio of the gene's best disease",
            "attribution": attribution(self.ontology_release or ""),
            **self._term_check(),
        }

    def text(self, hit: tuple) -> str:
        score, matched, best, _, _ = hit
        out = f"  phenotype={score:.3f}"
        if best:
            out += f" {best}"
        return out + (f" [{','.join(matched)}]" if matched else "")


def load_disease_phenotype(
    values: tuple[str, ...],
    excluded: tuple[str, ...] = (),
    weights: tuple[str, ...] = (),
    quiet: bool = False,
) -> DiseasePhenotype:
    """--hpo-method disease: every gene's best disease for the query.
    Raises ClickException when the store lacks the HPO graph, the disease
    phenotypes or a current disease_ic, or no term is usable."""
    from annotations import phenosim as ps
    from annotations.db import AnnotationStoreUnavailable, read_connection
    from annotations.loaders.hpo import alias_map
    from cli.annotations import hpo_query, load_phenosim_session

    terms, negated, w, checked = hpo_query(values, excluded, weights)
    session = load_phenosim_session()
    ranking = ps.rank(session, terms, negated, w)
    if not ranking.query.terms:
        raise click.ClickException(
            "none of the --hpo terms is usable: unknown to hp.obo, outside "
            "Phenotypic abnormality, or weighted 0"
        )
    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    try:
        aliases = alias_map(conn)
        genes_loaded = (
            conn.execute("SELECT count(*) FROM refseq_genes").fetchone()[0] > 0
        )
    finally:
        conn.close()
    unknown = list(ranking.query.unknown)
    if unknown and not quiet:
        click.echo(
            "note: --hpo terms not in hp.obo or outside Phenotypic abnormality, "
            f"ignored: {', '.join(unknown)}",
            err=True,
        )
    if not genes_loaded and not quiet:
        click.echo(
            "note: no gene table loaded (`vcfclick annotations load`): variant "
            "candidates have no gene and score as a gene with no disease",
            err=True,
        )
    if not quiet:
        click.echo(ps.attribution(session.hp_release), err=True)
    return DiseasePhenotype(
        terms,
        unknown,
        session.hpoa_release,
        None,
        {},
        genes_loaded,
        "disease",
        session.hp_release,
        {k.upper(): v for k, v in aliases.items()},
        excluded=negated,
        weights=w,
        disease_ic_release=session.disease_ic_release,
        ranking=ranking,
        term_check=checked,
    )


def _phenotype_candidate(out: dict, row: list, model: str, render) -> dict:
    """`phenotype_score` and `phenotype_terms` of the candidate's gene, under
    --hpo only. Registered when `db trio` imports this module, after the other
    candidate decorators, so the two keys come last."""
    phenotype = getattr(render.analysis, "phenotype", None)
    if phenotype is not None:
        out.update(phenotype.keys(phenotype.site(row[0], row[1])))
    return out


register_candidate_decorator(
    _phenotype_candidate, frozenset({"denovo", "recessive", "dominant"})
)
