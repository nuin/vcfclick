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
    _index: object | None = field(default=None, repr=False)
    _sites: dict = field(default_factory=dict, repr=False)

    def gene(self, symbol: str) -> tuple[float, tuple[str, ...]]:
        return self.scores.get(symbol.upper(), NO_MATCH)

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
        }

    def text(self, score_terms: tuple[float, Sequence[str]]) -> str:
        score, terms = score_terms
        return f"  phenotype={score:.3f}" + (f" [{','.join(terms)}]" if terms else "")


def load_phenotype(values: tuple[str, ...], min_score: float | None) -> Phenotype:
    """Parse --hpo, score every gene against it from the annotation store.
    Raises ClickException with no HPO data loaded, or no known term."""
    from annotations.db import AnnotationStoreUnavailable, read_connection
    from annotations.loaders.hpo import gene_scores, known_terms, releases
    from cli.annotations import _hpo_terms

    terms = _hpo_terms(values)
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
        known = known_terms(conn, terms)
        unknown = [t for t in terms if t not in known]
        if not known:
            raise click.ClickException(
                f"none of the --hpo terms has genes in the loaded HPO file: "
                f"{', '.join(terms)} (unknown or obsolete)"
            )
        scores = {
            g.upper(): (s, tuple(ts)) for g, (s, ts) in gene_scores(conn, terms).items()
        }
        release = ", ".join(releases(conn))
        genes_loaded = (
            conn.execute("SELECT count(*) FROM refseq_genes").fetchone()[0] > 0
        )
    finally:
        conn.close()
    if unknown:
        click.echo(
            f"note: --hpo terms with no genes in the loaded HPO file, ignored: "
            f"{', '.join(unknown)}",
            err=True,
        )
    if not genes_loaded:
        click.echo(
            "note: no gene table loaded (`vcfclick annotations load`): variant "
            "candidates have no gene and score 0",
            err=True,
        )
    return Phenotype(terms, unknown, release, min_score, scores, genes_loaded)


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
