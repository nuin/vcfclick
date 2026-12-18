"""HPO-only gene ranking (M10): rank each case's causal gene among every gene
with a gene_disease row, from the case's HPO terms alone (no variants).

Methods, all over the same gene universe and the same reduced annotations:

  ic          gene-level IC of annotations/loaders/hpo.py (the M4 `ic`)
  resnik      gene-level Resnik of annotations/loaders/hpo.py (the M4
              baseline), gene links from the hpoa source only
  resnik_all  the same, gene links from every gene_disease source
  bma         disease-level Resnik best-match average, gene = max over
              diseases
  lr          disease-level LIRICAL-style log10 LR, gene = max over
              diseases, ties broken by the log10 sum of the gene's disease
              LRs (`phenosim.gene_logsumexp`)

The gene-level methods read gene annotations derived from disease_terms: a
gene carries a term when one of its diseases does (propagated up is_a). So
leaving annotations out changes the baseline and the new methods alike.
`resnik` and `ic` link genes to diseases through the hpoa rows of
gene_disease (genes_to_disease.txt), which is how HPO builds
phenotype_to_genes.txt, the M4 input; the disease methods use every source.
Every method ranks the same universe: the genes with any gene_disease row.

Leave-publication-out: for a case of disease X from publication P, every P
row of X whose reference (`;`-separated) holds P or any OMIM: id is
removed, and IC, background frequencies and gene annotations are recomputed
from the reduced table. Rows of other diseases citing P, and the rows of
X's ORPHA twins, stay (docs/BENCHMARK.md lists the effect). Cases are
grouped by (X, P); each group reads one
`Corpus.patched` view, which tests/test_phenosim.py proves equal to a full
rebuild.

Ranks are pessimistic: 1 + the number of other genes scoring at least as
high (after the tie-break, for lr). A causal gene outside the universe is a
miss.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from annotations import phenosim as ps

METHODS = ("ic", "resnik", "resnik_all", "bma", "lr")
TOP_K = (1, 5, 10)
BASELINE_SOURCES = ("hpoa",)


@dataclass
class HpoCase:
    case_id: str
    gene: str
    disease: str
    pmid: str
    moi: str
    split: str
    hpo: list[str]


def read_hpo_cases(path: Path) -> list[HpoCase]:
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                d = json.loads(line)
                out.append(
                    HpoCase(
                        d["case_id"],
                        d["gene"],
                        d.get("disease", ""),
                        d.get("pmid", ""),
                        d.get("moi", ""),
                        d.get("split", ""),
                        list(d["hpo"]),
                    )
                )
    return out


def read_exact_xref(conn) -> list[tuple[str, str]]:
    """(subject, object) of the skos:exactMatch rows of disease_xref."""
    return conn.execute(
        "SELECT subject_id, object_id FROM disease_xref "
        "WHERE predicate_id = 'skos:exactMatch'"
    ).fetchall()


def is_left_out(reference: str | None, pmid: str) -> bool:
    """A row cites the case publication or OMIM (any `;`-separated token)."""
    for tok in (reference or "").split(";"):
        tok = tok.strip()
        if tok and (tok == pmid or tok.upper().startswith("OMIM:")):
            return True
    return False


class World:
    """The store read once: ontology, P rows per disease, corpus, genes."""

    def __init__(
        self,
        onto: ps.Ontology,
        p_rows: Sequence[tuple[str, str, str | None, bool, str | None]],
        genes: ps.GeneMap,
        aliases: dict[str, str] | None = None,
        baseline_genes: ps.GeneMap | None = None,
        cohort: int = ps.DEFAULT_COHORT_SIZE,
        xref: Iterable[tuple[str, str]] = (),
    ):
        self.onto = onto
        # exactMatch cross-references, both ways (disease_xref)
        self.xref: dict[str, set[str]] = {}
        for a, b in xref:
            self.xref.setdefault(a, set()).add(b)
            self.xref.setdefault(b, set()).add(a)
        self.cohort = cohort
        self.rows_by_disease: dict[str, list] = {}
        for r in p_rows:
            self.rows_by_disease.setdefault(r[0], []).append(r)
        merged, self.dropped = ps.merge_rows(
            onto, ((d, h, f, n) for d, h, f, n, _ in p_rows), cohort
        )
        self.corpus = ps.Corpus(onto, merged)
        self.genes = genes
        links = (baseline_genes or genes).diseases
        # the gene-level baseline's links, over the same gene universe
        self.baseline_genes = ps.GeneMap({g: links.get(g, []) for g in genes.genes})
        self.gene_index = {g: i for i, g in enumerate(genes.genes)}
        self.aliases = aliases or {}
        self.full = self.corpus.view()
        self._pairs: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}

    @classmethod
    def from_store(cls, path: Path, cohort: int = ps.DEFAULT_COHORT_SIZE) -> World:
        import duckdb

        from annotations.loaders.hpo import alias_map

        conn = duckdb.connect(str(path), read_only=True)
        try:
            return cls(
                ps.read_ontology(conn),
                ps.read_p_rows(conn),
                ps.read_gene_map(conn),
                alias_map(conn),
                ps.read_gene_map(conn, BASELINE_SOURCES),
                cohort,
                read_exact_xref(conn),
            )
        finally:
            conn.close()

    def pairs(
        self, view: ps.View, baseline: bool = False
    ) -> tuple[np.ndarray, np.ndarray]:
        gm = self.baseline_genes if baseline else self.genes
        if view.slot_ids is not view.disease_ids:  # an emptied disease
            return gm.index_for(view.slot_ids)
        last = view.disease_ids[-1] if view.disease_ids else ""
        key = (view.n_slots, last, baseline)
        if key not in self._pairs:
            self._pairs[key] = gm.index_for(view.slot_ids)
        return self._pairs[key]

    def twins(self, disease: str) -> list[str]:
        """The diseases one or two exactMatch hops from `disease` (OMIM to
        MONDO to ORPHA), `disease` left out."""
        near = set(self.xref.get(disease, ()))
        for d in list(near):
            near |= self.xref.get(d, set())
        near.discard(disease)
        return sorted(near)

    def reduced_view(
        self, disease: str, pmid: str, twins: bool = False
    ) -> tuple[ps.View, int]:
        """The view with X's citing rows left out, and how many rows went.
        With `twins`, every P row of X's exactMatch twins goes too (an
        Orphanet row cites ORPHA references, so no PMID filter reaches it)."""
        rows = self.rows_by_disease.get(disease, [])
        keep = [r for r in rows if not is_left_out(r[4], pmid)]
        gone = [
            t
            for t in (self.twins(disease) if twins else [])
            if t in self.rows_by_disease
        ]
        removed = (
            len(rows) - len(keep) + sum(len(self.rows_by_disease[t]) for t in gone)
        )
        if not removed:
            return self.full, 0
        merged, _ = ps.merge_rows(
            self.onto, ((d, h, f, n) for d, h, f, n, _ in keep), self.cohort
        )
        patch = {disease: merged.get(disease, ps.DiseaseRow())}
        patch.update((t, ps.DiseaseRow()) for t in gone)
        if len(patch) == 1:
            return self.corpus.patched(disease, patch[disease]), removed
        return self.corpus.patched_many(patch), removed

    def gene_of(self, symbol: str) -> int | None:
        key = symbol.strip().upper()
        return self.gene_index.get(self.aliases.get(key, key), self.gene_index.get(key))


def score_genes(
    world: World, view: ps.View, hpo: Sequence[str]
) -> dict[str, tuple[np.ndarray, np.ndarray | None]]:
    """{method: (gene scores, tie-break or None)} over world.genes."""
    q = ps.make_query(world.onto, hpo)
    pairs = world.pairs(view)
    base = world.pairs(view, baseline=True)
    ng = len(world.genes.genes)
    s = ps.disease_scores(view, q)
    bgenes = world.baseline_genes
    return {
        "ic": (ps.gene_level_scores(view, bgenes, base, q, "ic"), None),
        "resnik": (ps.gene_level_scores(view, bgenes, base, q, "resnik"), None),
        "resnik_all": (
            ps.gene_level_scores(view, world.genes, pairs, q, "resnik"),
            None,
        ),
        "bma": (ps.gene_max(s.bma, pairs, ng, 0.0)[0], None),
        "lr": (
            ps.gene_max(s.log10_lr, pairs, ng, s.empty_log10_lr)[0],
            ps.gene_logsumexp(s.log10_lr, pairs, ng, s.empty_log10_lr),
        ),
    }


def run(
    world: World,
    cases: Iterable[HpoCase],
    leave_out: bool = True,
    log: Callable[[str], None] | None = None,
) -> list[dict]:
    """One result per case: ranks per method (None: gene not in the
    universe) and the number of disease_terms rows left out."""
    groups: dict[tuple[str, str], list[HpoCase]] = {}
    for c in cases:
        key = (c.disease, c.pmid) if leave_out else ("", "")
        groups.setdefault(key, []).append(c)
    results = []
    for n, ((disease, pmid), members) in enumerate(sorted(groups.items()), 1):
        if leave_out:
            view, removed = world.reduced_view(disease, pmid)
        else:
            view, removed = world.full, 0
        left = None
        if leave_out:
            i = view.patch_index
            left = (
                bool(view.patch.direct)
                if i is not None
                else (disease in world.corpus.disease_index)
            )
        for c in members:
            g = world.gene_of(c.gene)
            ranks: dict[str, int | None] = dict.fromkeys(METHODS)
            if g is not None:
                scores = score_genes(world, view, c.hpo)
                ranks = {
                    m: ps.pessimistic_rank(scores[m][0], g, scores[m][1])
                    for m in METHODS
                }
            results.append(
                {
                    "case_id": c.case_id,
                    "gene": c.gene,
                    "disease": c.disease,
                    "moi": c.moi,
                    "split": c.split,
                    "n_terms": len(c.hpo),
                    "left_out_rows": removed,
                    "disease_rows_left": left,
                    "ranks": ranks,
                }
            )
        if log and n % 500 == 0:
            log(f"hpo-only: {n}/{len(groups)} groups")
    results.sort(key=lambda r: r["case_id"])
    return results


def _stats(rows: list[dict], methods: Sequence[str]) -> dict:
    out = {}
    for m in methods:
        ranks = [r["ranks"][m] for r in rows]
        n = len(ranks)
        s: dict = {"cases": n, "missed": sum(1 for x in ranks if x is None)}
        for k in TOP_K:
            hit = sum(1 for x in ranks if x is not None and x <= k)
            s[f"top{k}"] = hit
            s[f"top{k}_pct"] = round(100.0 * hit / n, 2) if n else None
        out[m] = s
    return out


def summarize(results: list[dict], methods: Sequence[str] = METHODS) -> dict:
    """top-1/5/10 per method: all cases, by MOI, by term count (<5, >=5)
    and, under leave-out, by whether the case disease kept any P row."""
    doc: dict = {"all": _stats(results, methods), "moi": {}, "terms": {}}
    for moi in sorted({r["moi"] for r in results}):
        doc["moi"][moi] = _stats([r for r in results if r["moi"] == moi], methods)
    for label, keep in (("lt5", lambda n: n < 5), ("ge5", lambda n: n >= 5)):
        doc["terms"][label] = _stats(
            [r for r in results if keep(r["n_terms"])], methods
        )
    if any(r.get("disease_rows_left") is not None for r in results):
        doc["disease_rows_left"] = {
            label: _stats(
                [r for r in results if r.get("disease_rows_left") is want], methods
            )
            for label, want in (("some", True), ("none", False))
        }
    return doc
