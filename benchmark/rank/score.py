"""Rank the causal gene of a case among its candidate genes, and summarise.

Unit of ranking: the gene. A candidate variant's genes are those of the
annotation store's gene table at its position (the table `db trio` reads).
Each candidate gene scores `Phenotype.gene(symbol)`, the score `db trio
--hpo` gives it. The causal gene is the case's gene (its phenopacket
symbol, matched case-insensitively to a gene-table symbol at the spiked
variants), and the other genes at those positions compete with it like
any candidate gene. When the case's symbol is not among them (a symbol the
gene table spells differently), the causal score falls back to the best of
the genes at the spiked variants, as `db trio --hpo` scores a site, and
`causal_gene_source` is `site`.

    rank = 1 + number of other candidate genes scoring at least as high

Ties count against the case (the pessimistic rank). `rank_optimistic`
counts only genes that score strictly higher. A case whose spiked variants
are not all candidates is `missed` and has no rank.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass

TOP_K = (1, 5, 10)

VariantKey = tuple[str, int, str, str]


def _walk(obj) -> Iterator[dict]:
    if isinstance(obj, dict):
        if {"chrom", "pos", "ref", "alt"} <= obj.keys():
            yield obj
        for v in obj.values():
            yield from _walk(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk(v)


def trio_candidates_by_model(trio_doc: dict) -> dict[str, set[VariantKey]]:
    """{model: the variants it lists} for one `db trio` trio document."""
    out: dict[str, set[VariantKey]] = {}
    for name, model in (trio_doc.get("models") or {}).items():
        keys = out.setdefault(name, set())
        for v in _walk(model):
            keys.add((str(v["chrom"]), int(v["pos"]), str(v["ref"]), str(v["alt"])))
    return out


def trio_candidates(trio_doc: dict) -> set[VariantKey]:
    """Every variant any model of one `db trio` trio document lists."""
    return set().union(*trio_candidates_by_model(trio_doc).values())


def causal_models(
    by_model: dict[str, set[VariantKey]], causal: list[VariantKey]
) -> list[str]:
    """The models that list every causal variant of a case."""
    return sorted(m for m, keys in by_model.items() if all(v in keys for v in causal))


@dataclass
class RankResult:
    found: bool
    rank: int | None
    rank_optimistic: int | None
    candidate_genes: int
    causal_genes: list[str]
    causal_score: float | None
    ranked_gene: str | None = None
    causal_gene_source: str = "site"

    def as_dict(self) -> dict:
        return {
            "found": self.found,
            "rank": self.rank,
            "rank_optimistic": self.rank_optimistic,
            "candidate_genes": self.candidate_genes,
            "causal_genes": self.causal_genes,
            "causal_score": self.causal_score,
            "ranked_gene": self.ranked_gene,
            "causal_gene_source": self.causal_gene_source,
        }


def rank_case(
    candidates: Iterable[VariantKey],
    causal: list[VariantKey],
    genes_at: Callable[[str, int], list[str]],
    gene_score: Callable[[str], float],
    case_gene: str | None = None,
) -> RankResult:
    cands = set(candidates)
    causal_genes = sorted({g for v in causal for g in genes_at(v[0], v[1])})
    match = [g for g in causal_genes if case_gene and g.upper() == case_gene.upper()]
    ranked = match[:1] or causal_genes
    source = "case" if match else "site"
    found = all(v in cands for v in causal)
    genes: set[str] = set()
    for chrom, pos, _ref, _alt in cands:
        genes.update(genes_at(chrom, pos))
    ranked_gene = ranked[0] if match else None
    if not found:
        return RankResult(
            False, None, None, len(genes), causal_genes, None, ranked_gene, source
        )
    score = max((gene_score(g) for g in ranked), default=0.0)
    others = [gene_score(g) for g in genes - set(ranked)]
    rank = 1 + sum(1 for s in others if s >= score)
    rank_opt = 1 + sum(1 for s in others if s > score)
    return RankResult(
        True,
        rank,
        rank_opt,
        len(genes),
        causal_genes,
        round(score, 6),
        ranked_gene,
        source,
    )


def summarise(results: Iterable[dict]) -> dict:
    """top-1/5/10 counts and shares by (mode, method), overall and per MOI.

    `results` are the per-case records `run` writes; each has `moi` and
    `ranks: {mode: {method: RankResult dict}}`."""
    table: dict = {}
    sizes: dict = {}
    for r in results:
        for mode, by_method in (r.get("ranks") or {}).items():
            for method, res in by_method.items():
                for moi in ("all", r["moi"]):
                    cell = table.setdefault(mode, {}).setdefault(method, {})
                    s = cell.setdefault(
                        moi, {"cases": 0, "missed": 0, **{f"top{k}": 0 for k in TOP_K}}
                    )
                    s["cases"] += 1
                    sizes.setdefault((mode, method, moi), []).append(
                        res.get("candidate_genes") or 0
                    )
                    if res.get("rank") is None:
                        s["missed"] += 1
                        continue
                    for k in TOP_K:
                        if res["rank"] <= k:
                            s[f"top{k}"] += 1
    for mode, by_method in table.items():
        for method, by_moi in by_method.items():
            for moi, s in by_moi.items():
                n = s["cases"]
                s["median_candidate_genes"] = _median(sizes[(mode, method, moi)])
                for k in TOP_K:
                    s[f"top{k}_share"] = round(s[f"top{k}"] / n, 4) if n else None
    return table


def _median(values: list[int]) -> float | None:
    if not values:
        return None
    v = sorted(values)
    mid = len(v) // 2
    return float(v[mid]) if len(v) % 2 else (v[mid - 1] + v[mid]) / 2


def gate_report(results: Iterable[dict], low: int = 100, high: int = 500) -> dict:
    """Cases whose background protein-altering rare count is outside
    [low, high]."""
    n = inside = 0
    outside: list[dict] = []
    for r in results:
        count = r.get("background_protein_altering")
        if count is None:
            continue
        n += 1
        if low <= count <= high:
            inside += 1
        else:
            outside.append({"case_id": r["case_id"], "count": count})
    return {
        "range": [low, high],
        "cases": n,
        "inside": inside,
        "inside_share": round(inside / n, 4) if n else None,
        "outside": outside,
    }
