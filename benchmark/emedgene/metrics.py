"""Top-k, median rank, Wilson intervals and the paired exact McNemar test.

Every figure is over the paired cases: both tools ran and the case has a
truth at that level (variant or gene). A case hits at k when its best truth
ranks at k or better; a truth neither tool lists is a miss at every k.
Floats are rounded (rates and intervals to 4 places, p to 6 significant
digits) so the JSON is byte-stable.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass

TOP_K = (1, 5, 10, 20)
PAIRED_K = 10
LEVELS = ("variant", "gene")
TOOLS = ("vcfclick", "emedgene")
Z95 = 1.959963984540054


@dataclass(frozen=True)
class Ranks:
    variant: int | None = None
    variant_tied: bool = False
    gene: int | None = None
    gene_tied: bool = False

    def at(self, level: str) -> tuple[int | None, bool]:
        if level == "variant":
            return self.variant, self.variant_tied
        return self.gene, self.gene_tied


@dataclass(frozen=True)
class Outcome:
    row: int
    kind: str
    has_variant_truth: bool
    has_gene_truth: bool
    vcfclick: Ranks | None = None
    emedgene: Ranks | None = None
    vcfclick_reason: str | None = None
    emedgene_reason: str | None = None
    # the manifest's family (or "undeclared"): not_run counts by it
    declared: str = "undeclared"

    def has_truth(self, level: str) -> bool:
        return self.has_variant_truth if level == "variant" else self.has_gene_truth

    @property
    def paired(self) -> bool:
        return self.vcfclick is not None and self.emedgene is not None


def _r4(x: float) -> float:
    return round(x, 4)


def _p(x: float) -> float:
    return float(f"{x:.6g}")


def wilson(k: int, n: int, z: float = Z95) -> list[float] | None:
    """The Wilson score interval of k of n, or None for n = 0."""
    if n == 0:
        return None
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [_r4(max(0.0, c - h)), _r4(min(1.0, c + h))]


def mcnemar_exact(b: int, c: int) -> float:
    """Two-sided exact McNemar p of the discordant pairs b and c (a binomial
    test of min(b, c) under p = 0.5); 1 with no discordant pair."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    tail = sum(math.comb(n, i) for i in range(k + 1))
    return _p(min(1.0, 2 * tail / 2**n))


def median_rank(ranks: list[int | None], cap: int | None = None) -> float | None:
    """The median with a miss, or a rank beyond `cap`, counted as worse than
    any rank; None when the median falls there (or no case). One cap for
    both tools keeps db rank's --limit from reading as worse than an export
    that lists every variant."""
    if not ranks:
        return None
    s = sorted(
        math.inf if r is None or (cap is not None and r > cap) else r for r in ranks
    )
    n = len(s)
    m = s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2
    if math.isinf(m):
        return None
    return float(m)


def _hit(rank: int | None, k: int) -> bool:
    return rank is not None and rank <= k


def tool_block(ranks: list[tuple[int | None, bool]], cap: int | None = None) -> dict:
    n = len(ranks)
    block = {}
    for k in TOP_K:
        hits = sum(_hit(r, k) for r, _ in ranks)
        block[f"top{k}"] = {
            "hits": hits,
            "rate": _r4(hits / n) if n else None,
            "wilson95": wilson(hits, n),
        }
    block["listed"] = sum(r is not None for r, _ in ranks)
    block["missed"] = sum(r is None for r, _ in ranks)
    block["median_rank"] = median_rank([r for r, _ in ranks], cap)
    block["ties"] = sum(1 for r, t in ranks if r is not None and t)
    return block


def level_block(outcomes: list[Outcome], level: str, cap: int | None = None) -> dict:
    cases = [o for o in outcomes if o.paired and o.has_truth(level)]
    v = [o.vcfclick.at(level) for o in cases]
    e = [o.emedgene.at(level) for o in cases]
    both = only_v = only_e = neither = 0
    for (rv, _), (re_, _) in zip(v, e, strict=True):
        hv, he = _hit(rv, PAIRED_K), _hit(re_, PAIRED_K)
        both += hv and he
        only_v += hv and not he
        only_e += he and not hv
        neither += not hv and not he
    return {
        "cases": len(cases),
        "vcfclick": tool_block(v, cap),
        "emedgene": tool_block(e, cap),
        f"paired_top{PAIRED_K}": {
            "both": both,
            "only_vcfclick": only_v,
            "only_emedgene": only_e,
            "neither": neither,
            "mcnemar_exact_p": mcnemar_exact(only_v, only_e),
        },
    }


def stratum(outcomes: list[Outcome], cap: int | None = None) -> dict:
    paired = [o for o in outcomes if o.paired]
    return {
        "cases": len(outcomes),
        "paired": len(paired),
        "no_truth": {
            level: sum(1 for o in paired if not o.has_truth(level)) for level in LEVELS
        },
        **{level: level_block(outcomes, level, cap) for level in LEVELS},
    }


def not_run(outcomes: list[Outcome]) -> dict:
    out = {}
    for tool in TOOLS:
        reasons = Counter(
            getattr(o, f"{tool}_reason") for o in outcomes if getattr(o, tool) is None
        )
        out[tool] = dict(sorted(reasons.items()))
    out["either"] = sum(1 for o in outcomes if not o.paired)
    out["by_declared_family"] = dict(
        sorted(Counter(o.declared for o in outcomes if not o.paired).items())
    )
    return out


def summarise(outcomes: list[Outcome], cap: int | None = None) -> dict:
    """{strata: {all, singleton, duo, trio, unknown (when present)}, not_run}.
    `all` holds every case. A family stratum holds only the paired cases of
    that kind (db rank's family kind), so its `cases` equals its `paired`.
    A case a tool could not run is under not_run, counted by the manifest's
    family in by_declared_family. `cap` is the median's rank cap."""
    paired = [o for o in outcomes if o.paired]
    strata = {"all": stratum(outcomes, cap)}
    for kind in sorted({o.kind for o in paired}):
        strata[kind] = stratum([o for o in paired if o.kind == kind], cap)
    return {"strata": strata, "not_run": not_run(outcomes)}
