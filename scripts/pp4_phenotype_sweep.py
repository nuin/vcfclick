"""Fire rate and precision of PP4 from the phenotype over margin, floor and gene count.

Scores each case of one split with the HPO-only LIRICAL-style `lr` (gene =
best disease log10 LR), leave-publication-out per (disease, pmid), as
`benchmark-rank hpo-only` does. PP4 fires when the top score is at least the
floor and the (genes+1)-th score is below top - margin. A fire is causal when
no gene outscores the case gene and the case gene holds the top score. The
validity and mode-of-inheritance gates of cli/acmg_pp4.py are not applied;
they only remove fires. A gene with no scored disease is no competitor, as in
cli/acmg_pp4.py. Case terms go through the term resolver first, as in
`benchmark-rank hpo-only` (`--no-map-terms` skips it). Method and results: docs/BENCHMARK.md, "PP4 from the
phenotype".

    python3 scripts/pp4_phenotype_sweep.py --store annotations.duckdb \
        --cases cases.jsonl --split train --margins 1,2,4,6 --floors 2 \
        --genes 1 -o sweep.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

KEEP = 6  # scores kept per case: enough for --genes up to 5


def _floats(text: str) -> list[float]:
    return [float(x) for x in text.split(",") if x.strip()]


def _ints(text: str) -> list[int]:
    return [int(x) for x in text.split(",") if x.strip()]


def case_scores(
    store: Path, cases: Path, split: str, map_terms: bool = True
) -> list[dict]:
    """Per case: the KEEP highest gene scores and whether the case gene tops."""
    import duckdb

    from benchmark.rank import hpo_only as ho
    from cli.benchmark_rank import _map_case_terms

    world = ho.World.from_store(store)
    chosen = [c for c in ho.read_hpo_cases(cases) if c.split == split]
    if map_terms:
        conn = duckdb.connect(str(store), read_only=True)
        try:
            _map_case_terms(chosen, conn)
        finally:
            conn.close()
    groups: dict[tuple[str, str], list] = {}
    for c in chosen:
        groups.setdefault((c.disease, c.pmid), []).append(c)
    out = []
    for (disease, pmid), members in sorted(groups.items()):
        view, _ = world.reduced_view(disease, pmid)
        for c in members:
            gene = world.gene_of(c.gene)
            s = ho.score_genes(world, view, c.hpo)["lr"][0]
            pairs = world.pairs(view)
            has = np.zeros(len(s), dtype=bool)
            has[pairs[0]] = True
            s = np.where(has, s, -np.inf)
            top = np.sort(s)[::-1][:KEEP].tolist()
            causal = (
                gene is not None
                and float(s[gene]) == top[0]
                and int((s > s[gene]).sum()) == 0
            )
            out.append({"top": top, "causal_top": bool(causal)})
    return out


def sweep(
    rows: list[dict], margins: list[float], floors: list[float], genes: list[int]
) -> list[dict]:
    """One result per (genes, floor, margin)."""
    n = len(rows)
    causal_top = sum(r["causal_top"] for r in rows)
    out = []
    for k in genes:
        for floor in floors:
            for margin in margins:
                fire = [
                    r
                    for r in rows
                    if r["top"][0] >= floor
                    and (len(r["top"]) <= k or r["top"][k] < r["top"][0] - margin)
                ]
                tp = sum(r["causal_top"] for r in fire)
                out.append(
                    {
                        "genes": k,
                        "floor": floor,
                        "margin": margin,
                        "cases": n,
                        "causal_top": causal_top,
                        "fires": len(fire),
                        "fire_pct": round(100 * len(fire) / n, 1) if n else None,
                        "causal": tp,
                        "precision_pct": (
                            round(100 * tp / len(fire), 1) if fire else None
                        ),
                    }
                )
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--store", type=Path, required=True, help="annotation store")
    p.add_argument("--cases", type=Path, required=True, help="cases.jsonl")
    p.add_argument("--split", default="train", help="train or held_out")
    p.add_argument("--margins", type=_floats, default=[1, 2, 4, 5, 6, 8, 10])
    p.add_argument("--floors", type=_floats, default=[2.0])
    p.add_argument("--genes", type=_ints, default=[1], help="MAX_GENES values")
    p.add_argument(
        "--no-map-terms",
        action="store_true",
        help="score the raw case terms (the earlier numbers)",
    )
    p.add_argument("-o", "--output", type=Path, help="write the results as JSON")
    a = p.parse_args(argv)
    if max(a.genes) >= KEEP:
        p.error(f"--genes must stay below {KEEP}")
    rows = case_scores(a.store, a.cases, a.split, not a.no_map_terms)
    res = sweep(rows, a.margins, a.floors, a.genes)
    if a.output:
        doc = {"split": a.split, "results": res}
        a.output.write_text(json.dumps(doc, indent=1) + "\n")
    top = sum(r["causal_top"] for r in rows)
    print(f"split {a.split}: {len(rows)} cases, causal gene top in {top}")
    print("genes floor margin fires fire% causal precision%")
    for r in res:
        print(
            f"{r['genes']:5d} {r['floor']:5g} {r['margin']:6g} {r['fires']:5d} "
            f"{r['fire_pct']:5} {r['causal']:6d} {r['precision_pct']}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
