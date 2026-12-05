"""Pick complete trios from the 1000 Genomes 3,202-sample pedigree.

Reads 20130606_g1k_3202_samples_ped_population.txt (FamilyID SampleID FatherID
MotherID Sex Population Superpopulation), keeps children whose two parents are
both in the file, drops trios that share a person with an earlier pick, and
spreads the pick over superpopulations (round robin, then by sample id) so a
re-run gives the same list. Writes a PED file (affected status unknown) and a
one-id-per-line sample list, parents first.

    python3 scripts/select_1kgp_trios.py PED_IN N OUT_PED OUT_SAMPLES
"""

from __future__ import annotations

import sys
from collections import defaultdict


def select(path: str, n: int) -> list[list[str]]:
    with open(path) as f:
        rows = [ln.split() for ln in f][1:]
    ids = {r[1] for r in rows}
    trios = [
        r for r in rows if r[2] in ids and r[3] in ids and r[2] != "0" and r[3] != "0"
    ]
    by_pop = defaultdict(list)
    for r in sorted(trios, key=lambda r: r[1]):
        by_pop[r[6]].append(r)
    pops = sorted(by_pop)
    used: set[str] = set()
    picked: list[list[str]] = []
    i = 0
    while len(picked) < n and any(by_pop.values()):
        pop = pops[i % len(pops)]
        i += 1
        while by_pop[pop]:
            r = by_pop[pop].pop(0)
            if used.isdisjoint({r[1], r[2], r[3]}):
                used.update((r[1], r[2], r[3]))
                picked.append(r)
                break
    return picked


def main(argv: list[str]) -> int:
    src, n, out_ped, out_ids = argv[1], int(argv[2]), argv[3], argv[4]
    picked = select(src, n)
    samples: list[str] = []
    with open(out_ped, "w") as ped:
        for r in picked:
            fam, kid, dad, mom, sex = r[0], r[1], r[2], r[3], r[4]
            ped.write(
                f"{fam} {dad} 0 0 1 0\n{fam} {mom} 0 0 2 0\n{fam} {kid} {dad} {mom} {sex} 0\n"
            )
            samples += [dad, mom, kid]
    with open(out_ids, "w") as f:
        f.write("\n".join(samples) + "\n")
    print(f"{len(picked)} trios, {len(samples)} samples", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
