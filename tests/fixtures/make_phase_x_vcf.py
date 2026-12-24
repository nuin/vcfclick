"""Generate the read-backed phase fixtures on chrX (deterministic).

    python tests/fixtures/make_phase_x_vcf.py

Writes, next to this file:

  phase_x.vcf            F1 (father), M1 (mother), D1 (daughter), S1 (son);
                         FORMAT GT:PS:PQ:GQ:DP:AD, PS declared
  phase_x.ped            both children of F1 x M1
  phase_x_expected.json  per case: its gene interval, the child it is for,
                         the truth (cis / trans from the planted haplotypes)
                         and the verdict the default run must give (None:
                         the gene is not listed)

No chrX position exceeds the GRCh37 chrX length, so the build reads
`unknown`: PAR cases sit at 1.0-1.5 Mb (PAR1 on every build) and non-PAR
cases at 50-54 Mb (NPX on every build). On non-PAR X the father and the son
are written haploid (`1`, stored gt 2; `0`, stored gt 0); in PAR everyone
is diploid. A child's GT order IS the haplotype (`1|0`: ALT on the first
haplotype); a child's phased calls share the case's phase block.
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SAMPLES = ("F1", "M1", "D1", "S1")
GENE_SPAN = 100_000

# case -> (region, child, truth, expect, variants). A variant is
# (offset, father, mother, daughter, son) GT strings.
CASES: dict[str, dict] = {
    # daughter, non-PAR: paternal (hemizygous father) + maternal, phase trans
    "XTRANS1": {
        "region": "npx",
        "child": "D1",
        "truth": "trans",
        "expect": ("trans", "confirmed", "transmission+phase"),
        "vars": [(1000, "1", "0/0", "1|0", "0"), (5000, "0", "0/1", "0|1", "0")],
    },
    # daughter, non-PAR: maternal + de novo, phase trans (phase alone)
    "XTRANS2": {
        "region": "npx",
        "child": "D1",
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "vars": [(1000, "0", "0/1", "1|0", "0"), (5000, "0", "0/0", "0|1", "0")],
    },
    # daughter, non-PAR: maternal + de novo, phase cis: never a pair
    "XCIS": {
        "region": "npx",
        "child": "D1",
        "truth": "cis",
        "expect": None,
        "vars": [(1000, "0", "0/1", "1|0", "0"), (5000, "0", "0/0", "1|0", "0")],
    },
    # son, non-PAR: two phased het calls, artefacts of a hemizygous male
    "XMALE": {
        "region": "npx",
        "child": "S1",
        "truth": "trans",
        "expect": None,
        "vars": [(1000, "0", "0/1", "0/0", "1|0"), (5000, "0", "0/1", "0/0", "0|1")],
    },
    # daughter, non-PAR: a het father call (an artefact: origin unknown) +
    # maternal, phase trans (phase alone)
    "XHETF": {
        "region": "npx",
        "child": "D1",
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "vars": [(1000, "0/1", "0/0", "1|0", "0"), (5000, "0", "0/1", "0|1", "0")],
    },
    # daughter, non-PAR: paternal + maternal by transmission, phase cis: a
    # conflict, listed, never confirmed
    "XCONF": {
        "region": "npx",
        "child": "D1",
        "truth": "cis",
        "expect": ("trans", "probable", "transmission"),
        "vars": [(1000, "1", "0/0", "1|0", "0"), (5000, "0", "0/1", "1|0", "0")],
    },
    # son, PAR: paternal + maternal, phase trans
    "XPAR1": {
        "region": "par",
        "child": "S1",
        "truth": "trans",
        "expect": ("trans", "confirmed", "transmission+phase"),
        "vars": [
            (1000, "0/1", "0/0", "0/0", "1|0"),
            (5000, "0/0", "0/1", "0/0", "0|1"),
        ],
    },
    # son, PAR: paternal + de novo, phase trans (phase alone)
    "XPAR2": {
        "region": "par",
        "child": "S1",
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "vars": [
            (1000, "0/1", "0/0", "0/0", "1|0"),
            (5000, "0/0", "0/0", "0/0", "0|1"),
        ],
    },
    # daughter, PAR: paternal + de novo, phase cis: never a pair
    "XPARCIS": {
        "region": "par",
        "child": "D1",
        "truth": "cis",
        "expect": None,
        "vars": [
            (1000, "0/1", "0/0", "1|0", "0/0"),
            (5000, "0/0", "0/0", "1|0", "0/0"),
        ],
    },
}


def gene_start(name: str) -> int:
    order = [n for n, c in CASES.items() if c["region"] == CASES[name]["region"]]
    i = order.index(name)
    if CASES[name]["region"] == "par":
        return 1_000_000 + 200_000 * i
    return 50_000_000 + 1_000_000 * i


def _cell(gt: str, ps: str) -> str:
    alts = sum(1 for a in gt.replace("|", "/").split("/") if a == "1")
    n = len(gt.replace("|", "/").split("/"))
    ad = {0: "30,0", 1: "15,15", 2: "0,30"}[alts if n == 2 else 2 * alts]
    return f"{gt}:{ps if '|' in gt else '.'}:.:60:30:{ad}"


def lines() -> list[str]:
    out = [
        "##fileformat=VCFv4.3",
        "##contig=<ID=chrX,length=156040895>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
        '##FORMAT=<ID=PQ,Number=1,Type=Integer,Description="Phasing quality">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES),
    ]
    recs = []
    for name, case in CASES.items():
        base = gene_start(name)
        ps = str(base + case["vars"][0][0])
        for off, *gts in case["vars"]:
            cells = [_cell(g, ps) for g in gts]
            recs.append((base + off, "\t".join(cells)))
    for pos, cells in sorted(recs):
        out.append(
            f"chrX\t{pos}\t.\tA\tG\t50\tPASS\tAF=0.001\tGT:PS:PQ:GQ:DP:AD\t{cells}"
        )
    return out


def expected() -> dict:
    out = {}
    for name, case in CASES.items():
        base = gene_start(name)
        out[name] = {
            "gene": name,
            "chrom": "chrX",
            "start": base,
            "end": base + GENE_SPAN,
            "region": case["region"],
            "child": case["child"],
            "truth": case["truth"],
            "expect": list(case["expect"]) if case["expect"] else None,
            "positions": [base + v[0] for v in case["vars"]],
        }
    return out


def main() -> None:
    (HERE / "phase_x.vcf").write_text("\n".join(lines()) + "\n")
    (HERE / "phase_x.ped").write_text(
        "fam1\tF1\t0\t0\t1\t1\nfam1\tM1\t0\t0\t2\t1\n"
        "fam1\tD1\tF1\tM1\t2\t2\nfam1\tS1\tF1\tM1\t1\t2\n"
    )
    (HERE / "phase_x_expected.json").write_text(json.dumps(expected(), indent=1) + "\n")


if __name__ == "__main__":
    main()
