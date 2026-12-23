"""Generate the read-backed phase fixtures (deterministic).

    python tests/fixtures/make_phase_vcf.py

Writes, next to this file:

  phase_family.vcf       trio F1 (father, unaffected), M1 (mother, affected),
                         P1 (proband); FORMAT GT:PS:PQ:GQ:DP:AD, PS declared
  phase_family.ped       the trio
  phase_family_stat.vcf  the same genotypes with no PS or PQ (FORMAT
                         GT:GQ:DP:AD): population-phased style
  phase_family_gatk.vcf  the same with PGT / PID declared (GATK local phase),
                         phased GT without PS
  phase_haploid.vcf      an all-haploid chrM record, a mixed-ploidy chrX
                         record, a triploid record and phased diploid hets;
                         no PS in the header
  phase_expected.json    per case: its gene interval, the truth (cis / trans
                         from the planted haplotypes) and the expected verdict

Each case is one gene on chr1 (100 kb, 1 Mb apart), built from explicit
parental haplotypes: a variant is written `(offset, father, mother, proband,
options)` where a parent is an alt-allele count and the proband a GT string
whose order IS the haplotype (`1|0`: ALT on the first haplotype). Variants
with a PS share the case's phase block. Every planted site carries INFO/AF
0.001, so --max-af 0.01 keeps it.
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SAMPLES = ("F1", "M1", "P1")
AF = "0.001"

# case -> (truth, expected default verdict or None for "not listed", variants)
# A variant: (offset from the gene start, father gt, mother gt, proband GT,
# options). Options: ps (False: no PS on the call), pq, gq / ad per role
# ("p_gq", "m_ad").
P, M, E, D = "pat", "mat", "either", "denovo"
CASES: dict[str, dict] = {
    "T01": {  # paternal + maternal, phase trans: both witnesses agree
        "truth": "trans",
        "expect": ("trans", "confirmed", "transmission+phase"),
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 0, 1, "0|1", {})],
    },
    "T02": {  # paternal + maternal, unphased: transmission alone
        "truth": "trans",
        "expect": ("trans", "confirmed", "transmission"),
        "vars": [(1000, 1, 0, "0/1", {}), (5000, 0, 1, "0/1", {})],
    },
    "T03": {  # both paternal, phase cis
        "truth": "cis",
        "expect": None,
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 1, 0, "1|0", {})],
    },
    "T04": {  # paternal + a variant both parents carry, phase trans: a
        # rescue; the father carries both and is unaffected
        "truth": "trans",
        "expect": ("trans", "probable", "phase_read_backed"),
        "flags": {"parent_carries_pair": ["father"], "segregation_conflict": True},
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 1, 1, "0|1", {})],
    },
    "T05": {  # the same, phase cis
        "truth": "cis",
        "expect": None,
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 1, 1, "1|0", {})],
    },
    "T06": {  # paternal + de novo, phase trans
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 0, 0, "0|1", {})],
    },
    "T07": {  # paternal + de novo, phase cis
        "truth": "cis",
        "expect": None,
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 0, 0, "1|0", {})],
    },
    "T08": {  # paternal + maternal, read-backed phase says cis: a conflict
        "truth": "trans",
        "expect": ("trans", "probable", "transmission"),
        "flags": {"conflict": True, "conflict_with": "read_backed_phase"},
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 0, 1, "1|0", {})],
    },
    "T09": {  # both carried by both parents, different phase blocks
        "truth": "trans",
        "expect": None,
        "unphased": ("unknown", "possible", "none"),
        "vars": [(1000, 1, 1, "1|0", {}), (5000, 1, 1, "0|1", {"ps": 9})],
    },
    "T10": {  # both carried by both parents, B unphased with a PS
        "truth": "trans",
        "expect": None,
        "vars": [(1000, 1, 1, "1|0", {}), (5000, 1, 1, "0/1", {})],
    },
    "T11": {  # partner hom-alt: no pair
        "truth": "none",
        "expect": None,
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 1, 1, "1/1", {"ps": False})],
    },
    "T12": {  # paternal + de novo, phase trans, the de novo's PQ is 5
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "min_pq_20": None,
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 0, 0, "0|1", {"pq": 5})],
    },
    "T13": {  # paternal + maternal, the proband's maternal call fails GQ
        "truth": "trans",
        "expect": None,
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 0, 1, "0|1", {"p_gq": 5})],
    },
    "T14": {  # the father's call fails GQ: origin unknown, phase decides
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "vars": [(1000, 1, 0, "1|0", {"f_gq": 5}), (5000, 0, 1, "0|1", {})],
    },
    "T15": {  # the mother's 0/0 at A has 2 of 10 alt reads (a hidden
        # carrier); truth cis. Transmission without the screen says trans.
        "truth": "cis",
        "expect": ("cis", "probable", "phase_read_backed"),
        "flags": {"conflict": True, "conflict_with": "transmission"},
        "vars": [
            (1000, 1, 0, "1|0", {"m_ad": (8, 2)}),
            (5000, 0, 1, "1|0", {}),
        ],
    },
    "T16": {  # T15 with a clean 0/0 (10 ref reads): transmission vs phase
        "truth": "trans",
        "expect": ("trans", "probable", "transmission"),
        "flags": {"conflict": True, "conflict_with": "read_backed_phase"},
        "vars": [
            (1000, 1, 0, "1|0", {"m_ad": (10, 0)}),
            (5000, 0, 1, "1|0", {}),
        ],
    },
    "T17": {  # both paternal by transmission, read-backed phase trans
        "truth": "cis",
        "expect": ("trans", "possible", "phase_read_backed"),
        "flags": {"conflict": True, "conflict_with": "transmission"},
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 1, 0, "0|1", {})],
    },
    "T18": {  # maternal + a variant both parents carry, phase trans; the
        # mother carries both and is affected
        "truth": "trans",
        "expect": ("trans", "probable", "phase_read_backed"),
        "flags": {"parent_carries_pair": ["mother"], "segregation_conflict": False},
        "vars": [(1000, 0, 1, "1|0", {}), (5000, 1, 1, "0|1", {})],
    },
    "T19": {  # paternal + de novo 10 bp apart, read-backed trans
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "flags": {"close_pair": True},
        "vars": [(1000, 1, 0, "1|0", {}), (1010, 0, 0, "0|1", {})],
    },
    "T23": {  # hom-alt father, het mother: the father passed the ALT
        "truth": "trans",
        "expect": ("trans", "confirmed", "transmission"),
        "vars": [(1000, 2, 1, "0/1", {}), (5000, 0, 1, "0/1", {})],
    },
    "T24": {  # three de novo calls in one block; B's PQ is 3, C's 60
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "min_pq_20": None,
        "vars": [
            (1000, 0, 0, "1|0", {}),
            (5000, 0, 0, "0|1", {"pq": 3}),
            (9000, 0, 0, "0|1", {"pq": 60}),
        ],
    },
    "SNRPN": {  # an imprinted gene with a T06 pair
        "truth": "trans",
        "expect": ("trans", "confirmed", "phase_read_backed"),
        "flags": {"imprinted": True},
        "vars": [(1000, 1, 0, "1|0", {}), (5000, 0, 0, "0|1", {})],
    },
}

# T25: 55 unphased variants both parents carry, then one read-backed trans
# de novo pair: the pair is picked first, so the cap (50) does not hide it.
CASES["T25"] = {
    "truth": "trans",
    "expect": ("trans", "confirmed", "phase_read_backed"),
    "flags": {"pairs_truncated": True},
    "vars": [(1000 + 100 * i, 1, 1, "0/1", {}) for i in range(55)]
    + [(80_000, 0, 0, "1|0", {}), (85_000, 0, 0, "0|1", {})],
}

GENE_SPAN = 100_000


def gene_start(i: int) -> int:
    return 1_000_000 * (i + 1)


def _parent(gt: int, gq: int, ad) -> tuple[str, int, int, str]:
    a = {0: "0/0", 1: "0/1", 2: "1/1"}[gt]
    if ad is None:
        ad = {0: (30, 0), 1: (15, 15), 2: (0, 30)}[gt]
    return a, gq, sum(ad), f"{ad[0]},{ad[1]}"


def records() -> list[tuple]:
    """(chrom, pos, ref, alt, [per-sample (GT, PS, PQ, GQ, DP, AD)])."""
    out = []
    for i, (name, case) in enumerate(CASES.items()):
        base = gene_start(i)
        ps_default = base + case["vars"][0][0]
        for off, f, m, p, opt in case["vars"]:
            pos = base + off
            ff = _parent(f, opt.get("f_gq", 60), opt.get("f_ad"))
            mm = _parent(m, opt.get("m_gq", 60), opt.get("m_ad"))
            ps = opt.get("ps", ps_default)
            # an unphased call carries no PS, except T10's (ignored by VCF 4.3)
            unphased_ps = name == "T10"
            p_ps = "." if ps is False or ("|" not in p and not unphased_ps) else str(ps)
            p_ad = {"1/1": (0, 30)}.get(p, (15, 15))
            pp = (
                p,
                p_ps,
                str(opt.get("pq", ".")),
                opt.get("p_gq", 60),
                30,
                f"{p_ad[0]},{p_ad[1]}",
            )
            out.append(
                (
                    "chr1",
                    pos,
                    "A",
                    "G",
                    [
                        (ff[0], ".", ".", ff[1], ff[2], ff[3]),
                        (mm[0], ".", ".", mm[1], mm[2], mm[3]),
                        pp,
                    ],
                )
            )
    # chrM: a phased het pair in a mitochondrial "gene" (skipped by the model)
    for pos, gt in ((3000, "1|0"), (5000, "0|1")):
        out.append(
            (
                "chrM",
                pos,
                "A",
                "G",
                [
                    ("0/0", ".", ".", 60, 30, "30,0"),
                    ("0/1", ".", ".", 60, 30, "15,15"),
                    (gt, "3000", ".", 60, 30, "15,15"),
                ],
            )
        )
    return out


HEADER_COMMON = [
    "##fileformat=VCFv4.3",
    "##contig=<ID=chr1,length=248956422>",
    "##contig=<ID=chrM,length=16569>",
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
]
FMT_REST = [
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
]
PS_HDR = [
    '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
    '##FORMAT=<ID=PQ,Number=1,Type=Integer,Description="Phasing quality">',
]
GATK_HDR = [
    '##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype">',
    '##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID">',
]


def _columns() -> str:
    return "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(
        SAMPLES
    )


def write_family(path: Path, style: str) -> None:
    """style: ps (GT:PS:PQ:GQ:DP:AD), stat (no PS / PQ), gatk (PGT / PID)."""
    hdr = list(HEADER_COMMON)
    if style == "ps":
        hdr += PS_HDR
    if style == "gatk":
        hdr += GATK_HDR
    hdr += FMT_REST
    lines = [*hdr, _columns()]
    for chrom, pos, ref, alt, calls in records():
        if style == "ps":
            fmt = "GT:PS:PQ:GQ:DP:AD"
            cells = [":".join(str(x) for x in c) for c in calls]
        elif style == "stat":
            fmt = "GT:GQ:DP:AD"
            cells = [f"{c[0]}:{c[3]}:{c[4]}:{c[5]}" for c in calls]
        else:
            fmt = "GT:PGT:PID:GQ:DP:AD"
            cells = [
                f"{c[0]}:{c[0] if '|' in c[0] else '.'}:"
                f"{(str(pos) + '_A_G') if '|' in c[0] else '.'}:{c[3]}:{c[4]}:{c[5]}"
                for c in calls
            ]
        lines.append(
            f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\tAF={AF}\t{fmt}\t"
            + "\t".join(cells)
        )
    path.write_text("\n".join(lines) + "\n")


def write_haploid(path: Path) -> None:
    """Ploidy edge cases, no PS in the header: an all-haploid chrM record,
    a mixed-ploidy chrX record (male haploid, female phased het), a
    triploid record, a phased diploid het pair and an unphased het."""
    hdr = [
        "##fileformat=VCFv4.3",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chrX,length=156040895>",
        "##contig=<ID=chrM,length=16569>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tH1\tH2\tH3",
    ]
    rows = [
        ("chr1", 100, "1|0", "0|1", "0/1"),
        ("chr1", 200, "0|1", "1|1", "./1"),
        ("chr1", 300, "1/0/1", "0|1", "0/0"),
        ("chrX", 400, "1", "0|1", "0"),
        ("chrM", 500, "1", "0", "1"),
    ]
    lines = list(hdr)
    for chrom, pos, *gts in rows:
        lines.append(
            f"{chrom}\t{pos}\t.\tA\tG\t50\tPASS\tAF=0.001\tGT\t" + "\t".join(gts)
        )
    path.write_text("\n".join(lines) + "\n")


def expected() -> dict:
    out = {}
    for i, (name, case) in enumerate(CASES.items()):
        base = gene_start(i)
        out[name] = {
            "gene": name,
            "chrom": "chr1",
            "start": base,
            "end": base + GENE_SPAN,
            "truth": case["truth"],
            "expect": list(case["expect"]) if case["expect"] else None,
            "flags": case.get("flags", {}),
            "unphased": list(case["unphased"]) if case.get("unphased") else None,
            "min_pq_20": "min_pq_20" in case,
            "positions": [base + v[0] for v in case["vars"]],
        }
    out["MTGENE"] = {
        "gene": "MTGENE",
        "chrom": "chrM",
        "start": 1,
        "end": 16569,
        "truth": "trans",
        "expect": None,
        "flags": {},
        "unphased": None,
        "min_pq_20": False,
        "positions": [3000, 5000],
    }
    return out


def main() -> None:
    write_family(HERE / "phase_family.vcf", "ps")
    write_family(HERE / "phase_family_stat.vcf", "stat")
    write_family(HERE / "phase_family_gatk.vcf", "gatk")
    write_haploid(HERE / "phase_haploid.vcf")
    (HERE / "phase_family.ped").write_text(
        "fam1\tF1\t0\t0\t1\t1\nfam1\tM1\t0\t0\t2\t2\nfam1\tP1\tF1\tM1\t1\t2\n"
    )
    (HERE / "phase_expected.json").write_text(json.dumps(expected(), indent=1) + "\n")


if __name__ == "__main__":
    main()
