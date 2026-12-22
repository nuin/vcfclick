"""A three-generation cohort for `db trio --lineage` (deterministic).

Nothing is committed: tests/test_trio_lineage.py writes the VCF and PED files
into a temporary directory from `sites()` and `ped()`.

    famA   PGF PGM (paternal grandparents)   MGF MGM (maternal grandparents)
           F = child of PGF, PGM             M = child of MGF, MGM
           C1 = child of F, M (the proband)  UGF = an unrelated founder
    famB   FB MB, and K1 their child (no grandparents in the pedigree)

Background sites (chr1..chr3, INFO/AF 0.2-0.5, so --max-af 0.01 drops them)
are Mendelian for the true parents and give the Mendelian-error check of each
link enough informative sites. UGF is unrelated to everyone: a PED naming it
F's father (`ped(swap_f_father=True)`) or C1's father makes that link fail.

Planted sites (chr1 from 200,000,000, INFO/AF 0.001) carry the lineage cases;
`PLANTED` says the expected label of each. Every call is explicit, 0/0
included, with FORMAT GT:AD:GQ:DP.
"""

from __future__ import annotations

import random
import sys
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent.parent))

from tests.fixtures._vcfgen import Site  # noqa: E402

SEED = 20261221
N_BACKGROUND = 900
SAMPLES = ["PGF", "PGM", "MGF", "MGM", "F", "M", "C1", "UGF", "FB", "MB", "K1"]
CONTIGS = ("chr1", "chr2", "chr3")

TRUE_PARENTS = {
    "F": ("PGF", "PGM"),
    "M": ("MGF", "MGM"),
    "C1": ("F", "M"),
    "K1": ("FB", "MB"),
}
FOUNDERS = ("PGF", "PGM", "MGF", "MGM", "UGF", "FB", "MB")

HOM_REF = "0/0:40,0:99:40"
HET = "0/1:20,20:99:40"
HOM_ALT = "1/1:0,40:99:40"
NO_CALL = "./.:.:.:."
GT = {0: HOM_REF, 1: HET, 2: HOM_ALT}

PLANTED_START = 200_000_000

# (name, {sample: call}, expected lineage of C1's dominant candidate there, or
# None for a site that is no dominant candidate of C1). A call is an alt count
# or a full FORMAT string. Unlisted samples are 0/0.
_P = "paternal"
_Q = "maternal"
PLANTED: list[tuple[str, dict, dict | None]] = [
    ("S1_pgf", {"PGF": 1, "F": 1, "C1": 1},
     {"parent": _P, "status": "confirmed", "grandparent": "paternal_grandfather",
      "sample": "PGF"}),
    ("S2_pgm", {"PGM": 1, "F": 1, "C1": 1},
     {"parent": _P, "status": "confirmed", "grandparent": "paternal_grandmother",
      "sample": "PGM"}),
    ("S3_mgf", {"MGF": 1, "M": 1, "C1": 1},
     {"parent": _Q, "status": "confirmed", "grandparent": "maternal_grandfather",
      "sample": "MGF"}),
    ("S4_mgm", {"MGM": 1, "M": 1, "C1": 1},
     {"parent": _Q, "status": "confirmed", "grandparent": "maternal_grandmother",
      "sample": "MGM"}),
    ("S5_both_het", {"PGF": 1, "PGM": 1, "F": 1, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "paternal_grandmother"]}),
    ("S6_homalt_gp", {"PGF": 2, "PGM": 1, "F": 1, "C1": 1},
     {"parent": _P, "status": "confirmed", "grandparent": "paternal_grandfather",
      "sample": "PGF"}),
    ("S7_arose", {"F": 1, "C1": 1},
     {"parent": _P, "status": "arose_in_parent_candidate",
      "grandparent": "arose_in_parent"}),
    ("S8_homalt_parent_zero_gp", {"PGM": 1, "F": 2, "C1": 1},
     {"parent": _P, "status": "inconsistent", "grandparent": None,
      "note": "deletion_or_upd_possible"}),
    ("S9_gp_nocall", {"PGF": NO_CALL, "F": 1, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "arose_in_parent"],
      "reason": "no_call"}),
    ("S10_both_gp_nocall", {"MGF": NO_CALL, "MGM": NO_CALL, "M": 1, "C1": 1},
     {"parent": _Q, "status": "unknown", "grandparent": None,
      "reason": "grandparents_unknown"}),
    ("S11_denovo", {"C1": 1}, None),
    ("S18_low_gq_carrier", {"PGF": "0/1:20,20:5:40", "F": 1, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "arose_in_parent"],
      "reason": "low_quality_carrier"}),
    # passes the variant gate (DP 10), fails the strict zero gate (DP 20)
    ("S19_shallow_zero", {"PGF": "0/0:12,0:99:12", "F": 1, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "arose_in_parent"],
      "reason": "weak_reference"}),
    ("S20_zero_with_alt_reads", {"PGF": "0/0:36,4:99:40", "F": 1, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "arose_in_parent"],
      "reason": "weak_reference"}),
    ("S21_low_ab_carrier", {"PGF": "0/1:36,4:99:40", "F": 1, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "arose_in_parent"],
      "reason": "low_ab_carrier"}),
    ("S22_mosaic_parent", {"F": "0/1:33,7:99:40", "C1": 1},
     {"parent": _P, "status": "arose_in_parent_candidate",
      "grandparent": "arose_in_parent", "possible_parental_mosaic": True}),
    # hom-ref without allele depths: GQ and DP pass, so it is still zero
    ("S23_zero_without_ad", {"PGF": "0/0:.:99:40", "PGM": "0/0:.:99:40",
                             "F": 1, "C1": 1},
     {"parent": _P, "status": "arose_in_parent_candidate",
      "grandparent": "arose_in_parent"}),
    # hom-ref with no GQ: a missing GQ fails the strict zero gate
    ("S24_zero_without_gq", {"PGF": "0/0:40,0:.:40", "F": 1, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "arose_in_parent"],
      "reason": "weak_reference"}),
    ("S25_homalt_parent_one_carrier", {"PGF": 1, "PGM": NO_CALL, "F": 2, "C1": 1},
     {"parent": _P, "status": "ambiguous", "grandparent": None,
      "candidates": ["paternal_grandfather", "paternal_grandmother"],
      "carriers": ["paternal_grandfather"], "reason": "no_call"}),
    ("S26_homalt_parent_both_carriers", {"PGF": 1, "PGM": 1, "F": 2, "C1": 1},
     {"parent": _P, "status": "confirmed", "grandparent": "both"}),
    ("S27_famB", {"FB": 1, "K1": 1}, None),
]  # fmt: skip

# Compound-het genes: (gene, start, end, [(pos, calls, expected lineage)]).
GENES: list[tuple[str, int, int, list]] = [
    ("GL1", 210_000_000, 210_050_000, [
        (210_001_000, {"PGF": 1, "F": 1, "C1": 1},
         {"parent": _P, "status": "confirmed",
          "grandparent": "paternal_grandfather", "sample": "PGF"}),
        (210_020_000, {"MGM": 1, "M": 1, "C1": 1},
         {"parent": _Q, "status": "confirmed",
          "grandparent": "maternal_grandmother", "sample": "MGM"}),
    ]),
    ("GL3", 211_000_000, 211_050_000, [
        (211_001_000, {"F": 1, "C1": 1},
         {"parent": _P, "status": "arose_in_parent_candidate",
          "grandparent": "arose_in_parent"}),
        (211_020_000, {"MGF": 1, "M": 1, "C1": 1},
         {"parent": _Q, "status": "confirmed",
          "grandparent": "maternal_grandfather", "sample": "MGF"}),
    ]),
]  # fmt: skip
GENE_STATUS = {"GL1": "confirmed", "GL3": "arose_in_parent_candidate"}


def _call(value) -> str:
    return GT[value] if isinstance(value, int) else value


def _planted_positions() -> dict[str, int]:
    return {name: PLANTED_START + k * 100_000 for k, (name, _, _) in enumerate(PLANTED)}


def expected_dominant() -> dict[int, dict]:
    """{pos: expected lineage} of every dominant candidate of C1."""
    out = {}
    pos = _planted_positions()
    for name, _calls, lineage in PLANTED:
        if lineage is not None:
            out[pos[name]] = lineage
    for _gene, _lo, _hi, alleles in GENES:
        for p, _calls, lineage in alleles:
            out[p] = lineage
    return out


def sites() -> list[Site]:
    rnd = random.Random(SEED)
    out: list[Site] = []
    for i in range(N_BACKGROUND):
        p = rnd.uniform(0.2, 0.5)
        hap: dict[str, tuple[int, int]] = {}
        for s in FOUNDERS:
            hap[s] = (int(rnd.random() < p), int(rnd.random() < p))
        for child in ("F", "M", "C1", "K1"):
            f, m = TRUE_PARENTS[child]
            hap[child] = (rnd.choice(hap[f]), rnd.choice(hap[m]))
        contig = CONTIGS[i % len(CONTIGS)]
        out.append(
            Site(
                contig,
                10_000 + (i // len(CONTIGS)) * 50_000,
                rnd.choice("ACG"),
                "T",
                tuple(GT[sum(hap[s])] for s in SAMPLES),
                info=f"AF={rnd.uniform(0.2, 0.5):.3f}",
                fmt="GT:AD:GQ:DP",
            )
        )
    pos = _planted_positions()
    planted = [(pos[name], calls) for name, calls, _ in PLANTED]
    planted += [
        (p, calls) for _g, _lo, _hi, alleles in GENES for p, calls, _ in alleles
    ]
    for p, calls in planted:
        out.append(
            Site(
                "chr1",
                p,
                "A",
                "G",
                tuple(_call(calls.get(s, 0)) for s in SAMPLES),
                info="AF=0.001",
                fmt="GT:AD:GQ:DP",
            )
        )
    return sorted(out, key=lambda s: (CONTIGS.index(s.chrom), s.pos))


def ped(*, f_father: str = "PGF", c1_father: str = "F", c1_mother: str = "M") -> str:
    rows = [
        ("famA", "PGF", "0", "0", 1, 0),
        ("famA", "PGM", "0", "0", 2, 0),
        ("famA", "MGF", "0", "0", 1, 0),
        ("famA", "MGM", "0", "0", 2, 0),
        ("famA", "UGF", "0", "0", 1, 0),
        ("famA", "F", f_father, "PGM", 1, 1),
        ("famA", "M", "MGF", "MGM", 2, 1),
        ("famA", "C1", c1_father, c1_mother, 1, 2),
        ("famB", "FB", "0", "0", 1, 0),
        ("famB", "MB", "0", "0", 2, 0),
        ("famB", "K1", "FB", "MB", 1, 2),
    ]
    return "".join("\t".join(map(str, r)) + "\n" for r in rows)


# ── an independent count of the Mendelian-error check, from the calls ──


def _parse(call: str) -> dict | None:
    gt, ad, gq, dp = call.split(":")
    if gt.startswith("."):
        return None
    return {
        "gt": sum(int(a) for a in gt.split("/")),
        "gq": None if gq == "." else int(gq),
        "dp": None if dp == "." else int(dp),
    }


def mendel_counts(child: str, father: str, mother: str, *, min_gq=20, min_dp=10):
    """(informative, errors) of one link over the autosomal sites, by the
    rules of cli/trio_lineage.py, computed from the generated calls."""
    idx = {s: i for i, s in enumerate(SAMPLES)}
    n_inf = n_err = 0
    for site in sites():
        calls = []
        for s in (child, father, mother):
            c = _parse(site.gts[idx[s]])
            if c is None or (c["gq"] is not None and c["gq"] < min_gq):
                calls = None
                break
            if c["dp"] is not None and c["dp"] < min_dp:
                calls = None
                break
            calls.append(c["gt"])
        if calls is None:
            continue
        c, f, m = calls
        if not (c or f or m):
            continue
        n_inf += 1
        if (
            (c > 0 and f == 0 and m == 0)
            or (c == 0 and 2 in (f, m))
            or (c == 2 and 0 in (f, m))
            or (c == 1 and f == 2 and m == 2)
        ):
            n_err += 1
    return n_inf, n_err
