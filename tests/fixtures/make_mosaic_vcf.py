"""Generate the mosaic fixtures (hand-planted, no random numbers).

    python tests/fixtures/make_mosaic_vcf.py

Writes, next to this file:

  mosaic.vcf          35 sites, samples PRO DAD MOM SIB (PRO and SIB are full
                      siblings), FORMAT GT:GQ:DP:AD:ADF:ADR:PL, INFO AF
  mosaic.ped          one family; PRO and SIB are both children of DAD and MOM
  mosaic_truth.json   per site: which model lists it at the default gates and
                      the warnings a mosaic candidate carries
  mosaic_contam.vcf   40 low allele-balance proband calls (AB 0.0875-0.125)
                      with hom-ref parents: the pattern a contaminated sample
                      shows

Reserved coordinates: chr2:20,000,000-20,003,500, chrX:30,000,000,
chrM:5,000 and (the contamination file) chr2:20,100,000-20,103,900.

Every site carries INFO/AF 0.0001 unless stated. Background calls: DAD 0/0
AD 70,0 GQ 99, MOM 0/0 AD 65,0 GQ 99, SIB 0/0 AD 60,0 GQ 99. A proband het is
GQ 60 with PL(0/0) 60 unless stated, and its strand counts split the reads
evenly (ADF = ADR) unless stated.
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).parent
SAMPLES = ("PRO", "DAD", "MOM", "SIB")
FORMAT = "GT:GQ:DP:AD:ADF:ADR:PL"


def call(
    gt: str,
    ref: int,
    alt: int,
    *,
    gq: int = 99,
    adf: tuple[int, int] | None = None,
    adr: tuple[int, int] | None = None,
    pl00: int | None = None,
) -> str:
    """One sample's FORMAT values. ADF/ADR default to an even split."""
    if adf is None:
        adf = (ref - ref // 2, alt - alt // 2)
    if adr is None:
        adr = (ref - adf[0], alt - adf[1])
    if gt == "0/0":
        pl = "0,120,1800"
    elif gt == "0/1":
        pl = f"{60 if pl00 is None else pl00},0,900"
    else:
        pl = "900,90,0"
    return f"{gt}:{gq}:{ref + alt}:{ref},{alt}:{adf[0]},{adf[1]}:{adr[0]},{adr[1]}:{pl}"


DAD = call("0/0", 70, 0)
MOM = call("0/0", 65, 0)
SIB = call("0/0", 60, 0)
NO_EVIDENCE = "0/0:.:.:.:.:.:."  # a GIAB-style reference block: no depths
NO_CALL = "./.:.:.:.:.:.:."


def het(ref: int, alt: int, **kw) -> str:
    return call("0/1", ref, alt, gq=kw.pop("gq", 60), **kw)


# (id, chrom, pos, ref, alt, af, PRO, DAD, MOM, SIB, mosaic, denovo, warnings)
# `mosaic` / `denovo`: listed by that model at the default gates (proband
# PRO, --min-ab 0.25). `warnings`: what the mosaic candidate carries.
SITES: list[tuple] = []


def site(
    sid, pos, pro, *, chrom="chr2", ref="A", alt="G", af="0.0001", dad=DAD,
    mom=MOM, sib=SIB, mosaic=False, denovo=False, warnings=(), why="",
):  # fmt: skip
    SITES.append(
        {
            "id": sid,
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "af": af,
            "calls": (pro, dad, mom, sib),
            "mosaic": mosaic,
            "denovo": denovo,
            "warnings": list(warnings),
            "why": why,
        }
    )


B = 20_000_000
# ── planted mosaics: in `mosaic`, not in `denovo` ──
site("M01", B + 100, het(88, 12), mosaic=True, why="AB 0.12 at DP 100")
site("M02", B + 200, het(40, 10), mosaic=True, why="AB 0.20 at DP 50")
site("M03", B + 300, het(23, 7), mosaic=True, why="DP exactly 30")
site("M04", B + 400, het(95, 5, gq=2, pl00=2), mosaic=True, warnings=["low_gq"],
     why="AB exactly 0.05, alt exactly 5, GQ 2")  # fmt: skip
site("M05", B + 500, het(91, 9, gq=3, pl00=3), mosaic=True, warnings=["low_gq"],
     why="at the caller's 0/0 vs 0/1 crossover")  # fmt: skip
site("M06", B + 600, het(88, 12, adf=(44, 12), adr=(44, 0)), mosaic=True,
     warnings=["strand_bias"], why="every alt read forward, Fisher p 9.6e-4")  # fmt: skip
site("M07", B + 700, het(80, 15), ref="AT", alt="A", mosaic=True,
     warnings=["indel"], why="a deletion")  # fmt: skip
site("M08", B + 800, het(88, 12), dad=call("0/0", 25, 0), mosaic=True,
     warnings=["weak_parent_evidence"], why="father 25x: bound 0.113")  # fmt: skip
site("M09", B + 900, het(86, 12, adf=(43, 10), adr=(43, 2)), mosaic=True,
     warnings=["strand_bias"], why="10F/2R alt, Fisher p 0.034")  # fmt: skip
site("M10", B + 1000, het(88, 12), dad=call("0/0", 40, 0), mosaic=True,
     why="father 40x: bound 0.072, under the 0.10 warning")  # fmt: skip
# ── germline de novo: in `denovo` ──
site("N01", B + 1100, het(50, 50), denovo=True, why="AB 0.5")
site("N02", B + 1200, het(75, 25), denovo=True,
     why="AB exactly 0.25 goes to denovo, not mosaic")  # fmt: skip
# ── neither ──
site("N03", B + 1300, het(97, 3), why="3 alt reads, AB 0.03")
site("N04", B + 1400, het(36, 4), why="4 alt reads")
site("N05", B + 1500, het(20, 5), why="DP 25")
site("N06", B + 1600, het(88, 12), dad=call("0/0", 69, 1),
     why="one alt read in the father")  # fmt: skip
site("N07", B + 1700, het(88, 12), mom=call("0/0", 12, 0),
     why="mother DP 12")  # fmt: skip
site("N08", B + 1800, het(88, 12), dad=NO_CALL, why="father no-call")
site("N09", B + 1900, het(88, 12), dad=call("0/1", 35, 35), why="father 0/1")
site("N10", 30_000_000, het(88, 12), chrom="chrX", why="chrX: autosomes only")
site("N11", 5_000, het(88, 12), chrom="chrM", why="chrM: heteroplasmy")
site("N12", B + 2200, "0/1", dad="0/0", mom="0/0", sib="0/0", denovo=True,
     why="GT only: a denovo candidate, never mosaic")  # fmt: skip
site("N13", B + 2300, call("1/1", 0, 60, gq=60), denovo=True, why="hom-alt")
site("N14", B + 2400, het(88, 12), af="0.2", why="INFO/AF 0.20")
site("N15", B + 2500, het(88, 12), mom=call("0/0", 65, 0, gq=10),
     why="mother GQ 10")  # fmt: skip
site("N16", B + 2600, call("0/0", 88, 12, gq=30),
     why="proband 0/0 with 12 alt reads: the model's blind spot")  # fmt: skip
site("N17", B + 2700, het(10, 90), why="AB 0.9, above --max-ab")
site("N18", B + 2800, het(88, 12), af="0.125",
     why="INFO/AF 1/(2*4): the cohort-singleton signature")  # fmt: skip
site("N19", B + 2900, het(88, 12), dad=NO_EVIDENCE, mom=NO_EVIDENCE,
     why="GIAB-style parents without depths")  # fmt: skip
# ── siblings ──
site("S01", B + 3000, het(88, 12), sib=het(50, 50), mosaic=True,
     warnings=["sibling_germline"], why="sibling germline het")  # fmt: skip
site("S02", B + 3100, het(50, 50), sib=het(50, 50), denovo=True,
     why="germline het in both children")  # fmt: skip
site("S03", B + 3200, het(88, 12), sib=het(88, 12), mosaic=True,
     warnings=["sibling_low_af"], why="sibling low-AB call")  # fmt: skip
site("D30", B + 3300, het(70, 30), denovo=True, why="AB 0.30 at DP 100")
# ── two ALTs at one position (bcftools norm -m-) ──
site("X01", B + 3400, het(88, 12), dad=call("0/0", 35, 0), mosaic=True,
     warnings=["multiallelic_locus"], why="the father carries the other ALT")  # fmt: skip
site("X02", B + 3400, call("0/0", 100, 0), alt="T", dad=het(35, 35),
     why="the other ALT, carried by the father")  # fmt: skip

CONTIGS = (("chr2", 243_199_373), ("chrM", 16_569), ("chrX", 156_040_895))


def header() -> list[str]:
    return [
        "##fileformat=VCFv4.2",
        *(f"##contig=<ID={c},length={n}>" for c, n in CONTIGS),
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
        '##FORMAT=<ID=ADF,Number=R,Type=Integer,Description="Forward-strand allele depths">',
        '##FORMAT=<ID=ADR,Number=R,Type=Integer,Description="Reverse-strand allele depths">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled likelihoods">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES),
    ]


def _order(s: dict) -> tuple:
    return ([c for c, _ in CONTIGS].index(s["chrom"]), s["pos"], s["alt"])


def record(s: dict) -> str:
    fmt = "GT" if all(c in ("0/1", "0/0") for c in s["calls"]) else FORMAT
    return "\t".join(
        [s["chrom"], str(s["pos"]), s["id"], s["ref"], s["alt"], "50", "PASS",
         f"AF={s['af']}", fmt, *s["calls"]]
    )  # fmt: skip


def contam_sites() -> list[dict]:
    """40 proband calls at AB 7/80..10/80 (0.0875-0.125), parents hom-ref."""
    out = []
    for i in range(40):
        alt = 7 + i % 4
        out.append(
            {
                "id": f"C{i + 1:02d}",
                "chrom": "chr2",
                "pos": 20_100_000 + 100 * i,
                "ref": "C",
                "alt": "T",
                "af": "0.0001",
                "calls": (het(80 - alt, alt), DAD, MOM, SIB),
            }
        )
    return out


def main() -> None:
    sites = sorted(SITES, key=_order)
    assert len(sites) == 35, len(sites)
    (HERE / "mosaic.vcf").write_text(
        "\n".join([*header(), *(record(s) for s in sites)]) + "\n"
    )
    (HERE / "mosaic_contam.vcf").write_text(
        "\n".join([*header(), *(record(s) for s in contam_sites())]) + "\n"
    )
    (HERE / "mosaic.ped").write_text(
        "FAM1\tDAD\t0\t0\t1\t1\n"
        "FAM1\tMOM\t0\t0\t2\t1\n"
        "FAM1\tPRO\tDAD\tMOM\t2\t2\n"
        "FAM1\tSIB\tDAD\tMOM\t1\t2\n"
    )
    truth = {
        s["id"]: {
            k: s[k]
            for k in (
                "chrom",
                "pos",
                "ref",
                "alt",
                "mosaic",
                "denovo",
                "warnings",
                "why",
            )
        }
        for s in sites
    }
    (HERE / "mosaic_truth.json").write_text(json.dumps(truth, indent=1) + "\n")


if __name__ == "__main__":
    main()
