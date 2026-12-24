"""Synthetic chain files, GRCh38 FASTAs and GRCh37 inputs for the
liftover tests (no patient data, no downloaded chain).

The small world (tests/test_liftover.py), 1-based, source -> GRCh38:

    chain 1  chr1 1001..1200   -> chr1 101..300   plus   (D = S - 900)
             chr1 1201..1250      gap in the source (dq 10)
             chr1 1251..1550   -> chr1 311..610   plus   (D = S - 940)
    chain 2  chr1 5001..5400   -> chr1 2101..2500 minus  (D = 7501 - S)
    chain 3  chr1 1101..1150   -> chr2 1..50      plus   (nested in chain 1:
                                                          ambiguous)
    chain 4  chr1 7001..7100   -> chr1_KI270706v1_random (not primary)
    chain 5  chrM 1..100       -> chrM 51..150    plus   (hg19 chrM, 16571)
    chain 6  chr3 1..100       -> chr3 1..100     plus   (no chr3 in the FASTA)

chr1 2001..4000 of the source has no chain (unmapped).

The benchmark world (tests/test_liftover_benchmark.py) lifts the
`db rank` test world (GRCh38 chr1 1..12000) from GRCh37:

    chain 1  chr1 501..5500    -> chr1 1..5000     plus   (D = S - 500)
    chain 2  chr1 20001..27000 -> chr1 5001..12000 minus  (D = 32001 - S)
"""

from __future__ import annotations

import csv
import io
import random
from pathlib import Path

GRCH37_CHR1 = 249250621
GRCH38_CHR1 = 248956422
_COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _seq(length: int, seed: int, forced: dict[int, str]) -> list[str]:
    rnd = random.Random(seed)
    seq = [rnd.choice("ACGT") for _ in range(length)]
    for pos, bases in forced.items():
        for i, b in enumerate(bases):
            seq[pos - 1 + i] = b
    return seq


def write_fasta(path: Path, contigs: dict[str, str]) -> Path:
    """A FASTA with a samtools-style .fai beside it."""
    fai = []
    offset = 0
    with path.open("w") as fh:
        for name, seq in contigs.items():
            head = f">{name}\n"
            fh.write(head)
            offset += len(head)
            width = 60
            fai.append(f"{name}\t{len(seq)}\t{offset}\t{width}\t{width + 1}")
            for i in range(0, len(seq), width):
                line = seq[i : i + width] + "\n"
                fh.write(line)
                offset += len(line)
    Path(f"{path}.fai").write_text("\n".join(fai) + "\n")
    return path


# ───────────────────────────── the small world ─────────────────────────────

SMALL_FORCED = {
    101: "G",  # source 1001 REF A: ref_mismatch
    110: "C",  # source 1010 C>A: chr1 110
    120: "A",  # source chr1 1020 A>T: chr1 120
    300: "T",  # source 1200 (the last base of block 1) T>G: chr1 300
    360: "GAT",  # source 1300 GA>G: chr1 360 GA>G
    2200: "CT",  # source 5300 A>ACT (minus): chr1 2200 C>CAG
    2299: "GCA",  # source 5200 TG>T (minus): chr1 2299 GC>G
    2400: "CG",  # 2400 C: source 5101 A>G is a swap; 2401 G: 5100 C>T -> G>A
}

SMALL_CHAIN = """\
chain 1000 chr1 249250621 + 1000 1550 chr1 3000 + 100 610 1
200 50 10
300

chain 900 chr1 249250621 + 5000 5400 chr1 3000 - 500 900 2
400

chain 800 chr1 249250621 + 1100 1150 chr2 1000 + 0 50 3
50

chain 700 chr1 249250621 + 7000 7100 chr1_KI270706v1_random 200 + 0 100 4
100

chain 600 chrM 16571 + 0 100 chrM 200 + 50 150 5
100

chain 500 chr3 198022430 + 0 100 chr3 198295559 + 0 100 6
100
"""


def small_fasta(path: Path) -> Path:
    chr1 = _seq(3000, 1, SMALL_FORCED)
    # soft-mask the minus-strand region: the lift reads it upper case
    for i in range(2000, 2600):
        chr1[i] = chr1[i].lower()
    return write_fasta(
        path,
        {
            "chr1": "".join(chr1),
            "chr2": "".join(_seq(1000, 2, {})),
            "chrM": "".join(_seq(200, 3, {})),
            "chr1_KI270706v1_random": "".join(_seq(200, 4, {})),
        },
    )


SMALL_HEADER = f"""##fileformat=VCFv4.2
##contig=<ID=1,length={GRCH37_CHR1}>
##contig=<ID=MT,length=16569>
##reference=file:///synthetic/hs37d5.fa
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=XX,Number=1,Type=String,Description="Kept as is">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
"""

# (chrom, pos, id, ref, alt, expected): expected is (pos, ref, alt) on
# GRCh38 chr1, or the rejection reason. Worked out by hand from the chain
# table above and SMALL_FORCED.
SMALL_RECORDS = (
    ("1", 1010, "v01", "C", "A", (110, "C", "A")),
    ("1", 1001, "v02", "A", "C", "ref_mismatch"),
    ("1", 1200, "v03", "T", "G", (300, "T", "G")),
    ("1", 1199, "v04", "AT", "A", "spans_gap"),  # the junction is in the gap
    ("1", 1200, "v05", "T", "TA", "spans_gap"),  # insertion at the block end
    ("1", 1220, "v06", "A", "G", "unmapped"),  # in the gap
    ("1", 1120, "v07", "A", "G", "ambiguous"),  # chains 1 and 3
    ("1", 1300, "v08", "GA", "G", (360, "GA", "G")),
    ("1", 3000, "v09", "A", "G", "unmapped"),
    ("1", 5100, "v10", "C", "T", (2401, "G", "A")),
    ("1", 5101, "v11", "A", "G", "ref_alt_swap"),
    # minus deletion: 5200 -> 2301, 5201 -> 2300; rc(TG) = CA at 2300;
    # re-anchored on 2299 (G): 2299 GC>G
    ("1", 5200, "v12", "TG", "T", (2299, "GC", "G")),
    # minus insertion: 5300 -> 2201 (T = rc A), the base after it, 5301,
    # -> 2200 (C); inserted rc(CT) = AG between 2200 and 2201: 2200 C>CAG
    ("1", 5300, "v13", "A", "ACT", (2200, "C", "CAG")),
    ("chr1", 1020, "v14", "A", "T", (120, "A", "T")),
    ("1", 7050, "v15", "A", "G", "target_not_primary"),
    ("GL000192.1", 10, "v16", "A", "G", "unmapped_contig"),
    ("MT", 10, "v17", "A", "G", "source_length_mismatch"),  # b37 MT, hg19 chain
    ("3", 50, "v18", "A", "G", "target_contig_missing"),
    ("1", 1030, "v19", "A", "<DEL>", "unsupported_allele"),
    ("1", 1031, "v20", "A", "*", "unsupported_allele"),
    ("1", 5400, "v21", "AC", "A", "spans_gap"),  # past the minus block end
)


def small_vcf(path: Path, records=SMALL_RECORDS, header: str = SMALL_HEADER) -> Path:
    lines = [header.rstrip("\n")]
    for chrom, pos, vid, ref, alt, _exp in records:
        lines.append(
            f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t50\tPASS\tDP=10;XX=k{vid}\t"
            "GT:DP\t0/1:10"
        )
    path.write_text("\n".join(lines) + "\n")
    return path


# ───────────────────────────── the benchmark world ─────────────────────────────

WORLD_CHAIN = """\
chain 1000 chr1 249250621 + 500 5500 chr1 12000 + 0 5000 1
5000

chain 900 chr1 249250621 + 20000 27000 chr1 12000 - 0 7000 2
7000
"""


def to37(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """A GRCh38 world variant as it is on GRCh37 (the inverse of
    WORLD_CHAIN). Only substitutions on the minus chain."""
    if pos + max(len(ref), 1) - 1 <= 5000:
        return pos + 500, ref, alt
    if len(ref) != len(alt) or ref in ("", "-"):
        raise ValueError("the fixture inverts substitutions only on the minus chain")
    return 32001 - pos - len(ref) + 1, revcomp(ref), revcomp(alt)


def world_fasta(path: Path, vcfs: list[Path], extra: dict[int, str]) -> Path:
    """GRCh38 chr1 of 12000 bases holding every REF of `vcfs` and `extra`."""
    forced = dict(extra)
    for v in vcfs:
        for line in v.read_text().splitlines():
            if line and not line.startswith("#"):
                c = line.split("\t")
                forced[int(c[1])] = c[3]
    return write_fasta(path, {"chr1": "".join(_seq(12000, 11, forced))})


def vcf_to37(src: Path, dst: Path) -> Path:
    """The GRCh37 copy of a world VCF: contig `1` with GRCh37's length,
    every record moved through to37 (INFO and FORMAT unchanged)."""
    out, rows = [], []
    for line in src.read_text().splitlines():
        if line.startswith("##contig="):
            out.append(f"##contig=<ID=1,length={GRCH37_CHR1}>")
        elif line.startswith("#"):
            out.append(line)
        elif line:
            c = line.split("\t")
            p, r, a = to37(int(c[1]), c[3], c[4])
            rows.append((p, "\t".join(["1", str(p), c[2], r, a, *c[5:]])))
    out += [r for _p, r in sorted(rows)]
    dst.write_text("\n".join(out) + "\n")
    return dst


def export_a_to37(text: str) -> str:
    rows = list(csv.reader(io.StringIO(text), delimiter="\t"))
    head = rows[0]
    i_pos, i_ref, i_alt = (
        head.index("Start"),
        head.index("Reference"),
        head.index("Alternate"),
    )
    for r in rows[1:]:
        p, ref, alt = to37(int(r[i_pos]), r[i_ref], r[i_alt])
        r[i_pos], r[i_ref], r[i_alt] = str(p), ref, alt
    return "".join("\t".join(r) + "\n" for r in rows)


def export_b_to37(text: str) -> str:
    from benchmark.emedgene.match import parse_variant

    lines = text.splitlines()
    pre = [x.replace("GRCh38", "GRCh37") for x in lines[:2]]
    rows = list(csv.reader(io.StringIO("\n".join(lines[2:]))))
    out = [*pre, ",".join(rows[0])]
    i = rows[0].index("Variant")
    for r in rows[1:]:
        _c, p, ref, alt = parse_variant(r[i])
        p, ref, alt = to37(p, ref, alt)
        r[i] = f"1:{p}:{ref}:{alt}"
        out.append(",".join(f'"{x}"' for x in r))
    return "\n".join(out) + "\n"


def truth_to37(text: str) -> str:
    out = []
    for t in filter(None, text.split(";")):
        _c, p, r, a = t.split(":")
        p, r, a = to37(int(p), r, a)
        out.append(f"1:{p}:{r}:{a}")
    return ";".join(out)
