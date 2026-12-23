"""Synthetic solved cases for `benchmark-emedgene` (no patient data).

Every case is built from the `db rank` test world (tests/test_rank.py
build_store: GENEA chr1:500-3500 with the seizure disease, GENEB
1500-2500, GENEC 5500-7500, GENED 8000-9000) and a background of calls
(GENEB hom at 2000, GENEC hets at 6000 and 7000, GENED het at 8500) into
which the causal variant is spiked:

    row case_id        input               truth                       export
    1   PT-ALPHA-01    VCF, spike 1000     chr1:1000:A:G + GENEA       A, rank 1
    2   PT-BRAVO-02    DB SOLO2, del 1200  chr1:1200:AC:A + GENEA      A, rank 2,
                                                                       unanchored
                                                                       1201 C>-
    3   PT-CHARLIE-03  DB SOLO3            chr1:6000/7000 + GENEC      B, no chr
    4   PT-DELTA-04    DB SOLO4            chr1:9999:A:T + GENEZ       A, absent
    5   PT-ECHO-05     VCF trio            chr1:1000:A:G + GENEA       B, alias
                                                                       OLDGA1
    6   PT-FOXTROT-06  DB SOLO6            GENEB only                  A, tie at 2
    7   PT-GOLF-07     DB SOLO2            GENEA                       missing file
    8   PT-HOTEL-08    VCF missing         GENEA                       A
    9   PT-INDIA-09    VCF not a VCF       GENEA                       A
    10  PT-JULIET-10   DB, SOLO9 absent    GENEA                       A

Layout A is a TSV (header row 1, a rank column, `chr` prefix); layout B a
CSV with two preamble lines (header row 3), one variant column, no prefix,
rank = row order, and a preamble line naming PREAMBLE_ID. Both carry
a score / classification column.
"""

from __future__ import annotations

from pathlib import Path

CASE_IDS = (
    "PT-ALPHA-01",
    "PT-BRAVO-02",
    "PT-CHARLIE-03",
    "PT-DELTA-04",
    "PT-ECHO-05",
    "PT-FOXTROT-06",
    "PT-GOLF-07",
    "PT-HOTEL-08",
    "PT-INDIA-09",
    "PT-JULIET-10",
)
COHORT_SAMPLES = ("SOLO2", "SOLO3", "SOLO4", "SOLO6")
SEIZURE, CATARACT = "HP:0001250", "HP:0000518"
PREAMBLE_ID = "PT-PREAMBLE-77"

_HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000000>
##FILTER=<ID=PASS,Description="All filters passed">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
"""
HET, HOM, REF = "0/1:99:30:15,15", "1/1:99:30:0,30", "0/0:99:30:30,0"
BACKGROUND = (
    (2000, "C", "T", HOM),
    (6000, "G", "C", HET),
    (7000, "C", "G", HET),
    (8500, "T", "A", HET),
)


def _vcf(path: Path, samples: tuple[str, ...], rows) -> Path:
    lines = [_HEADER.rstrip("\n")]
    lines.append(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)
    )
    for pos, ref, alt, gts in sorted(rows):
        lines.append(
            f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:GQ:DP:AD\t" + "\t".join(gts)
        )
    path.write_text("\n".join(lines) + "\n")
    return path


def write_solo_vcf(path: Path) -> Path:
    """Case 1: one sample, the background plus the spiked GENEA het."""
    rows = [(p, r, a, (g,)) for p, r, a, g in BACKGROUND]
    rows.append((1000, "A", "G", (HET,)))
    return _vcf(path, ("SOLO1",), rows)


def write_cohort_vcf(path: Path) -> Path:
    """Cases 2, 3, 4, 6, 7: four singletons in one database; SOLO2 carries
    the spiked GENEA deletion at 1200."""
    n = len(COHORT_SAMPLES)
    rows = [(p, r, a, (g,) * n) for p, r, a, g in BACKGROUND]
    rows.append((1200, "AC", "A", (HET, REF, REF, REF)))
    return _vcf(path, COHORT_SAMPLES, rows)


HGNC = (
    "hgnc_id\tsymbol\tname\tstatus\tprev_symbol\talias_symbol\tentrez_id\t"
    "ensembl_gene_id\n"
    "HGNC:90101\tGENEA\tgene a\tApproved\tOLDGA1\t\t\t\n"
    "HGNC:90102\tGENEB\tgene b\tApproved\t\t\t\t\n"
    "HGNC:90103\tGENEC\tgene c\tApproved\t\t\t\t\n"
)

MAP_A = """build = "GRCh38"
delimiter = "\\t"
header_row = 1
chrom_style = "auto"
rank_order = "ascending"

[columns]
gene = "Gene Symbol"
chrom = "Chr"
pos = "Start"
ref = "Reference"
alt = "Alternate"
rank = "Emedgene Rank"
score = "Score"
classification = "ACMG"
"""

MAP_B = """build = "GRCh38"
delimiter = ","
header_row = 3

[columns]
gene = "Genes"
variant = "Variant"
classification = "Classification"
"""

_A_HEAD = "Gene Symbol\tChr\tStart\tReference\tAlternate\tEmedgene Rank\tScore\tACMG\n"


def _a(rows) -> str:
    return _A_HEAD + "".join("\t".join(str(x) for x in r) + "\n" for r in rows)


def _b(rows) -> str:
    out = (
        f"# Emedgene export (synthetic) for {PREAMBLE_ID}\n# build GRCh38\n"
        "Variant,Genes,Classification\n"
    )
    return out + "".join(",".join(f'"{x}"' for x in r) + "\n" for r in rows)


EXPORTS = {
    # 1: the causal variant first
    "PT-ALPHA-01": (
        "A",
        _a(
            [
                ("GENEA", "chr1", 1000, "A", "G", 1, "0.98", "Pathogenic"),
                ("GENEC", "chr1", 6000, "G", "C", 2, "0.40", "VUS"),
                ("GENEB", "chr1", 2000, "C", "T", 3, "0.20", "VUS"),
            ]
        ),
    ),
    # 2: the deletion written unanchored (1201 C>-), second
    "PT-BRAVO-02": (
        "A",
        _a(
            [
                ("GENEC", "chr1", 6000, "G", "C", 1, "0.70", "VUS"),
                ("GENEA", "chr1", 1201, "C", "-", 2, "0.65", "Likely pathogenic"),
                ("GENEB", "chr1", 2000, "C", "T", 3, "0.10", "VUS"),
            ]
        ),
    ),
    # 3: no chr prefix, layout B; GENEC's 7000 on row 2
    "PT-CHARLIE-03": (
        "B",
        _b(
            [
                ("1-2000-C-T", "GENEB", "VUS"),
                ("1:7000:C>G", "GENEC", "Likely pathogenic"),
                ("chr1:g.6000G>C", "GENEC", "Likely pathogenic"),
            ]
        ),
    ),
    # 4: the truth is in neither list
    "PT-DELTA-04": (
        "A",
        _a(
            [
                ("GENEB", "chr1", 2000, "C", "T", 1, "0.30", "VUS"),
                ("GENEC", "chr1", 6000, "G", "C", 2, "0.20", "VUS"),
            ]
        ),
    ),
    # 5: the trio, GENEA under its previous symbol, first row
    "PT-ECHO-05": (
        "B",
        _b(
            [
                ("chr1:1000:A:G", "OLDGA1", "Pathogenic"),
                ("1-3000-G-A", "OLDGA1", "Likely benign"),
            ]
        ),
    ),
    # 6: GENEB tied with GENEC at rank 2: pessimistic rank 3
    "PT-FOXTROT-06": (
        "A",
        _a(
            [
                ("GENED", "chr1", 8500, "T", "A", 1, "0.50", "VUS"),
                ("GENEC", "chr1", 6000, "G", "C", 2, "0.45", "VUS"),
                ("GENEB", "chr1", 2000, "C", "T", 2, "0.45", "VUS"),
            ]
        ),
    ),
    "PT-HOTEL-08": (
        "A",
        _a([("GENEA", "chr1", 1000, "A", "G", 1, "0.9", "Pathogenic")]),
    ),
    "PT-INDIA-09": (
        "A",
        _a([("GENEA", "chr1", 1000, "A", "G", 1, "0.9", "Pathogenic")]),
    ),
    "PT-JULIET-10": (
        "A",
        _a([("GENEA", "chr1", 1000, "A", "G", 1, "0.9", "Pathogenic")]),
    ),
}


def write_world(tmp: Path, cohort_home: Path, trio_vcf: Path, trio_ped: Path) -> dict:
    """Write the VCF, exports, maps, HPO file and manifest under `tmp`.
    `cohort_home` holds (or will hold) the `cohort` database of
    write_cohort_vcf. Returns the paths."""
    tmp.mkdir(parents=True, exist_ok=True)
    solo = write_solo_vcf(tmp / "solo1.vcf")
    (tmp / "map_a.toml").write_text(MAP_A)
    (tmp / "map_b.toml").write_text(MAP_B)
    (tmp / "hgnc_aliases.tsv").write_text(HGNC)
    (tmp / "seizure.txt").write_text(f"# terms\n{SEIZURE}\n")
    broken = tmp / "PT-INDIA-09.broken.vcf"
    broken.write_text("this is not a VCF\n")
    exports = tmp / "exports"
    exports.mkdir(exist_ok=True)
    layout = {}
    for case_id, (lay, text) in EXPORTS.items():
        ext = ".tsv" if lay == "A" else ".csv"
        (exports / f"{case_id}{ext}").write_text(text)
        layout[case_id] = (lay, f"exports/{case_id}{ext}")
    rows = [
        # case_id, db, home, proband, family, vcf, ped, hpo, truth_variants,
        # truth_genes, export, column_map
        ("PT-ALPHA-01", "", "", "SOLO1", "singleton", str(solo), "", "@seizure.txt",
         "chr1:1000:A:G", "GENEA", layout["PT-ALPHA-01"][1], ""),
        ("PT-BRAVO-02", "cohort", str(cohort_home), "SOLO2", "", "", "", SEIZURE,
         "chr1:1200:AC:A", "GENEA", layout["PT-BRAVO-02"][1], ""),
        ("PT-CHARLIE-03", "cohort", str(cohort_home), "SOLO3", "", "", "", CATARACT,
         "chr1:6000:G:C;chr1:7000:C:G", "GENEC", layout["PT-CHARLIE-03"][1],
         "map_b.toml"),
        ("PT-DELTA-04", "cohort", str(cohort_home), "SOLO4", "", "", "", SEIZURE,
         "chr1:9999:A:T", "GENEZ", layout["PT-DELTA-04"][1], ""),
        ("PT-ECHO-05", "", "", "CHILD", "trio", str(trio_vcf), str(trio_ped),
         SEIZURE, "chr1:1000:A:G", "GENEA", layout["PT-ECHO-05"][1], "map_b.toml"),
        ("PT-FOXTROT-06", "cohort", str(cohort_home), "SOLO6", "", "", "", CATARACT,
         "", "GENEB", layout["PT-FOXTROT-06"][1], ""),
        ("PT-GOLF-07", "cohort", str(cohort_home), "SOLO2", "", "", "", SEIZURE,
         "", "GENEA", "exports/PT-GOLF-07.tsv", ""),
        ("PT-HOTEL-08", "", "", "SOLO8", "", str(tmp / "absent.vcf"), "", SEIZURE,
         "", "GENEA", layout["PT-HOTEL-08"][1], ""),
        ("PT-INDIA-09", "", "", "SOLO1", "", str(broken), "", SEIZURE,
         "", "GENEA", layout["PT-INDIA-09"][1], ""),
        ("PT-JULIET-10", "cohort", str(cohort_home), "SOLO9", "", "", "", SEIZURE,
         "", "GENEA", layout["PT-JULIET-10"][1], ""),
    ]  # fmt: skip
    header = (
        "case_id\tdb\thome\tproband\tfamily\tvcf\tped\thpo\ttruth_variants\t"
        "truth_genes\texport\tcolumn_map\n"
    )
    manifest = tmp / "manifest.tsv"
    manifest.write_text(header + "".join("\t".join(r) + "\n" for r in rows))
    return {
        "manifest": manifest,
        "map_a": tmp / "map_a.toml",
        "map_b": tmp / "map_b.toml",
        "hgnc": tmp / "hgnc_aliases.tsv",
        "exports": exports,
    }
