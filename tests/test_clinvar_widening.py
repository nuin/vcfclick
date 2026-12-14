"""clinvar_variants widening: review stars, conflict flag, molecular
consequence, submitter count and last-evaluated date from
variant_summary.txt, and the MANE Select codon key. Synthetic files; an
isolated DuckDB annotation store, no chDB session."""

from __future__ import annotations

import datetime
import gzip
from pathlib import Path

import pytest
from click.testing import CliRunner

from cli.main import cli

HEADER = """##fileformat=VCFv4.1
##fileDate=2026-12-08
##INFO=<ID=CLNSIG,Number=.,Type=String,Description="Germline classification">
##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="Review status">
##INFO=<ID=CLNDN,Number=.,Type=String,Description="Disease names">
##INFO=<ID=MC,Number=.,Type=String,Description="Molecular consequence">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
"""

MISSENSE = "MC=SO:0001583|missense_variant,SO:0001627|intron_variant"

RECORDS = [
    # plus-strand transcript TP: codons 1, 4 (across the junction), 5
    f"1\t101\t11\tA\tG\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=practice_guideline;{MISSENSE}",
    "1\t110\t12\tA\tG\t.\t.\tCLNSIG=Benign;CLNREVSTAT=reviewed_by_expert_panel",
    "1\t201\t13\tA\tG\t.\t.\tCLNSIG=Benign;"
    "CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts",
    "1\t205\t14\tA\tG\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;"
    "CLNREVSTAT=criteria_provided,_conflicting_classifications",
    # an indel in the CDS: no codon key
    "1\t206\t15\tAC\tA\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter",
    # minus-strand transcript TM: codons 1, 4, 4, 5
    "2\t309\t21\tC\tT\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=no_assertion_criteria_provided",
    "2\t300\t22\tC\tT\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=no_classification_provided",
    "2\t104\t23\tC\tT\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter",
    "2\t100\t24\tC\tT\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter",
    # transcript TBAD has a phase that disagrees with its CDS length: no key
    "3\t52\t31\tG\tA\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter",
    # no review status (an oncogenicity-only record); an unknown status
    "3\t900\t32\tG\tA\t.\t.\tCLNDN=x",
    "3\t901\t33\tG\tA\t.\t.\tCLNSIG=Benign;CLNREVSTAT=a_status_from_the_future",
]

SUMMARY_HEAD = (
    "#AlleleID\tType\tName\tLastEvaluated\tAssembly\tReviewStatus\t"
    "NumberSubmitters\tVariationID\n"
)
SUMMARY = [
    ("1", "single nucleotide variant", "x", "Jun 29, 2010", "GRCh38", "-", "3", "11"),
    ("1", "single nucleotide variant", "x", "Jan 01, 2001", "GRCh37", "-", "9", "11"),
    ("2", "single nucleotide variant", "x", "-", "GRCh38", "-", "1", "12"),
    ("3", "single nucleotide variant", "x", "Dec 17, 2024", "GRCh38", "-", "2", "21"),
]


def _vcf(path: Path) -> Path:
    path.write_text(HEADER + "\n".join(RECORDS) + "\n")
    return path


def _summary(path: Path) -> Path:
    with gzip.open(path, "wt") as fh:
        fh.write(SUMMARY_HEAD)
        for row in SUMMARY:
            fh.write("\t".join(row) + "\n")
    return path


def _seed_transcripts() -> None:
    from annotations.db import get_connection

    conn = get_connection()
    try:
        conn.executemany(
            "INSERT INTO transcripts VALUES (?, ?, ?, ?, ?, ?, 'protein_coding', ?, false)",
            [
                ("TP", "GP", "chr1", 101, 215, "+", True),
                ("TM", "GM", "chr2", 100, 309, "-", True),
                ("TBAD", "GB", "chr3", 50, 80, "+", True),
                ("TOTHER", "GP", "chr1", 101, 215, "+", False),
            ],
        )
        conn.executemany(
            "INSERT INTO cds VALUES (?, ?, ?, ?, ?, ?)",
            [
                ("TP", 1, "chr1", 101, 110, 0),
                ("TP", 2, "chr1", 201, 215, 2),
                ("TM", 1, "chr2", 300, 309, 0),
                ("TM", 2, "chr2", 100, 104, 2),
                ("TBAD", 1, "chr3", 50, 60, 0),
                ("TBAD", 2, "chr3", 70, 80, 0),  # should be 1 after 11 bases
                ("TOTHER", 1, "chr1", 101, 215, 0),
            ],
        )
    finally:
        conn.close()


def _get(pos_chrom: tuple[str, int]):
    from annotations.db import read_connection

    conn = read_connection()
    try:
        return conn.execute(
            "SELECT stars, conflict, mc, n_submitters, last_evaluated, codon_key "
            "FROM clinvar_variants WHERE chrom = ? AND pos = ?",
            list(pos_chrom),
        ).fetchone()
    finally:
        conn.close()


def test_stars_map_every_known_status():
    from annotations.loaders.clinvar import STARS, stars_of

    assert stars_of("practice_guideline") == 4
    assert stars_of("reviewed_by_expert_panel") == 3
    assert stars_of("criteria_provided,_multiple_submitters,_no_conflicts") == 2
    assert stars_of("criteria_provided,_conflicting_classifications") == 1
    assert stars_of("criteria_provided,_single_submitter") == 1
    assert stars_of("criteria_provided|_single_submitter") == 1  # tuple-joined
    assert stars_of("no_assertion_criteria_provided") == 0
    assert stars_of("no_classification_for_the_single_variant") == 0
    assert stars_of("no_classifications_from_unflagged_records") == 0
    assert stars_of(None) is None and stars_of("unknown") is None
    assert set(STARS.values()) == {0, 1, 2, 3, 4}


def test_load_fills_the_new_columns(tmp_path, isolated_annotation_db):
    from annotations import clinvar_lookup
    from annotations.loaders.clinvar import load

    _seed_transcripts()
    n = load(_vcf(tmp_path / "clinvar.vcf"), summary_path=_summary(tmp_path / "s.gz"))
    assert n == len(RECORDS)

    r = clinvar_lookup("chr1", 101, "A", "G")
    assert (r.stars, r.conflict, r.n_submitters) == (4, False, 3)
    assert r.mc == "SO:0001583|missense_variant,SO:0001627|intron_variant"
    assert r.last_evaluated == datetime.date(2010, 6, 29)  # the GRCh38 row
    assert r.codon_key == "TP:1"
    assert _get(("chr1", 110))[:5] == (3, False, None, 1, None)  # "-" date is NULL
    assert _get(("chr1", 110))[5] == "TP:4"
    assert _get(("chr1", 201))[0] == 2
    assert _get(("chr1", 201))[5] == "TP:4"  # the codon across the junction
    assert _get(("chr1", 205))[:2] == (1, True)
    assert _get(("chr1", 205))[5] == "TP:5"
    assert _get(("chr1", 206))[5] is None  # an indel
    assert [_get(("chr2", p))[5] for p in (309, 300, 104, 100)] == [
        "TM:1",
        "TM:4",
        "TM:4",
        "TM:5",
    ]
    assert _get(("chr2", 309))[:5] == (0, False, None, 2, datetime.date(2024, 12, 17))
    assert _get(("chr3", 52))[5] is None  # phase disagrees: no key
    assert _get(("chr3", 900))[:2] == (None, None)  # no CLNSIG, no CLNREVSTAT
    assert _get(("chr3", 901))[:2] == (None, False)  # status with no stars


def test_no_transcripts_no_summary_leaves_nulls(tmp_path, isolated_annotation_db):
    from annotations import clinvar_lookup
    from annotations.loaders.clinvar import load

    load(_vcf(tmp_path / "clinvar.vcf"))
    r = clinvar_lookup("chr1", 101, "A", "G")
    assert (r.stars, r.codon_key, r.n_submitters, r.last_evaluated) == (
        4,
        None,
        None,
        None,
    )


def test_summary_header_is_checked(tmp_path, isolated_annotation_db):
    from annotations.loaders.clinvar import read_summary

    bad = tmp_path / "s.txt"
    bad.write_text("#AlleleID\tName\n1\tx\n")
    with pytest.raises(ValueError, match="NumberSubmitters"):
        read_summary(bad)
    table, stats = read_summary(_summary(tmp_path / "s.gz"))
    assert stats == {
        "rows": 4,
        "grch38_rows": 3,
        "ids": 3,
        "ids_with_differing_rows": 0,
    }
    assert table.column_names == ["clinvar_id", "n_submitters", "last_evaluated"]


def test_keep_existing_skips_stored_alleles(tmp_path, isolated_annotation_db):
    from annotations.loaders.clinvar import load

    vcf = _vcf(tmp_path / "clinvar.vcf")
    load(vcf)
    assert load(vcf, replace=False) == len(RECORDS)  # no key collision error


def test_cli_summary_option(tmp_path, isolated_annotation_db):
    r = CliRunner().invoke(
        cli,
        [
            "annotations",
            "load-clinvar",
            "--vcf",
            str(_vcf(tmp_path / "clinvar.vcf")),
            "--summary",
            str(_summary(tmp_path / "s.gz")),
        ],
    )
    assert r.exit_code == 0, r.output
    assert _get(("chr1", 101))[3] == 3
