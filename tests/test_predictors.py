"""`annotations load-predictor` and the predictor reader.

Every score file here is synthesised in the test: no REVEL, CADD, SpliceAI or
BayesDel value is copied from a real file. Loaders run in process against an
isolated DuckDB annotation store (no chDB session opens); the evidence
document is read through the CLI on both backends.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import subprocess
import zipfile
from pathlib import Path

import duckdb
import pytest
from click.testing import CliRunner

from cli.main import cli
from tests.conftest import FIXTURES, bgzip_vcf, run_cli

BACKENDS = ("chdb", "duckdb")

AM_HEAD = (
    "# Copyright 2023 DeepMind Technologies Limited\n"
    "#\n"
    "# Licensed under CC BY 4.0 license\n"
    "#CHROM\tPOS\tREF\tALT\tgenome\tuniprot_id\ttranscript_id\tprotein_variant\t"
    "am_pathogenicity\tam_class\n"
)
AM_ROWS = [
    ("chr1", 100, "A", "G", 0.9912),
    ("chr1", 100, "A", "T", 0.0501),
    ("chr1", 150, "C", "T", 0.5),
    ("chr1", 150, "C", "T", 0.7),  # a second gene scores the allele higher
    ("chr2", 500, "G", "A", 0.1234),
    ("chrX", 900, "T", "C", 0.8),
]


def write_am(path: Path, rows=AM_ROWS) -> Path:
    lines = [
        f"{c}\t{p}\t{r}\t{a}\thg38\tP1\tENST1\tA1B\t{s}\tx\n" for c, p, r, a, s in rows
    ]
    with gzip.open(path, "wt") as fh:
        fh.write(AM_HEAD + "".join(lines))
    return path


def write_revel_zip(path: Path) -> Path:
    body = (
        "chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n"
        "1,90,100,A,G,K,E,0.811,ENST1\n"
        "1,90,100,A,G,K,E,0.811,ENST2\n"
        "1,140,.,C,T,R,W,0.5,ENST1\n"  # no GRCh38 position: skipped
        "1,150,150,C,T,R,W,0.25,ENST1\n"
        "2,480,500,G,A,A,T,0.002,ENST3\n"
    )
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("revel_with_transcript_ids", body)
    return path


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rows(store: Path) -> dict:
    if not store.exists():
        return {}
    conn = duckdb.connect(str(store), read_only=True)
    try:
        rows = conn.execute(
            "SELECT chrom, pos, ref, alt, alphamissense, revel, bayesdel_noaf, "
            "cadd_phred, spliceai_max, spliceai_detail, source_release "
            "FROM predictor_scores"
        ).fetchall()
    finally:
        conn.close()
    return {(r[0], r[1], r[2], r[3]): r[4:] for r in rows}


def _source(store: Path, name: str) -> dict | None:
    conn = duckdb.connect(str(store), read_only=True)
    try:
        row = conn.execute(
            "SELECT release, license_spdx, redistribution, file_sha256 "
            "FROM annotation_sources WHERE source = ?",
            [name],
        ).fetchone()
    finally:
        conn.close()
    return (
        None if row is None else dict(zip(("release", "license", "redist", "sha"), row))
    )


def _seed_genes(store: Path) -> None:
    from annotations.db import get_connection

    conn = get_connection()
    try:
        conn.executemany(
            "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'pc')",
            [("GENEA", "chr1", 90, 120), ("GENEB", "chr2", 400, 600)],
        )
    finally:
        conn.close()


def _invoke(*args):
    return CliRunner().invoke(cli, ["annotations", "load-predictor", *args])


# ───────────────────────────── bands ─────────────────────────────


@pytest.mark.parametrize(
    "source, score, expected",
    [
        # Bergquist 2025 Table 1
        ("alphamissense", 0.990, "PP3_Strong"),
        ("alphamissense", 0.9899, "PP3_Moderate"),
        ("alphamissense", 0.906, "PP3_Moderate"),
        ("alphamissense", 0.792, "PP3_Supporting"),
        ("alphamissense", 0.7919, "indeterminate"),
        ("alphamissense", 0.170, "indeterminate"),
        ("alphamissense", 0.169, "BP4_Supporting"),
        ("alphamissense", 0.099, "BP4_Moderate"),
        ("alphamissense", 0.0, "BP4_Moderate"),
        # Pejaver 2022 Table 2
        ("revel", 0.932, "PP3_Strong"),
        ("revel", 0.773, "PP3_Moderate"),
        ("revel", 0.644, "PP3_Supporting"),
        ("revel", 0.291, "indeterminate"),
        ("revel", 0.290, "BP4_Supporting"),
        ("revel", 0.183, "BP4_Moderate"),
        ("revel", 0.016, "BP4_Strong"),
        ("revel", 0.003, "BP4_Very Strong"),
        ("bayesdel", 0.50, "PP3_Strong"),
        ("bayesdel", 0.27, "PP3_Moderate"),
        ("bayesdel", 0.13, "PP3_Supporting"),
        ("bayesdel", -0.18, "BP4_Supporting"),
        ("bayesdel", -0.36, "BP4_Moderate"),
        ("cadd", 28.1, "PP3_Moderate"),
        ("cadd", 25.3, "PP3_Supporting"),
        ("cadd", 25.0, "indeterminate"),
        ("cadd", 22.7, "BP4_Supporting"),
        ("cadd", 17.3, "BP4_Moderate"),
        ("cadd", 0.15, "BP4_Strong"),
    ],
)
def test_band_boundaries(source, score, expected):
    from annotations.predictors import band

    assert band(source, score, missense=True) == expected


def test_band_is_missense_only_and_none_without_a_score():
    from annotations.predictors import band

    assert band("revel", 0.95, missense=False) is None
    assert band("revel", 0.95, missense=None) == "PP3_Strong"
    # CADD scores every SNV: no band unless the variant is known missense
    assert band("cadd", 30.0, missense=None) is None
    assert band("revel", None) is None
    assert band("spliceai", 0.9) is None


# ───────────────────────────── cohort fields ─────────────────────────────


def test_info_keys_and_csq_fields():
    from annotations.predictors import (
        from_consequence,
        from_info,
        max_number,
        spliceai_info,
    )

    assert max_number(".;0.4;0.71") == 0.71
    assert max_number("0.2&.") == 0.2
    assert max_number(".") is None
    assert (
        spliceai_info(
            "G|GENEA|0.01|0.30|0.00|0.02|1|2|3|4,G|GENEB|0.5|0|0|0|1|1|1|1", "G"
        )
        == 0.5
    )
    assert spliceai_info("T|GENEA|0.9|0|0|0|1|1|1|1", "G") is None

    found = from_info(
        {
            "dbNSFP_REVEL_score": ".;0.7",
            "cadd_phred": "31",
            "SpliceAI": "G|A|0.1|0.2|0|0|1|1|1|1",
        },
        "G",
    )
    assert (
        found["revel"].score == 0.7
        and found["revel"].origin == "info_extra:dbNSFP_REVEL_score"
    )
    assert found["cadd"].score == 31.0
    assert found["spliceai"].score == 0.2 and found["spliceai"].detail.startswith("G|A")

    fields = ["Allele", "Consequence", "AlphaMissense_score", "SpliceAI_pred_DS_AG"]
    raw = "G|missense_variant|0.91&0.95|0.02,T|missense_variant|0.99|0.9"
    found = from_consequence(raw, fields, "CSQ", "A", "G")
    assert found["alphamissense"].score == 0.95  # the T entry is another allele
    assert found["alphamissense"].origin == "CSQ:AlphaMissense_score"
    assert found["spliceai"].score == 0.02
    # VEP trims the shared first base of an insertion's allele
    assert (
        from_consequence("CT|x|0.3|.", fields, "CSQ", "A", "ACT")["alphamissense"].score
        == 0.3
    )


# ───────────────────────────── the loader ─────────────────────────────


def test_alphamissense_file_loads_with_its_hash_recorded(
    tmp_path, isolated_annotation_db
):
    am = write_am(tmp_path / "AlphaMissense_hg38.tsv.gz")
    r = _invoke("--source", "alphamissense", "--file", str(am))
    assert r.exit_code == 0, r.output
    assert "not the pinned CC BY 4.0 release" in r.output
    assert "loaded   5 alphamissense scores" in r.output
    assert "6 rows read, 1 duplicates" in r.output
    rows = _rows(isolated_annotation_db)
    assert len(rows) == 5
    assert rows[("chr1", 150, "C", "T")][0] == 0.7  # the highest of two
    assert rows[("chr1", 100, "A", "G")][0] == 0.9912
    assert rows[("chr1", 100, "A", "G")][-1] == {"alphamissense": None}
    # not the pinned CC BY 4.0 file: its licence is not taken on trust
    src = _source(isolated_annotation_db, "alphamissense")
    assert src == {
        "release": None,
        "license": "LicenseRef-AlphaMissense-unverified",
        "redist": "no",
        "sha": _sha(am),
    }


def test_alphamissense_download_is_refused_unless_pinned(
    tmp_path, isolated_annotation_db, monkeypatch
):
    import annotations.loaders.predictors as lp

    am = write_am(tmp_path / "dl.tsv.gz")
    cached = tmp_path / "cache" / "AlphaMissense_hg38.tsv.gz"

    def fake_fetch(url, dest, **kw):
        assert url == lp.ALPHAMISSENSE_URL
        cached.parent.mkdir(exist_ok=True)
        shutil.copy(am, cached)
        return cached

    monkeypatch.setattr(lp, "fetch", fake_fetch)
    r = _invoke("--source", "alphamissense")
    assert r.exit_code != 0
    assert "not the pinned" in r.output and "refused" in r.output
    assert not cached.exists()  # an unknown download is not kept
    assert _rows(isolated_annotation_db) == {}

    monkeypatch.setattr(lp, "PINNED_SHA256", _sha(am))
    r = _invoke("--source", "alphamissense")
    assert r.exit_code == 0, r.output
    assert "release Zenodo 10813168" in r.output
    src = _source(isolated_annotation_db, "alphamissense")
    assert src["release"] == "Zenodo 10813168"
    assert (src["license"], src["redist"]) == ("CC-BY-4.0", "attribution")


@pytest.mark.parametrize("rebuild", [False, True], ids=["update", "rebuild"])
def test_second_source_keeps_the_first_and_genes_limit_the_rows(
    rebuild, tmp_path, isolated_annotation_db, monkeypatch
):
    """The same result whether the table is updated in place or rebuilt (a
    load touching more than REBUILD_ROWS rows)."""
    import annotations.loaders.predictors as lp

    if rebuild:
        monkeypatch.setattr(lp, "REBUILD_ROWS", 0)
    _seed_genes(isolated_annotation_db)
    am = write_am(tmp_path / "AlphaMissense_hg38.tsv.gz")
    assert _invoke("--source", "alphamissense", "--file", str(am)).exit_code == 0
    revel = write_revel_zip(tmp_path / "revel-v1.3_all_chromosomes.zip")
    r = _invoke("--source", "revel", "--file", str(revel), "--genes", "GENEA,GENEB")
    assert r.exit_code == 0, r.output
    assert "non-commercial" in r.output  # the load-time notice
    assert "in 2 region(s)" in r.output
    rows = _rows(isolated_annotation_db)
    # bare '1' became chr1; the '.' GRCh38 row and the row outside both genes
    # (chr1:150) are not stored; AlphaMissense values are untouched
    assert rows[("chr1", 100, "A", "G")][:2] == (0.9912, 0.811)
    assert rows[("chr1", 150, "C", "T")][:2] == (0.7, None)
    assert rows[("chr2", 500, "G", "A")][:2] == (0.1234, 0.002)
    assert rows[("chr1", 100, "A", "G")][-1] == {"alphamissense": None, "revel": "v1.3"}
    src = _source(isolated_annotation_db, "revel")
    assert src["license"] == "LicenseRef-REVEL-non-commercial"
    assert src["redist"] == "no" and src["release"] == "v1.3"

    # reloading AlphaMissense on one region replaces its column only
    bed = tmp_path / "r.bed"
    bed.write_text("chr2\t499\t500\n")
    r = _invoke("--source", "alphamissense", "--file", str(am), "--regions", str(bed))
    assert r.exit_code == 0, r.output
    rows = _rows(isolated_annotation_db)
    assert rows[("chr2", 500, "G", "A")][:2] == (0.1234, 0.002)
    assert rows[("chr1", 100, "A", "G")][:2] == (None, 0.811)
    assert ("chr1", 150, "C", "T") not in rows  # no score left: deleted
    assert rows[("chr1", 100, "A", "G")][-1] == {"revel": "v1.3"}

    # --append keeps what the source loaded before
    bed.write_text("chrX\t800\t1000\n")
    r = _invoke(
        "--source",
        "alphamissense",
        "--file",
        str(am),
        "--regions",
        str(bed),
        "--append",
    )
    assert r.exit_code == 0, r.output
    rows = _rows(isolated_annotation_db)
    assert rows[("chrX", 900, "T", "C")][0] == 0.8
    assert rows[("chr2", 500, "G", "A")][0] == 0.1234


def _seed_mane(store: Path, ids=("ENST2.3", "ENST7.1")) -> None:
    from annotations.db import get_connection

    conn = get_connection()
    try:
        for i, tid in enumerate(ids):
            conn.execute(
                "INSERT INTO transcripts VALUES (?, 'G', 'chr1', 1, 1000, '+', "
                "'protein_coding', true, false)",
                [tid],
            )
        conn.execute(
            "INSERT INTO transcripts VALUES ('ENST1.9', 'G', 'chr1', 1, 1000, '+', "
            "'protein_coding', false, false)"
        )
    finally:
        conn.close()


def _rules(store: Path) -> dict:
    conn = duckdb.connect(str(store), read_only=True)
    try:
        return {
            (c, p, r, a): (am, rv, rule)
            for c, p, r, a, am, rv, rule in conn.execute(
                "SELECT chrom, pos, ref, alt, alphamissense, revel, score_rule "
                "FROM predictor_scores"
            ).fetchall()
        }
    finally:
        conn.close()


def write_am_tx(path: Path, rows) -> Path:
    lines = [
        f"{c}\t{p}\t{r}\t{a}\thg38\tP1\t{t}\tA1B\t{s}\tx\n" for c, p, r, a, t, s in rows
    ]
    with gzip.open(path, "wt") as fh:
        fh.write(AM_HEAD + "".join(lines))
    return path


AM_TX_ROWS = [
    ("chr1", 150, "C", "T", "ENST1.4", 0.7),  # not MANE, the higher score
    ("chr1", 150, "C", "T", "ENST2.2", 0.5),  # MANE Select (another version)
    ("chr1", 160, "G", "A", "ENST1.4", 0.3),
    ("chr1", 160, "G", "A", "ENST5.1", 0.6),  # neither MANE: the highest
    ("chr1", 170, "T", "C", "ENST2.2", 0.4),  # scored once: no rule
]


@pytest.mark.parametrize("rebuild", [False, True], ids=["update", "rebuild"])
def test_duplicate_alleles_keep_the_mane_select_row(
    rebuild, tmp_path, isolated_annotation_db, monkeypatch
):
    """Decision of 2026-12-17: an allele a file scores on several transcripts
    keeps the MANE Select row's score when the store has MANE transcripts,
    else the highest; score_rule says which, per source."""
    import annotations.loaders.predictors as lp

    if rebuild:
        monkeypatch.setattr(lp, "REBUILD_ROWS", 0)
    am = write_am_tx(tmp_path / "AlphaMissense_hg38.tsv.gz", AM_TX_ROWS)
    # no transcripts loaded: the highest, as before
    r = _invoke("--source", "alphamissense", "--file", str(am))
    assert r.exit_code == 0, r.output
    rows = _rules(isolated_annotation_db)
    assert rows[("chr1", 150, "C", "T")] == (0.7, None, {"alphamissense": "max"})
    assert rows[("chr1", 170, "T", "C")] == (0.4, None, None)

    _seed_mane(isolated_annotation_db)
    stats = lp.load("alphamissense", am)
    assert stats["mane_transcripts"] == 2
    assert stats["duplicate_rule"] == {"mane": 1, "max": 1}
    assert stats["mane_changed"] == 1
    rows = _rules(isolated_annotation_db)
    assert rows[("chr1", 150, "C", "T")] == (0.5, None, {"alphamissense": "mane"})
    assert rows[("chr1", 160, "G", "A")] == (0.6, None, {"alphamissense": "max"})
    assert rows[("chr1", 170, "T", "C")][2] in (None, {})

    # REVEL joins several ids with ';'; its rule sits next to AlphaMissense's
    body = (
        "chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n"
        "1,140,150,C,T,R,W,0.9,ENST1\n"
        "1,140,150,C,T,R,W,0.2,ENST9;ENST7\n"
        "1,150,160,G,A,R,W,0.3,ENST1\n"
    )
    revel = tmp_path / "revel-v1.3_all_chromosomes.zip"
    with zipfile.ZipFile(revel, "w") as zf:
        zf.writestr("revel.csv", body)
    r = _invoke("--source", "revel", "--file", str(revel))
    assert r.exit_code == 0, r.output
    assert "1 kept the MANE Select row (1 differ from the highest)" in r.output
    rows = _rules(isolated_annotation_db)
    assert rows[("chr1", 150, "C", "T")] == (
        0.5,
        0.2,
        {"alphamissense": "mane", "revel": "mane"},
    )
    assert rows[("chr1", 160, "G", "A")] == (0.6, 0.3, {"alphamissense": "max"})

    # reloading AlphaMissense without duplicates clears its rules only
    am1 = write_am_tx(tmp_path / "am1.tsv.gz", [AM_TX_ROWS[1], AM_TX_ROWS[2]])
    assert lp.load("alphamissense", am1)["duplicate_rule"] == {"mane": 0, "max": 0}
    rows = _rules(isolated_annotation_db)
    assert rows[("chr1", 150, "C", "T")] == (0.5, 0.2, {"revel": "mane"})
    assert rows[("chr1", 160, "G", "A")][:2] == (0.3, 0.3)
    assert rows[("chr1", 160, "G", "A")][2] in (None, {})


CADD_HEAD = "#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n"


@pytest.mark.skipif(
    not (shutil.which("tabix") and shutil.which("bgzip")), reason="needs htslib"
)
def test_cadd_tabix_regions_and_the_files_mito_name(tmp_path, isolated_annotation_db):
    cadd = tmp_path / "whole_genome_SNVs.tsv"
    cadd.write_text(
        "## CADD GRCh38-v1.7 (c) University of Washington\n"
        + CADD_HEAD
        + "1\t100\tA\tG\t3.1\t29.5\n"
        "1\t100\tA\tT\t0.1\t5.25\n"
        "1\t5000\tG\tC\t1.0\t12.0\n"
        "2\t500\tG\tA\t2.0\t24.0\n"
        "M\t150\tT\tC\t2.0\t21.0\n"  # the file calls the mitochondrion 'M'
    )
    subprocess.run(["bgzip", "-f", str(cadd)], check=True)
    gz = cadd.with_suffix(".tsv.gz")
    subprocess.run(
        ["tabix", "-s", "1", "-b", "2", "-e", "2", "-c", "#", str(gz)], check=True
    )
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t50\t200\nchr2\t0\t1000\nchrM\t100\t200\n")
    r = _invoke("--source", "cadd", "--file", str(gz), "--regions", str(bed))
    assert r.exit_code == 0, r.output
    assert "via tabix" in r.output and "release v1.7 GRCh38" in r.output
    rows = _rows(isolated_annotation_db)
    assert {k: v[3] for k, v in rows.items()} == {
        ("chr1", 100, "A", "G"): 29.5,
        ("chr1", 100, "A", "T"): 5.25,
        ("chr2", 500, "G", "A"): 24.0,
        ("chrM", 150, "T", "C"): 21.0,  # tabix asked for 'M', the index's name
    }


def test_spliceai_and_bayesdel_load(tmp_path, isolated_annotation_db):
    vcf = tmp_path / "spliceai_scores.raw.snv.hg38.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 '
        "variant annotation. Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|"
        'DP_AL|DP_DG|DP_DL">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\t.\tSpliceAI=G|GENEA|0.01|0.62|0.00|0.10|-3|2|1|4,"
        "G|GENEZ|0.70|0.00|0.00|0.00|5|1|1|1\n"
        "1\t300\t.\tC\tT\t.\t.\tSpliceAI=T|GENEA|0.00|0.00|0.00|0.00|1|1|1|1\n"
        "1\t400\t.\tC\tT\t.\t.\tSpliceAI=T|GENEA|nan|0.20|inf|0.00|1|1|1|1\n"
    )
    r = _invoke("--source", "spliceai", "--file", str(vcf))
    assert r.exit_code == 0, r.output
    assert "release v1.3" in r.output
    rows = _rows(isolated_annotation_db)
    assert rows[("chr1", 100, "A", "G")][4:6] == (
        0.7,
        "G|GENEA|0.01|0.62|0.00|0.10|-3|2|1|4,G|GENEZ|0.70|0.00|0.00|0.00|5|1|1|1",
    )
    assert rows[("chr1", 300, "C", "T")][4] == 0.0
    assert rows[("chr1", 400, "C", "T")][4] == 0.2  # nan and inf skipped
    assert _source(isolated_annotation_db, "spliceai")["redist"] == "no"

    bd = tmp_path / "dbNSFP4.4a_variant.chr1.extract.tsv"
    bd.write_text(
        "#chr\tpos(1-based)\tref\talt\tBayesDel_noAF_score\n"
        "1\t100\tA\tG\t0.31;.;0.12\n"
        "1\t101\tC\tA\t.\n"
        "1\t102\tG\tT\tNaN;-0.2\n"  # NaN sorts above every number in DuckDB
        "1\t103\tT\tA\tinf\n"
    )
    r = _invoke("--source", "bayesdel", "--file", str(bd))
    assert r.exit_code == 0, r.output
    assert "release dbNSFP 4.4a" in r.output
    rows = _rows(isolated_annotation_db)
    assert rows[("chr1", 100, "A", "G")][2] == 0.31
    assert rows[("chr1", 102, "G", "T")][2] == -0.2
    assert ("chr1", 101, "C", "A") not in rows  # no score: nothing stored
    assert ("chr1", 103, "T", "A") not in rows
    assert _source(isolated_annotation_db, "bayesdel")["redist"] == "no"


def test_grch37_files_are_refused_unless_assumed_grch38(
    tmp_path, isolated_annotation_db
):
    from annotations.predictors import max_number, spliceai_info

    assert max_number("nan;0.2") == 0.2 and max_number("inf") is None
    assert max_number(float("nan")) is None
    assert spliceai_info("G|A|nan|0.1|inf|0|1|1|1|1", "G") == 0.1

    cadd = tmp_path / "whole_genome_SNVs.tsv"
    cadd.write_text(
        "## CADD GRCh37-v1.7 (c) University of Washington\n"
        + CADD_HEAD
        + "1\t100\tA\tG\t3.1\t29.5\n"
    )
    r = _invoke("--source", "cadd", "--file", str(cadd))
    assert r.exit_code != 0
    assert "looks like a GRCh37 file" in r.output and "CADD GRCh37-v1.7" in r.output
    assert "--assume-grch38" in r.output
    assert _rows(isolated_annotation_db) == {}
    r = _invoke("--source", "cadd", "--file", str(cadd), "--release", "v1.7")
    assert r.exit_code != 0  # a release given by hand does not skip the check
    r = _invoke("--source", "cadd", "--file", str(cadd), "--assume-grch38")
    assert r.exit_code == 0, r.output
    assert "release v1.7 GRCh37" in r.output
    assert _rows(isolated_annotation_db)[("chr1", 100, "A", "G")][3] == 29.5

    splice = (
        "##fileformat=VCFv4.2\n{extra}"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\t.\tSpliceAI=G|GENEA|0.01|0.62|0.00|0.10|-3|2|1|4\n"
    )
    for name, extra, said in [
        ("spliceai_scores.raw.snv.hg19.vcf", "", "file name says hg19"),
        ("s.vcf", "##reference=GRCh37/hg19\n", "##reference=GRCh37/hg19"),
        ("s2.vcf", "##contig=<ID=1,length=249250621>\n", "GRCh37 length"),
    ]:
        f = tmp_path / name
        f.write_text(splice.format(extra=extra))
        r = _invoke("--source", "spliceai", "--file", str(f))
        assert r.exit_code != 0 and said in r.output, (name, r.output)

    revel = tmp_path / "revel_v1.0.csv"  # REVEL 1.0: hg19 positions only
    revel.write_text("chr,pos,ref,alt,aaref,aaalt,REVEL\n1,90,A,G,K,E,0.811\n")
    r = _invoke("--source", "revel", "--file", str(revel))
    assert r.exit_code != 0 and "no grch38_pos column" in r.output


def test_a_load_with_no_rows_keeps_what_was_loaded(tmp_path, isolated_annotation_db):
    am = write_am(tmp_path / "am.tsv.gz")
    assert _invoke("--source", "alphamissense", "--file", str(am)).exit_code == 0
    sha = _source(isolated_annotation_db, "alphamissense")["sha"]
    bed = tmp_path / "none.bed"
    bed.write_text("chr9\t1\t100\n")
    r = _invoke("--source", "alphamissense", "--file", str(am), "--regions", str(bed))
    assert r.exit_code != 0 and "no row with a score inside the regions" in r.output
    assert len(_rows(isolated_annotation_db)) == 5
    assert _source(isolated_annotation_db, "alphamissense")["sha"] == sha


def test_refusals(tmp_path, isolated_annotation_db):
    r = _invoke("--source", "revel")
    assert r.exit_code != 0 and "pass --file" in r.output
    bad = tmp_path / "x.tsv"
    bad.write_text("#a\tb\tc\td\n1\t2\t3\t4\n")
    r = _invoke("--source", "cadd", "--file", str(bad))
    assert r.exit_code != 0 and "not a cadd file" in r.output
    am = write_am(tmp_path / "am.tsv.gz")
    r = _invoke("--source", "alphamissense", "--file", str(am), "--genes", "NOPE")
    assert r.exit_code != 0 and "annotations load" in r.output
    _seed_genes(isolated_annotation_db)
    r = _invoke("--source", "alphamissense", "--file", str(am), "--genes", "NOPE")
    assert r.exit_code != 0 and "genes not in the annotation store: NOPE" in r.output


# ───────────────────────────── evidence, both backends ─────────────────────


def _cohort_vcf(tmp: Path) -> Path:
    """evidence_trio.vcf with a dbNSFP-annotated CSQ and an INFO REVEL key on
    chr1:1000 (0.5, under the store's 0.95) and chr1:6000 (0.7, no CSQ)."""
    text = (FIXTURES / "evidence_trio.vcf").read_text()
    text = text.replace(
        "BIOTYPE|HGVSc|HGVSp|CANONICAL",
        "BIOTYPE|HGVSc|HGVSp|CANONICAL|AlphaMissense_score",
    )
    text = text.replace(
        "\n##INFO=<ID=CSQ",
        '\n##INFO=<ID=dbNSFP_REVEL_score,Number=1,Type=String,Description="REVEL">'
        "\n##INFO=<ID=CSQ",
    )
    text = text.replace(
        "ENSP1:p.Lys4Glu|YES", "ENSP1:p.Lys4Glu|YES|0.95;dbNSFP_REVEL_score=0.5"
    )
    old = "chr1\t6000\t.\tG\tC\t50\tPASS\tAF=0.001\t"
    assert old in text
    text = text.replace(old, old[:-1] + ";dbNSFP_REVEL_score=0.7\t")
    plain = tmp / "pred_trio.vcf"
    plain.write_text(text)
    return bgzip_vcf(plain, tmp / "pred_trio.vcf.gz")


@pytest.mark.parametrize("backend", BACKENDS)
def test_evidence_reads_store_then_cohort(
    backend, vcfclick_home, tmp_path, monkeypatch, isolated_annotation_db
):
    from annotations.loaders.predictors import load

    # store: REVEL for the missense at 1000 (beats the INFO value 0.5),
    # AlphaMissense for the stop at 2000 (not missense: no band), CADD for
    # 6000 (no consequence entry: missense status unknown)
    rv = tmp_path / "revel-v1.3.csv"
    rv.write_text(
        "chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n"
        "1,1000,1000,A,G,K,E,0.95,ENST1\n"
    )
    load("revel", rv)
    import annotations.loaders.predictors as lp

    am = tmp_path / "am.tsv"
    am.write_text(AM_HEAD + "chr1\t2000\tC\tT\thg38\tP\tE\tQ7*\t0.05\tx\n")
    monkeypatch.setattr(lp, "PINNED_SHA256", _sha(am))  # stands in for the release
    load("alphamissense", am)
    cadd = tmp_path / "cadd.tsv"
    cadd.write_text(CADD_HEAD + "1\t6000\tG\tC\t4.0\t35.0\n")
    load("cadd", cadd, release="v1.7")

    vcf = _cohort_vcf(tmp_path)
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--cohort", "fam", "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(
        vcfclick_home, backend, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped")
    )

    def doc(*args):
        r = run_cli(
            vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
            "--format", "json", *args,
        )  # fmt: skip
        return json.loads(r.stdout)

    def items(d, v):
        for r in d["variants"]:
            if f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" == v:
                return {i["code"]: i for i in r["items"]}
        raise AssertionError(v)

    d = doc()
    assert d["schema_version"] == "1.7" and d["predictor"] == "alphamissense"
    mis = items(d, "chr1:1000:A:G")
    p, b = mis["INSILICO_PATHOGENIC"], mis["INSILICO_BENIGN"]
    assert (p["met"], b["met"]) == ("met", "not_met")
    assert p["value"]["score"] == 0.95 and p["value"]["band"] == "PP3_Moderate"
    assert p["value"]["missense"] is True
    assert p["source_table"] == "variants.info_extra"
    assert p["source_release"].endswith("(CSQ:AlphaMissense_score)")
    # read from the cohort's CSQ: no hash checked, CC BY 4.0 not assumed
    assert p["license"] == "LicenseRef-cohort-annotation"
    assert p["strength"] is None and p["points"] is None
    revel = p["value"]["scores"]["revel"]
    assert revel == {
        "score": 0.95, "band": "PP3_Strong", "origin": "predictor_scores",
        "release": "v1.3",
    }  # fmt: skip
    stop = items(d, "chr1:2000:C:T")["INSILICO_PATHOGENIC"]
    assert stop["met"] == "not_met" and stop["value"]["band"] is None
    assert stop["source_table"] == "predictor_scores"
    assert stop["license"] == "CC-BY-4.0"
    none = items(d, "chr1:6000:G:C")["INSILICO_BENIGN"]
    assert none["met"] == "not_evaluable"
    assert none["missing_input"] == "AlphaMissense score"
    text = "\n".join(d["attribution"])
    assert "AlphaMissense predictions" in text and "CC BY 4.0, Zenodo" in text
    assert (
        "read from the cohort's annotation (CSQ:AlphaMissense_score): the licence "
        "is that of the cohort's annotation source, not verified" in text
    )
    assert (
        "REVEL scores (info_extra:dbNSFP_REVEL_score, predictor_scores) are for "
        "non-commercial use only" in text
    )
    assert {"alphamissense", "revel"} <= {s["source"] for s in d["sources"]}

    d = doc("--predictor", "revel", "--variant", "chr1:1000:A:G")
    p = items(d, "chr1:1000:A:G")["INSILICO_PATHOGENIC"]
    assert p["value"]["band"] == "PP3_Strong"
    assert p["source_table"] == "predictor_scores"
    assert p["license"] == "LicenseRef-REVEL-non-commercial"

    # CADD with no consequence entry: the bands may not apply, not evaluable
    d = doc("--predictor", "cadd", "--variant", "chr1:6000:G:C")
    for code in ("INSILICO_PATHOGENIC", "INSILICO_BENIGN"):
        i = items(d, "chr1:6000:G:C")[code]
        assert i["met"] == "not_evaluable", i
        assert i["missing_input"] == "consequence (missense status)"
        assert i["value"]["score"] == 35.0 and i["value"]["missense"] is None
        assert "missense status is unknown" in i["reason"]

    # --acmg-predictor picks PP3 / BP4's one primary predictor (M9a)
    def crit(d, v):
        for r in d["variants"]:
            if f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" == v:
                return {c["code"]: c for c in r["acmg"]["criteria"]}
        raise AssertionError(v)

    d = doc("--acmg", "--acmg-predictor", "revel", "--variant", "chr1:1000:A:G")
    assert d["predictor"] == "revel" and d["acmg"]["settings"]["predictor"] == "revel"
    pp3 = crit(d, "chr1:1000:A:G")["PP3"]
    assert (pp3["met"], pp3["strength"], pp3["inputs"]["route"]) == (
        "met", "Strong", "missense",
    )  # fmt: skip
    assert pp3["inputs"]["splice_route"]["met"] == "not_evaluable"
    d = doc("--acmg", "--variant", "chr1:1000:A:G")
    assert d["acmg"]["settings"]["predictor"] == "alphamissense"
    assert crit(d, "chr1:1000:A:G")["PP3"]["strength"] == "Moderate"
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
        "--acmg", "--predictor", "cadd", "--acmg-predictor", "revel", ok=False,
    )  # fmt: skip
    assert r.returncode != 0 and "differ" in r.stderr
    # the two flags agreeing: one predictor for the items and PP3 / BP4
    d = doc(
        "--acmg", "--predictor", "revel", "--acmg-predictor", "revel",
        "--variant", "chr1:1000:A:G",
    )  # fmt: skip
    assert d["predictor"] == "revel" and d["acmg"]["settings"]["predictor"] == "revel"
    assert crit(d, "chr1:1000:A:G")["PP3"]["strength"] == "Strong"
    # --predictor alone also picks PP3 / BP4's predictor
    d = doc("--acmg", "--predictor", "revel", "--variant", "chr1:1000:A:G")
    assert d["acmg"]["settings"]["predictor"] == "revel"
    # the stop gain at 2000 is not missense: without SpliceAI its splice
    # PP3 / BP4 / BP7 are not_evaluable; a synthetic SpliceAI row of 0.5
    # meets PP3 by the splice route
    d = doc("--acmg", "--variant", "chr1:2000:C:T")
    c = crit(d, "chr1:2000:C:T")
    assert c["PP3"]["met"] == c["BP7"]["met"] == "not_evaluable"
    assert "SpliceAI" in c["PP3"]["missing_input"]
    # a stop gain changes the protein: no BP4 from splicing
    assert c["BP4"]["met"] == "not_met"
    assert c["BP4"]["inputs"]["protein_change"] == "stop_gained"
    sp = tmp_path / "spliceai_scores.raw.snv.hg38.vcf"
    sp.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 '
        "variant annotation. Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|"
        'DP_AL|DP_DG|DP_DL">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t2000\t.\tC\tT\t.\t.\tSpliceAI=T|GENEA|0.00|0.50|0.00|0.00|1|1|1|1\n"
    )
    load("spliceai", sp)
    d = doc("--acmg", "--variant", "chr1:2000:C:T")
    c = crit(d, "chr1:2000:C:T")
    assert (c["PP3"]["met"], c["PP3"]["points"]) == ("met", 1)
    assert c["PP3"]["inputs"]["route"] == "splice"
    assert c["PP3"]["inputs"]["spliceai"] == 0.5
    assert "Walker 2023" in c["PP3"]["source"]
    assert c["BP4"]["met"] == "not_met"

    # the ingested VCF moved: CSQ fields cannot be read, INFO keys still are
    vcf.rename(vcf.with_name("moved.vcf.gz"))
    d = doc("--variant", "chr1:1000:A:G")
    p = items(d, "chr1:1000:A:G")["INSILICO_PATHOGENIC"]
    assert p["met"] == "not_evaluable"
    assert any("CSQ predictor fields not read" in n for n in d["notes"])
    d = doc("--predictor", "revel", "--variant", "chr1:6000:G:C")
    p = items(d, "chr1:6000:G:C")["INSILICO_PATHOGENIC"]
    assert p["value"]["score"] == 0.7 and p["value"]["band"] == "PP3_Supporting"
    assert p["value"]["scores"]["revel"]["origin"] == "info_extra:dbNSFP_REVEL_score"
    assert p["source_table"] == "variants.info_extra" and p["met"] == "met"
    assert "missense status unknown" in p["reason"]
    assert p["license"] == "LicenseRef-REVEL-non-commercial"
