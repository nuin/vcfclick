"""`annotations load-dosage` (ClinGen) and `annotations load-constraint` (gnomAD).

In process against an isolated annotation store (DuckDB, never chDB). The
fixtures are synthetic rows under the real file headers; nothing is
downloaded (the ClinGen fetch is mocked).
"""

from __future__ import annotations

import gzip
import shutil
from unittest import mock

import pytest
from click.testing import CliRunner

from cli.main import cli
from tests.conftest import FIXTURES

DOSAGE = FIXTURES / "clingen_dosage_mini.tsv"
CONSTRAINT_41 = FIXTURES / "gnomad.v4.1.constraint_mini.tsv"
CONSTRAINT_412 = FIXTURES / "gnomad.v4.1.2.constraint_mini.tsv"


def _query(sql: str) -> list[tuple]:
    from annotations.db import read_connection

    conn = read_connection()
    try:
        return conn.execute(sql).fetchall()
    finally:
        conn.close()


def _invoke(*args):
    return CliRunner().invoke(cli, ["annotations", *args])


# ------------------------------------ dosage ------------------------------------


def test_dosage_keeps_every_gene_and_clingen_numbers(isolated_annotation_db):
    r = _invoke("load-dosage", "--file", str(DOSAGE))
    assert r.exit_code == 0, r.output
    assert "6 ClinGen dosage genes (5 with an HI score, 3 with a TS score" in r.output
    rows = {
        row[0]: row[1:]
        for row in _query(
            "SELECT gene_symbol, hi_score, ts_score, hi_score_text, ts_score_text "
            "FROM gene_dosage"
        )
    }
    assert rows == {
        "GENEA": (3, 0, "3", "0"),
        "GENEB": (30, None, "30", "Not yet evaluated"),  # AR stays 30
        "GENEC": (40, 40, "40", "40"),  # unlikely stays 40
        "GENED": (None, None, "Not yet evaluated", "Not yet evaluated"),
        "GENEE": (1, None, "1", "-1"),  # -1 is no ClinGen score
        "GENEX": (0, 3, "0", "3"),
    }


def test_dosage_row_fields(isolated_annotation_db):
    from annotations.loaders.clingen_dosage import load

    counts = load(DOSAGE)
    assert counts["release"] == "2026-12-14"
    (row,) = _query(
        "SELECT ncbi_gene_id, cytoband, chrom, start_pos, end_pos, hi_description, "
        "hi_disease_id, hi_pmids, ts_pmids, last_evaluated FROM gene_dosage "
        "WHERE gene_symbol = 'GENEA'"
    )
    assert row == (
        "900001",
        "2q24.3",
        "chr2",
        1000,
        5000,
        "Sufficient evidence for dosage pathogenicity",
        "MONDO:0000001",
        "11111111,22222222",
        None,
        "2020-01-02",
    )
    (x,) = _query(
        "SELECT ts_disease_id, ts_pmids FROM gene_dosage WHERE gene_symbol = 'GENEX'"
    )
    assert x == ("MONDO:0000006", "44444444")


def test_dosage_reload_replaces(isolated_annotation_db):
    from annotations.loaders.clingen_dosage import load

    load(DOSAGE)
    load(DOSAGE)
    assert _query("SELECT count(*) FROM gene_dosage") == [(6,)]


def test_dosage_without_file_fetches_into_the_cache(tmp_path, isolated_annotation_db):
    from annotations.loaders import clingen_dosage

    cached = tmp_path / "cache.tsv"

    def fake_fetch(url, dest, *, max_age_days, tag):
        assert url == clingen_dosage.DOSAGE_URL
        assert max_age_days == clingen_dosage.CACHE_MAX_AGE_DAYS
        shutil.copy(DOSAGE, cached)
        return cached

    with mock.patch.object(clingen_dosage, "fetch", fake_fetch):
        r = _invoke("load-dosage")
    assert r.exit_code == 0, r.output
    assert _query("SELECT count(*) FROM gene_dosage") == [(6,)]


def test_dosage_refuses_another_file(tmp_path, isolated_annotation_db):
    bad = tmp_path / "x.tsv"
    bad.write_text("#Gene Symbol\tfoo\nA\t1\n")
    r = _invoke("load-dosage", "--file", str(bad))
    assert r.exit_code != 0
    assert "not a ClinGen gene curation list" in r.output
    assert _query("SELECT count(*) FROM gene_dosage") == [(0,)]


def test_dosage_refuses_a_gene_listed_twice(tmp_path, isolated_annotation_db):
    from annotations.loaders.clingen_dosage import read_dosage

    lines = DOSAGE.read_text().splitlines()
    dup = tmp_path / "dup.tsv"
    dup.write_text("\n".join([*lines, lines[-1]]) + "\n")
    with pytest.raises(ValueError, match="gene listed twice: GENEX"):
        read_dosage(dup)


@pytest.mark.parametrize(
    ("token", "score"),
    [("0", 0), ("3", 3), ("30", 30), ("40", 40), ("-1", None), ("4", None),
     ("Not yet evaluated", None), ("", None)],
)  # fmt: skip
def test_dosage_score_tokens(token, score):
    from annotations.loaders.clingen_dosage import score as parse

    assert parse(token) == score


# ---------------------------------- constraint ----------------------------------


def _constraint_rows() -> dict:
    return {
        r[0]: r[1:]
        for r in _query(
            "SELECT gene_id, gene_symbol, transcript_id, mane_select, chrom, loeuf, "
            "pli, mis_z, loeuf_decile, constraint_flags FROM gene_constraint"
        )
    }


@pytest.mark.parametrize("fixture", [CONSTRAINT_41, CONSTRAINT_412])
def test_constraint_one_row_per_ensembl_gene(fixture, isolated_annotation_db):
    r = _invoke("load-constraint", "--file", str(fixture))
    assert r.exit_code == 0, r.output
    rows = _constraint_rows()
    # MANE Select wins; RefSeq NM_ row skipped; GENEC (neither) dropped
    assert rows["ENSG00000900001"] == (
        "GENEA", "ENST00000900011", True, "chr2", 0.12, 1.0, 3.5, 0, "[]",
    )  # fmt: skip
    # no MANE Select: the canonical transcript
    assert rows["ENSG00000900002"][:3] == ("GENEB", "ENST00000900022", False)
    # MANE Select beats canonical even when it is not flagged canonical
    assert rows["ENSG00000900005"][:3] == ("GENED", "ENST00000900052", True)
    # symbol NA is NULL; NA metrics are NULL
    assert rows["ENSG00000900004"] == (
        None, "ENST00000900041", True, "chr5", None, None, -0.50238, None,
        '["no_exp_lof"]',
    )  # fmt: skip
    assert "ENSG00000900003" not in rows
    assert ("ENSG00000900006" in rows) == (fixture == CONSTRAINT_412)


def test_constraint_counts_and_release(isolated_annotation_db):
    from annotations.loaders.gnomad_constraint import load

    s = load(CONSTRAINT_412)
    assert s == {
        "transcripts": 10,
        "refseq_skipped": 1,
        "genes": 5,
        "mane": 4,
        "canonical": 1,
        "dropped": 1,
        "release": "v4.1.2",
    }
    assert load(CONSTRAINT_41)["release"] == "v4.1"
    assert _query("SELECT count(*) FROM gene_constraint") == [(4,)]  # replaced


def test_constraint_reads_bgzip(tmp_path, isolated_annotation_db):
    from annotations.loaders.gnomad_constraint import load

    bgz = tmp_path / "gnomad.v4.1.2.constraint_metrics.tsv.bgz"
    with gzip.open(bgz, "wb") as fh:
        fh.write(CONSTRAINT_412.read_bytes())
    assert load(bgz)["genes"] == 5


def test_constraint_needs_a_file(isolated_annotation_db):
    r = _invoke("load-constraint")
    assert r.exit_code != 0
    assert "--file" in r.output


def test_constraint_refuses_another_file(tmp_path, isolated_annotation_db):
    bad = tmp_path / "x.tsv"
    bad.write_text("gene\tgene_id\nA\tENSG1\n")
    r = _invoke("load-constraint", "--file", str(bad))
    assert r.exit_code != 0
    assert "not a gnomAD constraint metrics TSV" in r.output


def test_constraint_refuses_two_mane_transcripts(tmp_path, isolated_annotation_db):
    from annotations.loaders.gnomad_constraint import read_constraint

    lines = CONSTRAINT_41.read_text().splitlines()
    twin = lines[1].replace("ENST00000900011", "ENST00000900019")
    path = tmp_path / "twin.tsv"
    path.write_text("\n".join([*lines, twin]) + "\n")
    with pytest.raises(ValueError, match="two MANE Select transcripts"):
        read_constraint(path)
