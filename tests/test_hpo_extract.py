"""Tests for offline clinical notes → HPO extraction (CLI, library, and Web)."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")


@pytest.fixture
def hpo_ann_db(tmp_path, monkeypatch):
    from annotations.db import get_connection

    ann = tmp_path / "ann.duckdb"
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(ann))
    conn = get_connection()
    conn.executemany(
        "INSERT INTO hpo_terms VALUES (?, ?)",
        [
            ("HP:0001250", "Seizure"),
            ("HP:0001251", "Ataxia"),
            ("HP:0001252", "Hypotonia"),
            ("HP:0001263", "Global developmental delay"),
            ("HP:0000252", "Microcephaly"),
            ("HP:0001639", "Hypertrophic cardiomyopathy"),
            ("HP:0000407", "Sensorineural hearing impairment"),
        ],
    )
    conn.close()
    return ann


def test_extract_hpo_matches_exact_plurals_abbreviations_and_negation(hpo_ann_db):
    from annotations.hpo_extract import extract_hpo

    note = (
        "3yo boy with intractable seizures, severe hypotonia, and GDD. "
        "No ataxia, denies microcephaly; sensorineural hearing loss ruled out. "
        "Also noted HP:0001639."
    )
    d = extract_hpo(note)
    assert d["loaded"] is True
    assert d["source_table"] == "hpo_terms"
    assert set(d["hpo_ids"]) == {"HP:0001250", "HP:0001252", "HP:0001263", "HP:0001639"}
    assert set(d["hpo_exclude_ids"]) == {"HP:0001251", "HP:0000252", "HP:0000407"}
    assert "--hpo " in d["cli_flags"] and "--hpo-exclude " in d["cli_flags"]


def test_extract_hpo_clause_boundary_stops_negation_bleed(hpo_ann_db):
    from annotations.hpo_extract import extract_hpo

    d = extract_hpo("No ataxia, but severe seizures and global developmental delay.")
    assert d["hpo_exclude_ids"] == ["HP:0001251"]
    assert set(d["hpo_ids"]) == {"HP:0001250", "HP:0001263"}


def test_extract_hpo_cli_formats_and_file(hpo_ann_db, tmp_path):
    env = os.environ.copy()
    env["VCFCLICK_ANNOTATIONS_DB"] = str(hpo_ann_db)
    note_file = tmp_path / "note.txt"
    note_file.write_text("Infant with seizures and hypotonia; microcephaly absent.\n")

    r = subprocess.run(
        [
            VCFCLICK_BIN,
            "annotations",
            "extract-hpo",
            "--file",
            str(note_file),
            "--format",
            "json",
        ],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    d = json.loads(r.stdout)
    assert set(d["hpo_ids"]) == {"HP:0001250", "HP:0001252"}
    assert d["hpo_exclude_ids"] == ["HP:0000252"]

    r_flags = subprocess.run(
        [
            VCFCLICK_BIN,
            "annotations",
            "extract-hpo",
            "seizures without ataxia",
            "--format",
            "flags",
        ],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r_flags.returncode == 0, r_flags.stderr
    assert r_flags.stdout.strip() == "--hpo HP:0001250 --hpo-exclude HP:0001251"


def test_extract_hpo_web_endpoint(hpo_ann_db):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from vcfclick_web.app import app

    client = TestClient(app)
    r = client.post(
        "/api/hpo/extract",
        json={"text": "Patient presents with GDD and epilepsy; no hypotonia."},
    )
    assert r.status_code == 200
    d = r.json()
    assert set(d["hpo_ids"]) == {"HP:0001263", "HP:0001250"}
    assert d["hpo_exclude_ids"] == ["HP:0001252"]
