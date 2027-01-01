"""Tests for MCP Emedgene parity tools and `--extended-screens` case bundling."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import uuid
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
FIX = Path(__file__).parent / "fixtures"


@pytest.fixture
def extended_cohort(tmp_path, monkeypatch):
    import storage.db as sdb

    name = f"extdb_{uuid.uuid4().hex[:8]}"
    home = tmp_path / "home"
    ann = tmp_path / "ann.duckdb"
    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env["VCFCLICK_BACKEND"] = "duckdb"
    env["VCFCLICK_ANNOTATIONS_DB"] = str(ann)

    for args in (
        ("db", "create", name),
        (
            "db",
            "ingest",
            name,
            str(FIX / "trio.vcf.gz"),
            "--ingest-id",
            "i1",
            "--serial",
            "--keep-reference",
        ),
        ("db", "ped", name, str(FIX / "trio.ped")),
    ):
        r = subprocess.run(
            [VCFCLICK_BIN, *args], env=env, capture_output=True, text=True
        )
        assert r.returncode == 0, r.stderr

    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setenv("VCFCLICK_BACKEND", "duckdb")
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(ann))
    monkeypatch.setenv("VCFCLICK_DB_NAME", name)
    try:
        yield name, home, env
    finally:
        session = sdb._sessions.pop(f"duckdb::{name}", None)
        if hasattr(session, "close"):
            session.close()


def test_mcp_emedgene_tools_return_structured_json(extended_cohort):
    pytest.importorskip("mcp")
    from vcfclick_mcp import server

    assert "observed" in server.extract_hpo_from_text("HP:0001250 without HP:0001251")
    assert "summary" in server.roh_screen("CHILD")
    assert "chromosomes" in server.upd_screen("CHILD")
    assert "summary" in server.mito_screen("CHILD")
    assert "genes" in server.pgx_screen("CHILD")
    assert "calls" in server.sv_screen("CHILD")
    assert "calls" in server.str_screen("CHILD")


def test_case_create_and_report_with_extended_screens(extended_cohort, tmp_path):
    name, _home, env = extended_cohort
    r = subprocess.run(
        [
            VCFCLICK_BIN,
            "db",
            "case",
            "create",
            name,
            "c_ext",
            "--proband",
            "CHILD",
            "--mode",
            "discovery",
            "--extended-screens",
        ],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr

    rep_md = subprocess.run(
        [VCFCLICK_BIN, "db", "case", "report", name, "c_ext", "--format", "md"],
        env=env,
        capture_output=True,
        text=True,
    )
    assert rep_md.returncode == 0, rep_md.stderr
    assert "Extended screens (research preview)" in rep_md.stdout
    assert "PGx (CPIC)" in rep_md.stdout
    assert "Trio UPD" in rep_md.stdout

    rep_json = subprocess.run(
        [VCFCLICK_BIN, "db", "case", "report", name, "c_ext", "--format", "json"],
        env=env,
        capture_output=True,
        text=True,
    )
    d = json.loads(rep_json.stdout)
    assert set(d["extended_screens"]) >= {"roh", "upd", "mito", "pgx", "sv", "str"}


def test_analyze_dry_run_includes_extended_screens(tmp_path):
    r = subprocess.run(
        [
            VCFCLICK_BIN,
            "analyze",
            str(FIX / "trio.vcf.gz"),
            "--proband",
            "CHILD",
            "--ped",
            str(FIX / "trio.ped"),
            "--extended-screens",
            "--dry-run",
        ],
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    assert "--extended-screens" in r.stdout
