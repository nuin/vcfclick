"""Tests for curated CPIC pharmacogenomics (PGx) screening (CLI + Web)."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import uuid
from pathlib import Path

import pytest

from tests.fixtures._vcfgen import Site, write_vcf

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")


@pytest.fixture
def pgx_cohort(tmp_path, monkeypatch):
    import storage.db as sdb

    name = f"pgxdb_{uuid.uuid4().hex[:8]}"
    home = tmp_path / "home"
    ann = tmp_path / "ann.duckdb"
    sites = [
        # CYP2C19 *2/*2 hom-alt -> Poor metabolizer
        Site("chr10", 94781859, "G", "A", ("1/1:0,30:99:30",), fmt="GT:AD:GQ:DP"),
        # DPYD *2A het -> Intermediate metabolizer (activity score 1.0)
        Site("chr1", 97450058, "C", "T", ("0/1:15,15:99:30",), fmt="GT:AD:GQ:DP"),
        # SLCO1B1 *5 het -> Decreased function
        Site("chr12", 21178615, "T", "C", ("0/1:15,15:99:30",), fmt="GT:AD:GQ:DP"),
    ]
    vcf = write_vcf(
        tmp_path / "pgx.vcf",
        ["S1"],
        sites,
        contigs=(
            ("chr1", 250_000_000),
            ("chr10", 135_000_000),
            ("chr12", 135_000_000),
        ),
    )

    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env["VCFCLICK_BACKEND"] = "duckdb"
    env["VCFCLICK_ANNOTATIONS_DB"] = str(ann)

    for args in (
        ("db", "create", name),
        ("db", "ingest", name, str(vcf), "--ingest-id", "i1", "--serial"),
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
        yield name, env
    finally:
        session = sdb._sessions.pop(f"duckdb::{name}", None)
        if hasattr(session, "close"):
            session.close()


def test_db_pgx_detects_cyp2c19_dpyd_and_slco1b1(pgx_cohort):
    name, env = pgx_cohort
    r = subprocess.run(
        [VCFCLICK_BIN, "db", "pgx", name, "--sample", "S1", "--format", "json"],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    d = json.loads(r.stdout)
    assert d["summary"]["actionable_genes"] == 3
    by_gene = {g["gene"]: g for g in d["genes"]}
    assert by_gene["CYP2C19"]["diplotype"] == "*2/*2"
    assert by_gene["CYP2C19"]["phenotype"] == "Poor metabolizer"
    assert by_gene["DPYD"]["diplotype"] == "*1/*2A"
    assert by_gene["DPYD"]["activity_score"] == 1.0
    assert by_gene["DPYD"]["phenotype"] == "Intermediate metabolizer"
    assert by_gene["SLCO1B1"]["phenotype"] == "Decreased function"


def test_web_pgx_endpoint(pgx_cohort):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from vcfclick_web.app import app

    r = TestClient(app).get("/api/pgx", params={"sample": "S1"})
    assert r.status_code == 200
    assert r.json()["summary"]["actionable_genes"] == 3
