"""Tests for mitochondrial (`chrM`/`MT`) heteroplasmy screening (CLI + Web)."""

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
def mito_cohort(tmp_path, monkeypatch):
    import storage.db as sdb

    name = f"mitodb_{uuid.uuid4().hex[:8]}"
    home = tmp_path / "home"
    ann = tmp_path / "ann.duckdb"
    samples = ["PRO", "DAD", "MOM"]
    sites = [
        # MELAS m.3243A>G: proband 68% heteroplasmic, mother 18% -> expanded
        Site(
            "chrM",
            3243,
            "A",
            "G",
            ("0/1:32,68:99:100", "0/0:100,0:99:100", "0/1:82,18:99:100"),
            fmt="GT:AD:GQ:DP",
        ),
        # Aminoglycoside deafness m.1555A>G: homoplasmic in proband & mother -> concordant
        Site(
            "chrM",
            1555,
            "A",
            "G",
            ("1/1:1,99:99:100", "0/0:100,0:99:100", "1/1:2,98:99:100"),
            fmt="GT:AD:GQ:DP",
        ),
        # Low-level 2% noise: filtered out at default 0.05
        Site(
            "chrM",
            5000,
            "C",
            "T",
            ("0/1:98,2:40:100", "0/0:100,0:99:100", "0/0:100,0:99:100"),
            fmt="GT:AD:GQ:DP",
        ),
    ]
    vcf = write_vcf(tmp_path / "mito.vcf", samples, sites, contigs=(("chrM", 16569),))
    ped = tmp_path / "mito.ped"
    ped.write_text(
        "F1\tPRO\tDAD\tMOM\t1\t2\nF1\tDAD\t0\t0\t1\t1\nF1\tMOM\t0\t0\t2\t1\n"
    )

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
            str(vcf),
            "--ingest-id",
            "i1",
            "--serial",
            "--keep-reference",
        ),
        ("db", "ped", name, str(ped)),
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


def test_db_mito_heteroplasmy_maternal_shift_and_canonical_loci(mito_cohort):
    name, env = mito_cohort
    r = subprocess.run(
        [VCFCLICK_BIN, "db", "mito", name, "--proband", "PRO", "--format", "json"],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    d = json.loads(r.stdout)
    assert d["summary"]["total_variants"] == 2
    assert d["summary"]["canonical_pathogenic"] == 2
    assert d["summary"]["maternal_expanded"] == 1
    by_m = {v["m_notation"]: v for v in d["variants"]}
    melas = by_m["m.3243A>G"]
    assert melas["proband_hf"] == 0.68 and melas["state"] == "heteroplasmic"
    assert melas["mother_hf"] == 0.18 and melas["maternal_shift"] == "expanded"
    assert melas["canonical_gene"] == "MT-TL1" and "MELAS" in melas["canonical_disease"]
    deaf = by_m["m.1555A>G"]
    assert deaf["state"] == "homoplasmic" and deaf["maternal_shift"] == "concordant"


def test_web_mito_endpoint(mito_cohort):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from vcfclick_web.app import app

    r = TestClient(app).get("/api/mito", params={"proband": "PRO"})
    assert r.status_code == 200
    assert r.json()["summary"]["total_variants"] == 2
