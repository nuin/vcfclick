"""Tests for ROH (Runs of Homozygosity) and trio UPD screening (CLI + Web)."""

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
def roh_upd_cohort(tmp_path, monkeypatch):
    """Build a trio with a planted 2.4 Mb maternal isodisomy / ROH on chr15
    and normal biparental heterozygous calls on chr1."""
    import storage.db as sdb
    from annotations.db import get_connection

    name = f"rohdb_{uuid.uuid4().hex[:8]}"
    home = tmp_path / "home"
    ann = tmp_path / "ann.duckdb"
    samples = ["PRO", "DAD", "MOM"]
    sites: list[Site] = []

    # chr15: 25 homozygous alt sites in PRO spanning 2.4 Mb (100 kb spacing),
    # maternal origin (MOM=0/1, DAD=0/0 -> maternal UPiD + ROH!)
    for i in range(25):
        pos = 25_000_000 + i * 100_000
        sites.append(
            Site(
                "chr15",
                pos,
                "A",
                "G",
                ("1/1:0,30:99:30", "0/0:30,0:99:30", "0/1:15,15:99:30"),
                fmt="GT:AD:GQ:DP",
            )
        )

    # chr1: 12 normal biparental het sites (DAD=1/1, MOM=0/0, PRO=0/1)
    for i in range(12):
        pos = 1_000_000 + i * 100_000
        sites.append(
            Site(
                "chr1",
                pos,
                "C",
                "T",
                ("0/1:15,15:99:30", "1/1:0,30:99:30", "0/0:30,0:99:30"),
                fmt="GT:AD:GQ:DP",
            )
        )

    vcf = write_vcf(
        tmp_path / "roh_upd.vcf",
        samples,
        sites,
        contigs=(("chr1", 250_000_000), ("chr15", 102_000_000)),
    )
    ped = tmp_path / "roh_upd.ped"
    ped.write_text(
        "F1\tPRO\tDAD\tMOM\t1\t2\nF1\tDAD\t0\t0\t1\t1\nF1\tMOM\t0\t0\t2\t1\n"
    )

    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env["VCFCLICK_BACKEND"] = "duckdb"
    env["VCFCLICK_ANNOTATIONS_DB"] = str(ann)

    def run(*args):
        r = subprocess.run(
            [VCFCLICK_BIN, *args], env=env, capture_output=True, text=True
        )
        assert r.returncode == 0, f"{' '.join(args)} failed:\n{r.stderr}"
        return r

    run("db", "create", name)
    run(
        "db",
        "ingest",
        name,
        str(vcf),
        "--ingest-id",
        "i1",
        "--serial",
        "--keep-reference",
    )
    run("db", "ped", name, str(ped))

    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setenv("VCFCLICK_BACKEND", "duckdb")
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(ann))
    monkeypatch.setenv("VCFCLICK_DB_NAME", name)

    conn = get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES "
        "('UBE3A', 'chr15', 25333728, 25439056, '-', 'id', 'protein_coding')"
    )
    conn.close()

    try:
        yield name, env
    finally:
        session = sdb._sessions.pop(f"duckdb::{name}", None)
        if hasattr(session, "close"):
            session.close()


def test_db_roh_detects_chr15_run_and_imprinting_and_gene(roh_upd_cohort):
    name, env = roh_upd_cohort
    r = subprocess.run(
        [
            VCFCLICK_BIN,
            "db",
            "roh",
            name,
            "--sample",
            "PRO",
            "--min-variants",
            "20",
            "--min-mb",
            "1.0",
            "--format",
            "json",
        ],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    d = json.loads(r.stdout)
    assert d["summary"]["segment_count"] == 1
    seg = d["segments"][0]
    assert seg["chrom"] == "chr15"
    assert seg["length_mb"] == pytest.approx(2.4, abs=0.01)
    assert seg["n_hom"] == 25 and seg["n_het"] == 0
    assert "Prader-Willi" in seg["imprinted_chrom"]
    assert "UBE3A" in seg["genes"]
    assert d["summary"]["f_roh"] > 0


def test_db_upd_flags_maternal_isodisomy_on_chr15_only(roh_upd_cohort):
    name, env = roh_upd_cohort
    r = subprocess.run(
        [
            VCFCLICK_BIN,
            "db",
            "upd",
            name,
            "--proband",
            "PRO",
            "--min-informative",
            "5",
            "--format",
            "json",
        ],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    d = json.loads(r.stdout)
    assert [c["chrom"] for c in d["candidates"]] == ["chr15"]
    c15 = d["candidates"][0]
    assert c15["call"] == "maternal_isodisomy"
    assert c15["mat_upid"] == 25 and c15["pat_upid"] == 0
    assert "Prader-Willi" in c15["imprinted_disorder"]
    by_chr = {c["chrom"]: c for c in d["chromosomes"]}
    assert by_chr["chr1"]["call"] is None and by_chr["chr1"]["biparental"] == 12


def test_web_roh_and_upd_endpoints(roh_upd_cohort):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from vcfclick_web.app import app

    client = TestClient(app)
    r_roh = client.get("/api/roh", params={"sample": "PRO", "min_variants": 20})
    assert r_roh.status_code == 200
    assert r_roh.json()["segments"][0]["chrom"] == "chr15"

    r_upd = client.get("/api/upd", params={"proband": "PRO"})
    assert r_upd.status_code == 200
    assert r_upd.json()["candidates"][0]["call"] == "maternal_isodisomy"
