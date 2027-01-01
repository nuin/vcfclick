"""Tests for STR repeat-expansion (`db str`) screening (CLI + Web)."""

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


@pytest.fixture
def str_cohort(tmp_path, monkeypatch):
    import storage.db as sdb

    name = f"strdb_{uuid.uuid4().hex[:8]}"
    home = tmp_path / "home"
    ann = tmp_path / "ann.duckdb"
    vcf = tmp_path / "eh.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr4,length=190000000>\n"
        "##contig=<ID=chr9,length=138000000>\n"
        "##contig=<ID=chrX,length=156000000>\n"
        '##ALT=<ID=STR44,Description="44 repeats">\n'
        '##ALT=<ID=STR85,Description="85 repeats">\n'
        '##ALT=<ID=STR20,Description="20 repeats">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat ID">\n'
        '##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Repeat copy number">\n'
        '##FORMAT=<ID=REPCI,Number=1,Type=String,Description="CI">\n'
        '##FORMAT=<ID=SO,Number=1,Type=String,Description="Support">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr4\t3074876\t.\tC\t<STR44>\t.\tPASS\tEND=3074933;REPID=HTT;RU=CAG\tGT:REPCN:REPCI:SO\t0/1:17/44:17-17/43-45:SPANNING/FLANKING\n"
        "chr9\t69037286\t.\tG\t<STR85>\t.\tPASS\tEND=69037304;REPID=FXN;RU=GAA\tGT:REPCN:REPCI:SO\t0/1:9/85:9-9/80-90:SPANNING/INREPEAT\n"
        "chrX\t147912050\t.\tC\t<STR20>\t.\tPASS\tEND=147912110;REPID=FMR1;RU=CGG\tGT:REPCN:REPCI:SO\t0/1:20/30:20-20/30-30:SPANNING/SPANNING\n"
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
        assert r.returncode == 0, f"{args} failed:\n{r.stderr}"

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


def test_db_str_classifies_htt_pathogenic_and_fxn_carrier(str_cohort):
    name, env = str_cohort
    r = subprocess.run(
        [VCFCLICK_BIN, "db", "str", name, "--sample", "S1", "--format", "json"],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    d = json.loads(r.stdout)
    # Normal FMR1 excluded unless --all-loci
    assert d["summary"]["total_reported"] == 2
    assert d["summary"]["pathogenic_expanded"] == 1
    assert d["summary"]["recessive_carrier_expanded"] == 1
    by_id = {c["locus_id"]: c for c in d["calls"]}
    assert by_id["HTT"]["status"] == "pathogenic_expanded"
    assert by_id["HTT"]["max_copies"] == 44
    assert by_id["FXN"]["status"] == "recessive_carrier_expanded"

    r_all = subprocess.run(
        [
            VCFCLICK_BIN,
            "db",
            "str",
            name,
            "--sample",
            "S1",
            "--all-loci",
            "--format",
            "json",
        ],
        env=env,
        capture_output=True,
        text=True,
    )
    assert json.loads(r_all.stdout)["summary"]["total_reported"] == 3


def test_web_str_endpoint(str_cohort):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from vcfclick_web.app import app

    r = TestClient(app).get("/api/str", params={"sample": "S1"})
    assert r.status_code == 200
    assert r.json()["summary"]["pathogenic_expanded"] == 1
