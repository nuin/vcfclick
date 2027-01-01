"""Tests for CNV / structural variant (`db sv`) screening (CLI + Web)."""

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
def sv_cohort(tmp_path, monkeypatch):
    import storage.db as sdb
    from annotations.db import get_connection

    name = f"svdb_{uuid.uuid4().hex[:8]}"
    home = tmp_path / "home"
    ann = tmp_path / "ann.duckdb"
    vcf = tmp_path / "sv.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=250000000>\n"
        "##contig=<ID=chr22,length=51000000>\n"
        '##ALT=<ID=DEL,Description="Deletion">\n'
        '##ALT=<ID=DUP,Description="Duplication">\n'
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPRO\tDAD\tMOM\n"
        "chr1\t500\t.\tA\tG\t99\tPASS\t.\tGT:CN:GQ\t0/1:2:99\t0/0:2:99\t0/0:2:99\n"
        "chr1\t1000000\tdup1\tN\t<DUP>\t99\tPASS\tSVTYPE=DUP;END=1080000;SVLEN=80000\tGT:CN:GQ\t0/1:3:99\t0/0:2:99\t0/1:3:99\n"
        "chr22\t19000000\tdel1\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=19150000;SVLEN=-150000\tGT:CN:GQ\t0/1:1:99\t0/0:2:99\t0/0:2:99\n"
    )
    ped = tmp_path / "sv.ped"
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
        assert r.returncode == 0, f"{args} failed:\n{r.stderr}"

    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setenv("VCFCLICK_BACKEND", "duckdb")
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(ann))
    monkeypatch.setenv("VCFCLICK_DB_NAME", name)

    conn = get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES "
        "('TBX1', 'chr22', 19010000, 19040000, '+', 'id1', 'protein_coding'), "
        "('DUPGENE', 'chr1', 1010000, 1050000, '+', 'id2', 'protein_coding')"
    )
    conn.execute(
        "INSERT INTO gene_dosage "
        "(gene_symbol, chrom, start_pos, end_pos, hi_score, hi_disease_id, ts_score, ts_disease_id) "
        "VALUES ('TBX1', 'chr22', 19010000, 19040000, 3, 'MONDO:0007455', 0, NULL), "
        "('DUPGENE', 'chr1', 1010000, 1050000, 0, NULL, 3, 'MONDO:0000001')"
    )
    conn.close()

    try:
        yield name, env
    finally:
        session = sdb._sessions.pop(f"duckdb::{name}", None)
        if hasattr(session, "close"):
            session.close()


def test_db_sv_detects_denovo_hi3_del_and_maternal_ts3_dup(sv_cohort):
    name, env = sv_cohort
    r = subprocess.run(
        [VCFCLICK_BIN, "db", "sv", name, "--proband", "PRO", "--format", "json"],
        env=env,
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    d = json.loads(r.stdout)
    # Regular 1bp SNV excluded; only the DEL and DUP remain
    assert d["summary"]["total_calls"] == 2
    assert d["summary"]["high_priority"] == 2
    by_type = {c["sv_type"]: c for c in d["calls"]}
    del_c = by_type["DEL"]
    assert del_c["inheritance"] == "de_novo"
    assert del_c["proband_cn"] == 1
    assert del_c["size_bp"] == 150_000
    assert del_c["clingen_hi"][0]["gene"] == "TBX1"
    assert del_c["clingen_hi"][0]["hi_score"] == 3

    dup_c = by_type["DUP"]
    assert dup_c["inheritance"] == "maternal"
    assert dup_c["proband_cn"] == 3
    assert dup_c["clingen_ts"][0]["gene"] == "DUPGENE"
    assert dup_c["clingen_ts"][0]["ts_score"] == 3


def test_web_sv_endpoint(sv_cohort):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from vcfclick_web.app import app

    r = TestClient(app).get("/api/sv", params={"proband": "PRO", "sv_type": "DEL"})
    assert r.status_code == 200
    d = r.json()
    assert d["summary"]["total_calls"] == 1
    assert d["calls"][0]["sv_type"] == "DEL"
