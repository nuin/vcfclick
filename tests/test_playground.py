"""End-to-end tests for the hosted multi-session vcfclick playground."""

from __future__ import annotations

import gzip
import re
import time
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from playground.config import PlaygroundConfig
from playground.server import create_app


def _make_config(tmp_path: Path, **overrides) -> PlaygroundConfig:
    defaults = dict(
        data_dir=tmp_path / "pg",
        annotations_db=None,
        max_upload_mb=1,
        session_ttl_minutes=60,
        max_sessions=10,
        rate_limit_per_min=50,
        allowed_origins=(),
        public_url="",
    )
    defaults.update(overrides)
    return PlaygroundConfig(**defaults)


@pytest.fixture()
def client(tmp_path: Path):
    cfg = _make_config(tmp_path)
    app = create_app(cfg)
    with TestClient(app) as tc:
        yield tc


def _extract_csrf(workbench_html: str) -> str:
    m = re.search(r"const CSRF_TOKEN = \"([^\"]+)\"", workbench_html)
    assert m, "CSRF_TOKEN not found in workbench HTML"
    return m.group(1)


def test_landing_health_and_config(client: TestClient):
    r = client.get("/")
    assert r.status_code == 200
    assert "Run vcfclick in your browser" in r.text
    assert "Research preview" in r.text
    assert r.headers["x-content-type-options"] == "nosniff"
    assert r.headers["x-frame-options"] == "DENY"

    h = client.get("/health")
    assert h.status_code == 200
    body = h.json()
    assert body["status"] == "ok"
    assert body["demos_ready"] is True
    assert body["annotations_mode"] == "seed"

    c = client.get("/api/playground/config")
    assert c.status_code == 200
    demo_ids = {d["id"] for d in c.json()["demos"]}
    assert {"epilepsy-trio", "cftr-trio", "cohort-diff"} <= demo_ids


def test_epilepsy_trio_demo_all_workbench_panels(client: TestClient):
    resp = client.post("/api/playground/demo/epilepsy-trio")
    assert resp.status_code == 201, resp.text
    info = resp.json()
    sid = info["session_id"]
    assert info["url"] == f"/s/{sid}/"
    assert info["sample_count"] == 3
    assert info["variant_count"] >= 30

    # Workbench HTML scopes /api/ paths and injects the session bar + CSRF token
    page = client.get(f"/s/{sid}/")
    assert page.status_code == 200
    assert f"/s/{sid}/api/meta" in page.text
    assert "pg-session-bar" in page.text
    csrf = _extract_csrf(page.text)

    # /api/meta
    meta = client.get(f"/s/{sid}/api/meta").json()
    assert meta["curate"] is True
    assert meta["bam_viewer"] is False
    assert set(meta["samples"]) == {"CHILD", "FATHER", "MOTHER"}

    # Pre-built case & HTML report
    cases = client.get(f"/s/{sid}/api/cases").json()
    names = [c["name"] for c in cases["cases"]]
    assert "dravet_trio" in names

    case_doc = client.get(f"/s/{sid}/api/cases/dravet_trio?all_runs=true").json()
    latest_run = case_doc["case"]["runs"][-1]
    candidates = latest_run.get("rank", {}).get("candidates", [])
    genes = {c.get("gene") for c in candidates}
    assert "SCN1A" in genes

    rep = client.get(f"/s/{sid}/api/cases/dravet_trio/report?format=html")
    assert rep.status_code == 200
    assert "SCN1A" in rep.text

    # Extended screens: SV, STR, ROH, UPD, mtDNA, PGx
    sv = client.get(f"/s/{sid}/api/sv?proband=CHILD").json()
    assert any("DMD" in (c.get("genes") or []) for c in sv.get("calls", []))

    str_res = client.get(f"/s/{sid}/api/str?sample=CHILD").json()
    assert any(
        c.get("locus_id") == "HTT" and c.get("status") == "pathogenic_expanded"
        for c in str_res.get("calls", [])
    )

    roh = client.get(f"/s/{sid}/api/roh?sample=CHILD").json()
    assert any(seg.get("chrom") == "chr6" for seg in roh.get("segments", []))

    upd = client.get(f"/s/{sid}/api/upd?proband=CHILD").json()
    assert upd.get("proband") == "CHILD"
    assert any(c.get("chrom") == "chr6" for c in upd.get("chromosomes", []))

    mito = client.get(f"/s/{sid}/api/mito?proband=CHILD").json()
    assert any(
        v.get("pos") == 3243 and v.get("proband_hf", 0) >= 0.75
        for v in mito.get("variants", [])
    )

    pgx = client.get(f"/s/{sid}/api/pgx?sample=CHILD").json()
    pgx_genes = {g.get("gene") for g in pgx.get("genes", [])}
    assert {"CYP2C19", "SLCO1B1", "DPYD"} <= pgx_genes

    # Read-only SQL works; destructive SQL is blocked by sql_guard
    q_ok = client.post(
        f"/s/{sid}/api/query",
        json={"sql": "SELECT count() AS n FROM variants"},
    )
    assert q_ok.status_code == 200
    assert q_ok.json()["rows"][0][0] >= 30

    q_bad = client.post(
        f"/s/{sid}/api/query",
        json={"sql": "DROP TABLE variants"},
    )
    assert q_bad.status_code in (200, 400, 403)
    assert q_bad.json().get("error")
    # Confirm table was NOT dropped
    q_after = client.post(
        f"/s/{sid}/api/query",
        json={"sql": "SELECT count() AS n FROM variants"},
    )
    assert q_after.json()["rows"][0][0] >= 30

    # Case curation write: rejected without CSRF, succeeds with session CSRF
    first_var = candidates[0]["variants"][0]
    variant_key = f"{first_var['chrom']}:{first_var['pos']}:{first_var['ref']}:{first_var['alt']}"
    tag_payload = {
        "variant": variant_key,
        "tag": "reported",
        "class": "P",
        "note": "Playground test curation",
        "curator": "tester",
    }
    no_csrf = client.post(f"/s/{sid}/api/cases/dravet_trio/tag", json=tag_payload)
    assert no_csrf.status_code == 403

    with_csrf = client.post(
        f"/s/{sid}/api/cases/dravet_trio/tag",
        json=tag_payload,
        headers={"X-VCFClick-CSRF": csrf},
    )
    assert with_csrf.status_code == 200, with_csrf.text

    # Pileup is explicitly disabled in hosted playground
    pileup = client.get(f"/s/{sid}/api/pileup?sample=CHILD&chrom=chr2&pos=166036283")
    assert pileup.status_code == 403


def test_other_demos_and_session_isolation(client: TestClient):
    r1 = client.post("/api/playground/demo/cftr-trio")
    r2 = client.post("/api/playground/demo/cohort-diff")
    assert r1.status_code == 201 and r2.status_code == 201
    s1 = r1.json()["session_id"]
    s2 = r2.json()["session_id"]
    assert s1 != s2

    m1 = client.get(f"/s/{s1}/api/meta").json()
    m2 = client.get(f"/s/{s2}/api/meta").json()
    assert set(m1["samples"]) == {"PROBAND", "DAD", "MOM"}
    assert len(m2["samples"]) == 12
    assert "EPI_01" in m2["samples"]

    # Deleting session 1 removes its DB without affecting session 2
    csrf1 = _extract_csrf(client.get(f"/s/{s1}/").text)
    del_bad = client.delete(f"/api/playground/sessions/{s1}")
    assert del_bad.status_code == 403

    del_ok = client.delete(
        f"/api/playground/sessions/{s1}",
        headers={"X-VCFClick-CSRF": csrf1},
    )
    assert del_ok.status_code == 200
    assert client.get(f"/s/{s1}/api/meta").status_code == 404
    assert client.get(f"/s/{s2}/api/meta").status_code == 200


def test_upload_gz_vcf_with_ped_and_clinical_note(client: TestClient):
    vcf = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr2,length=242193529>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tPA\tMA\n"
        "chr2\t166036283\t.\tG\tA\t900\tPASS\t.\tGT:DP:GQ\t0/1:60:99\t0/0:60:99\t0/0:60:99\n"
    )
    ped = "F1\tPA\t0\t0\t1\t1\nF1\tMA\t0\t0\t2\t1\nF1\tKID\tPA\tMA\t2\t2\n"
    gz_bytes = gzip.compress(vcf.encode("utf-8"))

    r = client.post(
        "/api/playground/upload",
        files={
            "vcf": ("my_trio.vcf.gz", gz_bytes, "application/gzip"),
            "ped": ("my_trio.ped", ped.encode("utf-8"), "text/plain"),
        },
        data={
            "proband": "KID",
            "clinical_note": "Proband has seizures and global developmental delay; no hearing loss.",
            "keep_reference": "true",
            "run_case": "true",
            "extended_screens": "true",
        },
    )
    assert r.status_code == 201, r.text
    info = r.json()
    assert info["sample_count"] == 3
    assert info["variant_count"] == 1
    assert "HP:0001250" in info["extracted_hpo"]
    assert "HP:0001263" in info["extracted_hpo"]
    assert "HP:0000407" not in info["extracted_hpo"]

    sid = info["session_id"]
    meta = client.get(f"/s/{sid}/api/meta").json()
    assert set(meta["samples"]) == {"KID", "PA", "MA"}


def test_security_limits_origin_and_ttl(tmp_path: Path):
    cfg = _make_config(tmp_path, max_upload_mb=1, session_ttl_minutes=1)
    app = create_app(cfg)
    with TestClient(app) as tc:
        # Cross-origin POST refused
        r_origin = tc.post(
            "/api/playground/demo/cohort-diff",
            headers={"Origin": "https://evil.example"},
        )
        assert r_origin.status_code == 403

        # Oversized upload rejected with 413
        big = b"##fileformat=VCFv4.2\n" + (b"x" * (1024 * 1024 + 512))
        r_big = tc.post(
            "/api/playground/upload",
            files={"vcf": ("too_big.vcf", big, "text/plain")},
        )
        assert r_big.status_code == 413

        # Invalid file extension rejected with 400
        r_ext = tc.post(
            "/api/playground/upload",
            files={"vcf": ("notes.txt", b"hello", "text/plain")},
        )
        assert r_ext.status_code == 400

        # Public notes->HPO endpoint
        r_hpo = tc.post(
            "/api/playground/extract-hpo",
            json={"text": "Patient has epilepsy and GDD. No hearing loss."},
        )
        assert r_hpo.status_code == 200
        obs = set(r_hpo.json()["hpo_ids"])
        exc = set(r_hpo.json()["hpo_exclude_ids"])
        assert "HP:0001250" in obs
        assert "HP:0001263" in obs
        assert "HP:0000365" in exc

        # TTL expiration returns 410 and deletes DB
        s = tc.post("/api/playground/demo/cohort-diff").json()
        sid = s["session_id"]
        app.state.manager._sessions[sid].expires_at = time.time() - 5
        expired = tc.get(f"/s/{sid}/api/meta")
        assert expired.status_code == 410
        assert not (cfg.vcfclick_home / "dbs" / sid).exists()
