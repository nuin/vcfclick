"""Tests for the interactive ACMG & case curation workbench in `vcfclick web`.

Covers:
- Read-only ACMG rule catalog (`GET /api/acmg/rules`), live override
  simulation (`POST /api/acmg/preview` over inline criteria and saved cases),
  and report download (`GET /api/cases/{case}/report`).
- Read-only default guarantees (403 on write routes when `--curate` is off,
  405 on `POST /api/cases/{case}`, no CSRF token leaked in `/`).
- `--curate` CSRF, Origin, Referer, Host, and localhost CLI defenses.
- End-to-end case creation, ACMG criterion override tagging, hash-chained
  audit log verification, and finalization immutability (409).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import uuid
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from vcfclick_web.app import app  # noqa: E402
from vcfclick_web.curate import CURATE_ENV, CSRF_HEADER, _CSRF_TOKEN  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
FIX = Path(__file__).parent / "fixtures"

client = TestClient(app)


@pytest.fixture
def curate_store(tmp_path, monkeypatch):
    """Build a single-ingestion DuckDB trio cohort with gene annotations and
    point the in-process FastAPI app at it."""
    import storage.db as sdb
    from annotations.db import get_connection

    name = f"curdb_{uuid.uuid4().hex[:8]}"
    home = tmp_path / "home"
    ann = tmp_path / "ann.duckdb"
    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env["VCFCLICK_BACKEND"] = "duckdb"
    env["VCFCLICK_ANNOTATIONS_DB"] = str(ann)

    def run(*args):
        r = subprocess.run(
            [VCFCLICK_BIN, *args], env=env, capture_output=True, text=True
        )
        assert r.returncode == 0, f"{' '.join(args)} failed:\n{r.stderr}"

    run("db", "create", name)
    run(
        "db",
        "ingest",
        name,
        str(FIX / "trio.vcf.gz"),
        "--ingest-id",
        "i1",
        "--serial",
        "--keep-reference",
    )
    run("db", "ped", name, str(FIX / "trio.ped"))

    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setenv("VCFCLICK_BACKEND", "duckdb")
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(ann))
    monkeypatch.setenv("VCFCLICK_DB_NAME", name)
    monkeypatch.delenv(CURATE_ENV, raising=False)

    conn = get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES "
        "('GENEX', 'chr1', 1, 100000, '+', 'id', 'protein_coding')"
    )
    conn.close()

    try:
        yield name, home
    finally:
        session = sdb._sessions.pop(f"duckdb::{name}", None)
        if hasattr(session, "close"):
            session.close()


def _csrf_headers() -> dict[str, str]:
    return {CSRF_HEADER: _CSRF_TOKEN}


# ───────────────────────── SPA & catalog ─────────────────────────


def test_spa_exposes_workbench_and_hides_csrf_in_readonly(monkeypatch):
    monkeypatch.delenv(CURATE_ENV, raising=False)
    r = client.get("/")
    assert r.status_code == 200
    assert 'data-tab="evidence"' in r.text
    assert 'data-tab="cases"' in r.text
    assert 'data-tab="compare"' in r.text
    assert "<option>carrier</option>" in r.text
    assert 'id="r-sf"' in r.text
    assert "renderEvidenceGraphSvg" in r.text
    assert "renderAcmgMatrix" in r.text
    assert "renderPedigreeSvg" in r.text
    assert "runCaseReanalyze" in r.text
    assert "addUserEvidenceRow" in r.text
    assert "hpoSuggest" in r.text
    assert "toggleAnnotationsDrawer" in r.text
    assert "selectCaseRun" in r.text
    assert "/api/literature" in r.text
    assert "/api/hpo/search" in r.text
    assert "/api/annotations/status" in r.text
    assert _CSRF_TOKEN not in r.text
    assert 'const CSRF_TOKEN = "";' in r.text
    assert "let CURATE_ENABLED = false;" in r.text


def test_spa_injects_csrf_only_when_curate_enabled(monkeypatch):
    monkeypatch.setenv(CURATE_ENV, "1")
    r = client.get("/")
    assert r.status_code == 200
    m = re.search(r'const CSRF_TOKEN = "([^"]+)";', r.text)
    assert m and m.group(1) == _CSRF_TOKEN
    assert "let CURATE_ENABLED = true;" in r.text


def test_acmg_rules_catalog():
    r = client.get("/api/acmg/rules")
    assert r.status_code == 200
    d = r.json()
    assert "RESEARCH PREVIEW" in d["banner"]
    by_code = {x["code"]: x for x in d["rules"]}
    assert "PVS1" in by_code and by_code["PVS1"]["direction"] == "pathogenic"
    assert by_code["PM2"]["default_strength"] == "Supporting"
    assert by_code["BA1"]["strengths"] == ["Stand-alone"]
    assert set(d["tags"]) == {"candidate", "reported", "secondary_finding", "excluded"}
    assert set(d["classes"]) == {"P", "LP", "VUS", "LB", "B"}


# ───────────────────────── read-only ACMG preview ─────────────────────────


def test_acmg_preview_inline_criteria_and_pejaver_cap():
    base = [
        {
            "code": "PM2",
            "direction": "pathogenic",
            "met": "met",
            "strength": "Supporting",
            "points": 1,
            "inputs": {},
            "missing_input": None,
            "rule": "gnomAD absent",
            "source": "SVI",
            "reason": "absent",
        },
        {
            "code": "PP3",
            "direction": "pathogenic",
            "met": "not_met",
            "strength": None,
            "points": 0,
            "inputs": {},
            "missing_input": None,
            "rule": "in silico",
            "source": "Pejaver 2022",
            "reason": "below threshold",
        },
        {
            "code": "PM1",
            "direction": "pathogenic",
            "met": "met",
            "strength": "Moderate",
            "points": 2,
            "inputs": {},
            "missing_input": None,
            "rule": "hotspot",
            "source": "Richards 2015",
            "reason": "in domain",
        },
    ]
    # Simulate upgrading PP3 to Strong (4) alongside PM1 Moderate (2):
    # Pejaver 2022 caps PP3 + PM1 at 4 points total, plus PM2 (1) -> 5 (VUS).
    r = client.post(
        "/api/acmg/preview",
        json={
            "variant": "chr1:100:A:G",
            "criteria": base,
            "overrides": {"PP3": "Strong", "PS2": "Strong"},
        },
    )
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["before"]["points"] == 3 and d["before"]["class"] == "VUS"
    # PP3+PM1 capped at 4 + PM2 (1) + PS2 (4) = 9 -> LP
    assert d["after"]["points"] == 9 and d["after"]["class"] == "LP"
    by_code = {c["code"]: c for c in d["criteria"]}
    assert by_code["PS2"]["overridden"] is True
    assert by_code["PS2"]["override_source"] == "draft"
    assert by_code["PP3"]["points"] + by_code["PM1"]["points"] <= 4


def test_acmg_preview_rejects_bad_override():
    r = client.post(
        "/api/acmg/preview",
        json={"criteria": [], "overrides": {"NOPE": "met"}},
    )
    assert r.status_code == 400
    assert "not an ACMG criterion" in r.json()["error"]

    r2 = client.post(
        "/api/acmg/preview",
        json={"criteria": [], "overrides": {"PM2": "Stand-alone"}},
    )
    assert r2.status_code == 400
    assert "BA1" in r2.json()["error"]


# ───────────────────────── security gates ─────────────────────────


def test_write_routes_refused_in_readonly_mode(curate_store):
    assert client.get("/api/meta").json()["curate"] is False
    # Write routes return 403 even with the token when --curate is off
    r1 = client.post(
        "/api/cases/create",
        json={"case": "c1", "proband": "CHILD"},
        headers=_csrf_headers(),
    )
    assert r1.status_code == 403
    assert "--curate" in r1.json()["error"]

    r2 = client.post(
        "/api/cases/c1/tag",
        json={
            "variant": "chr1:100:A:G",
            "tag": "candidate",
            "curator": "ana",
        },
        headers=_csrf_headers(),
    )
    assert r2.status_code == 403

    r3 = client.post(
        "/api/cases/c1/finalize",
        json={"curator": "ana"},
        headers=_csrf_headers(),
    )
    assert r3.status_code == 403

    # Existing contract: POST /api/cases/{case} remains 405
    assert client.post("/api/cases/c1").status_code == 405


def test_curate_mode_enforces_csrf_origin_referer_and_host(curate_store, monkeypatch):
    monkeypatch.setenv(CURATE_ENV, "1")
    payload = {"case": "c_sec", "proband": "CHILD"}

    # Missing CSRF token
    r = client.post("/api/cases/create", json=payload)
    assert r.status_code == 403 and "CSRF" in r.json()["error"]

    # Wrong CSRF token
    r = client.post(
        "/api/cases/create",
        json=payload,
        headers={CSRF_HEADER: "wrong-token"},
    )
    assert r.status_code == 403 and "CSRF" in r.json()["error"]

    # Cross-origin Origin header even with valid token
    r = client.post(
        "/api/cases/create",
        json=payload,
        headers={**_csrf_headers(), "Origin": "https://evil.example"},
    )
    assert r.status_code == 403 and "localhost" in r.json()["error"]

    # Cross-origin Referer header even with valid token
    r = client.post(
        "/api/cases/create",
        json=payload,
        headers={**_csrf_headers(), "Referer": "https://evil.example/attack"},
    )
    assert r.status_code == 403 and "localhost" in r.json()["error"]

    # DNS-rebinding Host header even with valid token
    r = client.post(
        "/api/cases/create",
        json=payload,
        headers={**_csrf_headers(), "Host": "evil.example:8765"},
    )
    assert r.status_code == 403 and "Host" in r.json()["error"]


def test_cli_refuses_curate_on_non_loopback_host(curate_store):
    name, _ = curate_store
    r = subprocess.run(
        [VCFCLICK_BIN, "web", name, "--curate", "--host", "0.0.0.0", "--no-browser"],
        env=os.environ.copy(),
        capture_output=True,
        text=True,
    )
    assert r.returncode != 0
    assert "localhost-only" in r.stderr


# ───────────────────────── end-to-end curation workflow ─────────────────────────


def test_end_to_end_create_preview_tag_report_and_finalize(curate_store, monkeypatch):
    from cli import case_store as cs

    name, _ = curate_store
    monkeypatch.setenv(CURATE_ENV, "1")
    assert client.get("/api/meta").json()["curate"] is True

    # File-path fields are forbidden on create (422)
    bad_field = client.post(
        "/api/cases/create",
        json={"case": "c_bad", "proband": "CHILD", "fasta": "/etc/passwd"},
        headers=_csrf_headers(),
    )
    assert bad_field.status_code == 422

    # @FILE HPO and path presets are refused (400)
    bad_hpo = client.post(
        "/api/cases/create",
        json={"case": "c_bad", "proband": "CHILD", "hpo": ["@/etc/hosts"]},
        headers=_csrf_headers(),
    )
    assert bad_hpo.status_code == 400 and "@FILE" in bad_hpo.json()["error"]

    # 1. Create a case via HTTP
    created = client.post(
        "/api/cases/create",
        json={
            "case": "web_c1",
            "proband": "CHILD",
            "mode": "discovery",
            "limit": 50,
            "secondary_findings": True,
        },
        headers={**_csrf_headers(), "Origin": "http://127.0.0.1:8765"},
    )
    assert created.status_code == 200, created.text
    cd = created.json()
    assert cd["run"] == 1
    assert cd["summary"]["name"] == "web_c1"
    assert cd["summary"]["candidates"] >= 1

    # Pick the first ranked variant
    cands = cd["document"]["case"]["runs"][-1]["rank"]["candidates"]
    v0 = cands[0]["variants"][0]
    vkey = f"{v0['chrom']}:{v0['pos']}:{v0['ref']}:{v0['alt']}"

    # 2. Preview ACMG criterion overrides over the saved case (read-only)
    prev = client.post(
        "/api/acmg/preview",
        json={
            "case": "web_c1",
            "variant": vkey,
            "overrides": {"PS2": "Very Strong", "PM2": "Supporting"},
        },
    )
    assert prev.status_code == 200, prev.text
    pd = prev.json()
    assert pd["after"]["points"] > pd["before"]["points"]
    assert pd["draft_overrides"] == {"PS2": "Very Strong", "PM2": "Supporting"}

    # 3. Record a curation tag entry with overrides via HTTP
    tagged = client.post(
        "/api/cases/web_c1/tag",
        json={
            "variant": vkey,
            "tag": "reported",
            "class": "LP",
            "criteria": {"PS2": "Strong", "PM2": "not_met"},
            "note": "Confirmed de novo in trio review",
            "curator": "ana",
        },
        headers=_csrf_headers(),
    )
    assert tagged.status_code == 200, tagged.text
    td = tagged.json()
    assert td["entry"]["seq"] == 1
    assert td["entry"]["tag"] == "reported"
    assert td["entry"]["class"] == "LP"
    assert td["entry"]["acmg_after"] is not None

    # Verify disk hash-chain integrity via case_store.load()
    loaded = cs.load(name, "web_c1")
    assert len(loaded.log) == 1
    assert loaded.state.variants[vkey].tag == "reported"
    assert loaded.state.variants[vkey].curator_class == "LP"
    assert loaded.state.variants[vkey].overrides == {
        "PM2": "not_met",
        "PS2": "Strong",
    }

    # Subsequent preview merges prior log overrides with new draft overrides
    prev2 = client.post(
        "/api/acmg/preview",
        json={
            "case": "web_c1",
            "variant": vkey,
            "overrides": {"PP3": "Moderate"},
        },
    ).json()
    assert prev2["prior_overrides"] == {"PM2": "not_met", "PS2": "Strong"}
    assert prev2["draft_overrides"] == {"PP3": "Moderate"}
    by_code = {c["code"]: c for c in prev2["criteria"]}
    assert by_code["PS2"]["override_source"] == "log"
    assert by_code["PP3"]["override_source"] == "draft"

    # 4. Download reports in md, html, json
    for fmt, needle in (
        ("md", "# Case report:"),
        ("html", "RESEARCH PREVIEW"),
        ("json", '"web_c1"'),
    ):
        rep = client.get(f"/api/cases/web_c1/report?format={fmt}")
        assert rep.status_code == 200
        assert needle in rep.text
    assert (
        json.loads(client.get("/api/cases/web_c1/report?format=json").text)["case"]
        == "web_c1"
    )
    assert client.get("/api/cases/web_c1/report?format=pdf").status_code == 400

    # 5. Finalize the case
    fin = client.post(
        "/api/cases/web_c1/finalize",
        json={"curator": "ana"},
        headers=_csrf_headers(),
    )
    assert fin.status_code == 200, fin.text
    assert fin.json()["finalized"]["curator"] == "ana"
    assert cs.load(name, "web_c1").finalized is not None

    # 6. Finalized case refuses all subsequent writes with 409
    after_tag = client.post(
        "/api/cases/web_c1/tag",
        json={"variant": vkey, "tag": "excluded", "curator": "ana"},
        headers=_csrf_headers(),
    )
    assert after_tag.status_code == 409

    after_create = client.post(
        "/api/cases/create",
        json={"case": "web_c1", "proband": "CHILD"},
        headers=_csrf_headers(),
    )
    assert after_create.status_code == 409

    after_fin = client.post(
        "/api/cases/web_c1/finalize",
        json={"curator": "ana"},
        headers=_csrf_headers(),
    )
    assert after_fin.status_code == 409


# ───────────────────────── cached literature endpoint ─────────────────────────


def test_literature_endpoint_reads_local_cache_only(curate_store):
    import datetime

    from annotations.db import get_connection
    from annotations.literature import Citation, QueryResult, store_results

    # Unfetched gene returns clean not_fetched without network
    r0 = client.get("/api/literature", params={"gene": "BRCA1"})
    assert r0.status_code == 200
    d0 = r0.json()
    assert d0["genes"][0]["status"] == "not_fetched"
    assert d0["genes"][0]["citations"] == []

    # Seed a cached PubTator3 entry and verify it is returned
    conn = get_connection()
    store_results(
        conn,
        [
            QueryResult(
                kind="gene",
                query="GENEX",
                source="pubtator3",
                status="found",
                query_id="@GENE_GENEX",
                total_hits=1,
                citations=[
                    Citation(
                        pmid=31234567,
                        title="GENEX pathogenic variants in neurodevelopmental disorder",
                        year=2024,
                        journal="Am J Hum Genet",
                    )
                ],
            )
        ],
        datetime.datetime(2026, 12, 30, 12, 0, 0),
    )
    conn.close()

    r1 = client.get("/api/literature", params={"gene": "GENEX", "limit": 5})
    assert r1.status_code == 200
    d1 = r1.json()
    assert d1["genes"][0]["status"] == "cached"
    assert d1["genes"][0]["citations"][0]["pmid"] == 31234567
    assert "GENEX pathogenic" in d1["genes"][0]["citations"][0]["title"]


# ───────────────────────── case reanalysis endpoint ─────────────────────────


def test_case_reanalyze_preview_save_clinvar_diff_and_guards(curate_store, monkeypatch):
    from annotations.db import get_connection
    from cli import case_store as cs

    name, _ = curate_store
    monkeypatch.setenv(CURATE_ENV, "1")

    # Create run 1
    created = client.post(
        "/api/cases/create",
        json={"case": "re_c1", "proband": "CHILD", "mode": "discovery"},
        headers=_csrf_headers(),
    )
    assert created.status_code == 200, created.text
    cands = created.json()["document"]["case"]["runs"][-1]["rank"]["candidates"]
    v0 = cands[0]["variants"][0]

    # File-path fields forbidden on reanalyze (422)
    bad = client.post(
        "/api/cases/re_c1/reanalyze",
        json={"save": False, "store": "/tmp/other.duckdb"},
    )
    assert bad.status_code == 422

    # Dry-run preview (save=False) works even in read-only mode without CSRF!
    monkeypatch.delenv(CURATE_ENV, raising=False)
    dry = client.post("/api/cases/re_c1/reanalyze", json={"save": False})
    assert dry.status_code == 200, dry.text
    dd = dry.json()
    assert dd["document"] is None
    assert dd["reanalysis"]["compared_with"]["run"] == 1
    assert dd["reanalysis"]["rerun"]["saved_as_run"] is None
    assert len(cs.load(name, "re_c1").doc["runs"]) == 1

    # save=True is refused (403) in read-only mode
    ro_save = client.post(
        "/api/cases/re_c1/reanalyze",
        json={"save": True},
        headers=_csrf_headers(),
    )
    assert ro_save.status_code == 403

    # Seed a new ClinVar Pathogenic assertion on the top candidate variant
    conn = get_connection()
    conn.execute(
        "INSERT INTO clinvar_variants (chrom, pos, ref, alt, clin_sig, "
        "review_status, stars, condition, clinvar_id) "
        "VALUES (?, ?, ?, ?, 'Pathogenic', 'criteria provided, single submitter', "
        "1, 'Developmental disorder', '999001')",
        [v0["chrom"], int(v0["pos"]), v0["ref"], v0["alt"]],
    )
    conn.execute(
        "INSERT OR REPLACE INTO annotation_sources "
        "(source, release, license_spdx, redistribution, file_sha256, loader_version, loaded_at) "
        "VALUES ('clinvar', '2026-12-31', 'CC0-1.0', 'open', 'abc', '1', CURRENT_TIMESTAMP)"
    )
    conn.close()

    # Enable --curate: save=True without CSRF -> 403; with CSRF -> appends Run 2
    monkeypatch.setenv(CURATE_ENV, "1")
    no_csrf = client.post("/api/cases/re_c1/reanalyze", json={"save": True})
    assert no_csrf.status_code == 403

    saved = client.post(
        "/api/cases/re_c1/reanalyze",
        json={"save": True},
        headers=_csrf_headers(),
    )
    assert saved.status_code == 200, saved.text
    sd = saved.json()
    assert sd["reanalysis"]["rerun"]["saved_as_run"] == 2
    assert sd["reanalysis"]["counts"]["assertion"] >= 1
    assert any(
        ch.get("kind") == "assertion" and ch.get("gained_plp")
        for ch in sd["reanalysis"]["changes"]
    )
    assert len(cs.load(name, "re_c1").doc["runs"]) == 2

    # GET /api/cases/{case} returns latest run by default, all runs with all_runs=true
    one_run = client.get("/api/cases/re_c1").json()
    assert len(one_run["case"]["runs"]) == 1
    assert one_run["case"]["runs"][0]["run"] == 2
    all_runs = client.get("/api/cases/re_c1", params={"all_runs": True}).json()
    assert [r["run"] for r in all_runs["case"]["runs"]] == [1, 2]

    # Finalize and confirm save=True is refused (409) while dry-run still reads
    assert (
        client.post(
            "/api/cases/re_c1/finalize",
            json={"curator": "ana"},
            headers=_csrf_headers(),
        ).status_code
        == 200
    )
    fin_save = client.post(
        "/api/cases/re_c1/reanalyze",
        json={"save": True},
        headers=_csrf_headers(),
    )
    assert fin_save.status_code == 409
    assert (
        client.post("/api/cases/re_c1/reanalyze", json={"save": False}).status_code
        == 200
    )


# ───────────────────────── HPO search & annotation status ─────────────────────────


def test_hpo_search_and_annotations_status(curate_store):
    from annotations.db import get_connection

    # Empty HPO tables -> loaded: False
    empty = client.get("/api/hpo/search", params={"q": "seizure"}).json()
    assert empty["loaded"] is False and empty["terms"] == []

    # Fallback to hpo_gene_terms when hpo_terms is empty
    conn = get_connection()
    conn.execute(
        "INSERT INTO hpo_gene_terms VALUES "
        "('HP:0001250', 'Seizure', 'GENEX', '1'), "
        "('HP:0001250', 'Seizure', 'GENE2', '2'), "
        "('HP:0002069', 'Bilateral tonic-clonic seizure', 'GENEX', '1')"
    )
    conn.close()

    fb = client.get("/api/hpo/search", params={"q": "seiz"}).json()
    assert fb["loaded"] is True and fb["source_table"] == "hpo_gene_terms"
    assert [t["id"] for t in fb["terms"]] == ["HP:0001250", "HP:0002069"]

    # Primary hpo_terms table takes precedence once loaded
    conn = get_connection()
    conn.execute(
        "INSERT INTO hpo_terms VALUES "
        "('HP:0001250', 'Seizure'), "
        "('HP:0001252', 'Hypotonia'), "
        "('HP:0002376', 'Developmental regression')"
    )
    conn.execute(
        "INSERT OR REPLACE INTO annotation_sources "
        "(source, release, license_spdx, redistribution, file_sha256, loader_version, loaded_at) "
        "VALUES ('hpo_ontology', '2026-12-01', 'HPO', 'open', 'def', '1', CURRENT_TIMESTAMP)"
    )
    conn.close()

    hit = client.get("/api/hpo/search", params={"q": "HP:0001252"}).json()
    assert hit["source_table"] == "hpo_terms"
    assert hit["terms"] == [{"id": "HP:0001252", "name": "Hypotonia"}]

    # Annotations status lists sources and table counts
    st = client.get("/api/annotations/status").json()
    assert st["counts"]["refseq_genes"] == 1
    assert st["counts"]["hpo_terms"] == 3
    assert any(
        s["source"] == "hpo_ontology" and s["release"] == "2026-12-01"
        for s in st["sources"]
    )
