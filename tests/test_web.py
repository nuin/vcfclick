"""Tests for the optional `vcfclick web` UI (the `[web]` extra).

The whole module skips cleanly when fastapi/httpx aren't installed. The
combine endpoint and the write-guard need no database and run fully
in-process. The meta/query endpoints use a DuckDB cohort built via the
CLI in a subprocess — DuckDB sidesteps the chDB one-server-per-process
constraint that would otherwise clash with the rest of the suite in the
same process.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from storage.sql_guard import is_read_only  # noqa: E402
from vcfclick_web.app import app  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
FIX = Path(__file__).parent / "fixtures"

client = TestClient(app)

_HDR = (
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
)


def _vcf(sample_cols: str, rows: list[str]) -> str:
    head = (
        _HDR + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample_cols
    )
    return head + "\n" + "\n".join(rows) + "\n"


# ───────────────────────── no database needed ─────────────────────────


def test_index_serves_spa():
    r = client.get("/")
    assert r.status_code == 200
    assert "vcfclick" in r.text
    # the SPA must wire the API endpoints it depends on
    assert "/api/query" in r.text and "/api/combine" in r.text


def test_query_rejects_writes():
    r = client.post("/api/query", json={"sql": "DROP TABLE variants"})
    assert r.status_code == 200
    assert "read-only" in r.json()["error"].lower()


# The write guard must not be fooled by comments, multiple statements,
# CTE-prefixed DML, or file-write constructs — the bypasses a localhost
# server has to resist (CSRF / DNS-rebinding can POST to it).
@pytest.mark.parametrize(
    "sql",
    [
        "DROP TABLE variants",
        "/*x*/ DROP TABLE variants",
        "-- c\nDROP TABLE variants",
        "SELECT 1; DROP TABLE variants",
        "WITH c AS (SELECT 1) DELETE FROM variants",
        "SELECT 42 INTO OUTFILE '/tmp/x'",
        "COPY (SELECT 42) TO '/tmp/x'",
        "INSERT INTO variants VALUES (1)",
        "   update samples SET x = 1",
        "ATTACH 'evil.db'",
    ],
)
def test_guard_blocks_writes_and_bypasses(sql):
    assert is_read_only(sql) is False


# A read that leaves the cohort tables (a local file, a URL, the server's
# own state) is refused before any session is touched.
@pytest.mark.parametrize(
    "sql",
    [
        "SELECT * FROM file('/etc/hosts', 'LineAsString')",
        "SELECT content FROM read_text('/etc/hosts')",
        "SELECT * FROM read_csv('/etc/hosts')",
        "SELECT * FROM '/etc/hosts'",
        "SELECT * FROM url('http://169.254.169.254/', CSV)",
        "SELECT * FROM system.processes",
        "SELECT 1 SETTINGS readonly = 0",
    ],
)
def test_query_refuses_reads_outside_the_cohort(sql, monkeypatch):
    import vcfclick_web.app as web

    def boom():
        raise AssertionError("no session for a refused statement")

    monkeypatch.setattr(web, "get_session", boom)
    r = client.post("/api/query", json={"sql": sql})
    assert r.status_code == 200
    assert "read-only" in r.json()["error"].lower()


@pytest.mark.parametrize(
    "sql",
    [
        "SELECT * FROM variants LIMIT 5",
        "select chrom, pos from variants",
        "WITH c AS (SELECT 1 AS n) SELECT n FROM c",
        "SHOW TABLES",
        "DESCRIBE variants",
        "EXPLAIN SELECT 1",
        "SELECT count(*) FROM genotypes  -- trailing comment\n",
        # truncate()/replace() are functions, not statements — must pass
        "SELECT replace(chrom, 'chr', '') FROM variants",
        "SELECT truncate(qual) FROM variants",
    ],
)
def test_guard_allows_reads(sql):
    assert is_read_only(sql) is True


def test_combine_endpoint_prioritizes_and_annotates_set():
    first = _vcf(
        "S1\tS2",
        ["chr1\t202\t.\tC\tA\t.\t.\t.\tGT\t1/1\t0/1"],  # S2 = 0/1 here
    )
    second = _vcf(
        "S2\tS3",
        [
            "chr1\t202\t.\tC\tA\t.\t.\t.\tGT\t1/1\t0/1",  # S2 = 1/1 here (lower priority)
            "chr1\t404\t.\tT\tG\t.\t.\t.\tGT\t0/0\t1/1",
        ],
    )
    d = client.post("/api/combine", json={"first": first, "second": second}).json()

    assert d["samples"] == ["S1", "S2", "S3"]
    by_pos = {r["pos"]: r for r in d["records"]}
    # chr1:202 is in both → Intersection; S2 keeps first's 0/1, not 1/1
    assert by_pos[202]["set"] == "Intersection"
    assert by_pos[202]["cells"]["S2"].startswith("0/1")
    # chr1:404 only in second; S1 absent → ./.
    assert by_pos[404]["set"] == "second"
    assert by_pos[404]["cells"]["S1"].startswith("./.")


# ───────────────────── DuckDB-backed meta + query ─────────────────────


@pytest.fixture
def duckdb_cohort(tmp_path, monkeypatch):
    home = tmp_path / "home"
    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env["VCFCLICK_BACKEND"] = "duckdb"

    def run(*args):
        r = subprocess.run(
            [VCFCLICK_BIN, *args], env=env, capture_output=True, text=True
        )
        assert r.returncode == 0, f"{' '.join(args)} failed:\n{r.stderr}"

    run("db", "create", "webdb")
    run(
        "db",
        "ingest",
        "webdb",
        str(FIX / "trio.vcf.gz"),
        "--cohort",
        "trio",
        "--ingest-id",
        "i1",
        "--serial",
    )
    # Point the in-process app at the same DuckDB database.
    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setenv("VCFCLICK_BACKEND", "duckdb")
    monkeypatch.setenv("VCFCLICK_DB_NAME", "webdb")
    return home


def test_meta_lists_tables(duckdb_cohort):
    m = client.get("/api/meta").json()
    assert m["db"] == "webdb"
    names = {t["name"] for t in m["tables"]}
    assert {"variants", "genotypes", "samples"} <= names
    # columns come from the locked Arrow schemas
    variants = next(t for t in m["tables"] if t["name"] == "variants")
    assert "chrom" in variants["columns"] and "pos" in variants["columns"]


def test_meta_lists_live_columns_of_an_older_database(duckdb_cohort):
    """A database from before the called-count columns is not upgraded by
    the read-only web UI, so /api/meta must not advertise them."""
    from storage import get_session

    get_session("webdb").query("ALTER TABLE variants DROP COLUMN n_called", "CSV")
    m = client.get("/api/meta").json()
    variants = next(t for t in m["tables"] if t["name"] == "variants")
    assert "n_called" not in variants["columns"]
    assert "an_called" in variants["columns"] and "chrom" in variants["columns"]


def test_meta_without_a_pedigree_has_no_probands(duckdb_cohort):
    m = client.get("/api/meta").json()
    assert m["probands"] == [] and m["families"] == []


def test_meta_of_a_database_with_no_pedigree_table(trio_web_store):
    """An older database has no `pedigree` table at all: the picker is empty
    and the schema list leaves the table out, instead of /api/meta failing."""
    trio_web_store(FIX / "trio.vcf.gz")
    _query("DROP TABLE pedigree")
    m = client.get("/api/meta").json()
    assert m["probands"] == [] and m["families"] == []
    assert "pedigree" not in {t["name"] for t in m["tables"]}
    # /api/trio says why, in the words `db trio` uses
    d = client.get("/api/trio", params={"proband": "CHILD"}).json()
    assert "no pedigree loaded" in d["error"]


def _query(sql: str) -> None:
    from storage import get_session

    get_session().query(sql, "CSV")


def test_meta_probands_follow_the_proband_rule_and_families_are_served(
    trio_web_store,
):
    """Several families and generations: `probands` is the flat list by the
    one rule `db trio` and `db families` use; `families` is the structure."""
    trio_web_store(FIX / "related_ext.vcf", ped=FIX / "related_ext.ped")
    m = client.get("/api/meta").json()
    # C2, UF are unaffected, F and M have children: none is offered
    assert m["probands"] == sorted(["C1", "C2T", "H1", "H2", "K1", "K2", "XB"])
    assert [f["family_id"] for f in m["families"]] == ["famA", "famB"]
    fam_a = m["families"][0]
    assert list(fam_a) == ["family_id", "probands", "trios"]
    assert fam_a["probands"] == ["C1", "C2T", "H1", "H2"]
    trios = {t["child"]: t for t in fam_a["trios"]}
    assert list(trios["C1"]) == [
        "child", "father", "mother", "kind", "affected", "siblings",
    ]  # fmt: skip
    assert trios["C1"]["affected"] == "affected" and trios["C1"]["kind"] == "trio"
    assert {s["sample"]: s["kind"] for s in trios["C1"]["siblings"]} == {
        "C2": "full",
        "C2T": "full",
        "H1": "half_paternal",
        "H2": "half_paternal",
    }
    assert trios["C2"]["affected"] == "unaffected"  # a trio, just not a proband


def test_meta_reads_a_pedigree_the_loader_would_refuse(trio_web_store):
    trio_web_store(FIX / "related_ext.vcf", ped=FIX / "related_ext.ped")
    _query("DELETE FROM pedigree WHERE sample_id = 'PGF'")
    _query(
        "INSERT INTO pedigree (ingest_id, sample_id, family_id, father_id, "
        "mother_id, sex, affected) VALUES ('i1', 'PGF', 'famA', 'F', '0', "
        "'male', NULL)"  # PGF is F's father and F is PGF's: a cycle, and a duo
    )
    m = client.get("/api/meta").json()
    assert m["probands"] == ["C1", "C2T", "H1", "H2", "K1", "K2", "XB"]
    kinds = {t["child"]: t["kind"] for t in m["families"][0]["trios"]}
    assert kinds["PGF"] == "duo"  # listed, but not offered as a proband
    assert "PGF" not in m["probands"]


def test_meta_with_several_ingestions_falls_back_to_the_flat_list(
    trio_web_store, tmp_path
):
    trio_web_store(FIX / "related_ext.vcf", ped=FIX / "related_ext.ped")
    name = os.environ["VCFCLICK_DB_NAME"]
    subprocess.run(
        [VCFCLICK_BIN, "db", "ingest", name, str(FIX / "trio.vcf.gz"),
         "--ingest-id", "i2", "--serial"],
        env=os.environ.copy(), check=True, capture_output=True,
    )  # fmt: skip
    m = client.get("/api/meta").json()
    assert m["families"] == []
    # the older rule: every individual with two declared parents
    assert {"C1", "C2", "F", "M", "K1"} <= set(m["probands"])


def test_query_runs_select(duckdb_cohort):
    d = client.post(
        "/api/query", json={"sql": "SELECT count(*) AS n FROM variants"}
    ).json()
    assert "error" not in d, d
    assert d["columns"] == ["n"]
    assert int(d["rows"][0][0]) >= 1


def test_unexpected_errors_are_logged_not_returned(monkeypatch, caplog):
    """Raw exception text stays in the server log; the browser gets a
    generic message (and the generated SQL, for /api/nl)."""
    import vcfclick_web.app as webapp
    import vcfclick_web.llm as llm

    def boom(sql):
        raise RuntimeError("/secret/path/internal detail")

    monkeypatch.setattr(webapp, "_run_sql", boom)
    client = TestClient(app)

    out = client.post("/api/query", json={"sql": "SELECT 1"}).json()
    assert "internal detail" not in out["error"]
    assert "query execution failed" in out["error"]

    monkeypatch.setattr(llm, "generate_sql", lambda *a, **k: "SELECT 1")
    out = client.post(
        "/api/nl",
        json={"question": "how many?", "provider": "gemini", "key": "k", "model": ""},
    ).json()
    assert "internal detail" not in out["error"]
    assert out["sql"] == "SELECT 1"
    assert "internal detail" in caplog.text


# ───────────────────────── /api/trio on a family ─────────────────────────


@pytest.fixture
def trio_web_store(tmp_path, monkeypatch):
    """`make(vcf, keep_reference=True)` builds a one-ingestion DuckDB trio
    (pedigree loaded) the in-process app then reads.

    The storage layer caches one session per database NAME, not per path, so
    every store gets a name of its own and its session is dropped afterwards;
    otherwise a later test would read the first test's data."""
    import uuid

    import storage.db as sdb

    names: list[str] = []

    def make(vcf, *, keep_reference=True, ped=None, keep_samples=None) -> str:
        name = f"triodb_{uuid.uuid4().hex[:8]}"
        names.append(name)
        env = os.environ.copy()
        env["VCFCLICK_HOME"] = str(tmp_path / "triohome")
        env["VCFCLICK_BACKEND"] = "duckdb"
        env["VCFCLICK_ANNOTATIONS_DB"] = str(tmp_path / "ann.duckdb")

        def run(*args):
            r = subprocess.run(
                [VCFCLICK_BIN, *args], env=env, capture_output=True, text=True
            )
            assert r.returncode == 0, f"{' '.join(args)} failed:\n{r.stderr}"

        run("db", "create", name)
        ingest = ["db", "ingest", name, str(vcf), "--ingest-id", "i1", "--serial"]
        if keep_reference:
            ingest.append("--keep-reference")
        if keep_samples:
            ingest += ["--keep-reference-samples", keep_samples]
        run(*ingest)
        run("db", "ped", name, str(ped or FIX / "trio.ped"))
        for key, value in env.items():
            if key.startswith("VCFCLICK_"):
                monkeypatch.setenv(key, value)
        monkeypatch.setenv("VCFCLICK_DB_NAME", name)
        return name

    yield make
    for name in names:
        session = sdb._sessions.pop(f"duckdb::{name}", None)
        if hasattr(session, "close"):
            session.close()


def _seed_gene(tmp_path, monkeypatch):
    """GENEX over chr1:1-100000 in the (per-test) annotation store."""
    from annotations.db import get_connection

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    conn = get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES "
        "('GENEX', 'chr1', 1, 100000, '+', 'id', 'protein_coding')"
    )
    conn.close()


def test_trio_endpoint_serves_every_category(tmp_path, monkeypatch, trio_web_store):
    from cli.trio_analysis import CATEGORIES

    trio_web_store(FIX / "trio.vcf.gz")
    _seed_gene(tmp_path, monkeypatch)
    out = {}
    for category in CATEGORIES:
        d = client.get(
            "/api/trio",
            params={"proband": "CHILD", "category": category, "max_af": 0.3},
        ).json()
        assert "error" not in d, (category, d)
        assert d["father"] == "FATHER" and d["mother"] == "MOTHER"
        # five sites are too few for the cohort-AF probe to judge
        assert d["af_gate"] == "unavailable"
        assert d["row_count"] == len(d["rows"])
        out[category] = d
    # the original three: one row per variant, same columns as before
    assert out["denovo"]["columns"] == [
        "chrom", "pos", "ref", "alt", "proband_gt", "father_gt", "mother_gt", "af",
    ]  # fmt: skip
    assert [r[1] for r in out["denovo"]["rows"]] == [100]
    assert [r[1] for r in out["recessive"]["rows"]] == [200]
    assert [r[1] for r in out["dominant"]["rows"]] == [300, 400]
    # comphet: GENEX has a paternal (300) and a maternal (400) het
    comphet = out["comphet"]
    assert comphet["columns"] == ["gene", "origin", "chrom", "pos", "ref", "alt", "af"]
    assert [(r[0], r[1], r[3]) for r in comphet["rows"]] == [
        ("GENEX", "paternal", 300),
        ("GENEX", "maternal", 400),
    ]
    assert comphet["genes"] == 1
    assert "note" not in comphet and "note" not in out["denovo"]


def test_trio_endpoint_comphet_says_when_no_genes_are_loaded(
    trio_web_store,
):
    trio_web_store(FIX / "trio.vcf.gz")
    d = client.get(
        "/api/trio",
        params={"proband": "CHILD", "category": "comphet", "max_af": 0.3},
    ).json()
    assert d["rows"] == [] and "No gene annotations" in d["note"]


def test_trio_endpoint_keep_reference_note_follows_the_model(trio_web_store):
    """de novo / dominant / comphet need stored hom-ref rows; recessive
    does not and gets no note."""
    trio_web_store(FIX / "trio.vcf.gz", keep_reference=False)
    for category, noted in (
        ("denovo", True),
        ("dominant", True),
        ("comphet", True),
        ("recessive", False),
    ):
        d = client.get(
            "/api/trio",
            params={"proband": "CHILD", "category": category, "max_af": 0.3},
        ).json()
        assert "error" not in d, (category, d)
        assert ("--keep-reference" in d.get("note", "")) is noted, category


def test_trio_endpoint_note_is_per_trio_in_a_mixed_store(trio_web_store, tmp_path):
    """Only the trio whose parents have stored 0/0 rows runs de novo."""
    from tests.fixtures._vcfgen import Site, write_vcf

    samples = ["AC", "AF", "AM", "BC", "BF", "BM"]
    ref, het = "0/0:30,0:99:30", "0/1:15,15:99:30"

    def site(pos, **g):
        return Site(
            "chr1", pos, "A", "G", tuple(g.get(s, ref) for s in samples),
            fmt="GT:AD:GQ:DP",
        )  # fmt: skip

    vcf = write_vcf(
        tmp_path / "two.vcf", samples, [site(100, AC=het), site(200, BC=het)]
    )
    ped = tmp_path / "two.ped"
    ped.write_text(
        "FA\tAC\tAF\tAM\t1\t2\nFA\tAF\t0\t0\t1\t1\nFA\tAM\t0\t0\t2\t1\n"
        "FB\tBC\tBF\tBM\t1\t2\nFB\tBF\t0\t0\t1\t1\nFB\tBM\t0\t0\t2\t1\n"
    )
    trio_web_store(vcf, keep_reference=False, ped=ped, keep_samples="AC,AF,AM")
    kept = client.get(
        "/api/trio", params={"proband": "AC", "category": "denovo"}
    ).json()
    assert "error" not in kept and "note" not in kept
    assert [r[1] for r in kept["rows"]] == [100]
    unkept = client.get(
        "/api/trio", params={"proband": "BC", "category": "denovo"}
    ).json()
    assert "BF" in unkept["note"] and "BM" in unkept["note"]
    assert "--keep-reference-samples" in unkept["note"]


def test_trio_endpoint_skips_a_cohort_derived_af_gate_unless_asked(
    tmp_path, trio_web_store
):
    """A callset-AF trio (every private het has AF 1/6 or 1/3): with no
    max_af the gate is skipped with a note, an explicit max_af is honoured
    exactly as `db trio --max-af` does."""
    from tests.fixtures._vcfgen import TRIO_SAMPLES, trio_sites, write_vcf

    vcf = write_vcf(tmp_path / "cohort.vcf", TRIO_SAMPLES, trio_sites(30, af="cohort"))
    trio_web_store(vcf)

    auto = client.get("/api/trio", params={"proband": "CHILD"}).json()
    assert auto["af_gate"] == "skipped_cohort_derived"
    assert auto["row_count"] == 15  # every de novo site survives
    assert "own allele frequency" in auto["note"] and "skipped" in auto["note"]

    asked = client.get("/api/trio", params={"proband": "CHILD", "max_af": 0.01}).json()
    assert asked["af_gate"] == "cohort_derived_suspected"
    assert asked["row_count"] == 0  # the gate ran, as asked
    assert "applied as requested" in asked["note"]

    # the page leaves max AF blank by default and sends a gate only when the
    # user filled it in (an untouched input is the preset's or the default)
    from vcfclick_web.page import INDEX_HTML

    assert 'id="t-af" type="number" step="0.01" placeholder' in INDEX_HTML
    assert "'t-af':'max_af'" in INDEX_HTML
    assert "if(touched.has(id) && $(id).value !== '') q[key]" in INDEX_HTML


def test_trio_endpoint_serves_xlinked_and_guards_the_classic_models(trio_web_store):
    """The X fixture: the X-linked model in the same envelope, with mode and
    pattern columns and the proband's sex; the classic models carry the X
    guard exactly as `db trio` does (tests/test_xlinked.py has the numbers)."""
    trio_web_store(FIX / "xlinked.vcf", ped=FIX / "xlinked.ped")

    def get(proband: str, category: str) -> dict:
        params = {"proband": proband, "category": category}
        return client.get("/api/trio", params=params).json()

    d = get("XSON", "xlinked")
    assert "error" not in d, d
    assert d["columns"][-2:] == ["mode", "pattern"]
    assert d["row_count"] == 29 and d["proband_sex"] == "male"
    assert {r[8] for r in d["rows"]} == {"recessive", "denovo"}
    assert (d["father"], d["mother"]) == ("XDAD", "XMUM")
    counts = {
        c: get("XSON", c)["row_count"] for c in ("denovo", "recessive", "dominant")
    }
    assert counts == {"denovo": 6, "recessive": 3, "dominant": 0}
    blocked = get("ZKID", "xlinked")
    assert blocked["rows"] == [] and "needs proband sex" in blocked["note"]
    assert "unknown category" in get("XSON", "ylinked")["error"]


# ───────────────────── /api/segregate on a sibship ─────────────────────


def test_meta_lists_the_sibships(trio_web_store):
    trio_web_store(FIX / "segregation.vcf", ped=FIX / "segregation.ped")
    m = client.get("/api/meta").json()
    assert m["sibships"] == [
        {
            "family_id": "fam1",
            "father": "FA",
            "mother": "MO",
            "children": [
                {"sample": "S1", "affected": "affected"},
                {"sample": "S2", "affected": "affected"},
                {"sample": "S3", "affected": "unaffected"},
                {"sample": "S4", "affected": "unaffected"},
                {"sample": "S5", "affected": None},
            ],
        }
    ]
    # the existing keys are untouched
    assert m["probands"] == ["S1", "S2", "S5"]


def test_meta_sibships_empty_without_a_pedigree(duckdb_cohort):
    assert client.get("/api/meta").json()["sibships"] == []


def test_segregate_returns_the_cli_document_and_a_table(trio_web_store):
    trio_web_store(FIX / "segregation.vcf", ped=FIX / "segregation.ped")
    d = client.get("/api/segregate", params={"category": "dominant"}).json()
    assert "error" not in d, d
    fam = d["families"][0]  # no selector: the `families` list, as the CLI
    assert fam["family"]["family_id"] == "fam1"
    assert fam["models"]["dominant"]["count"] == 6
    assert set(fam["models"]) == {"dominant"}
    # the envelope the page renders
    assert d["columns"][:8] == [
        "family",
        "model",
        "chrom",
        "pos",
        "ref",
        "alt",
        "af",
        "status",
    ]
    assert d["columns"][8:] == ["S1", "S2", "S3", "S4", "S5"]
    assert d["row_count"] == 6 and d["rows"][0][:3] == ["fam1", "dominant", "chr1"]
    assert d["rows"][0][8:] == ["0/1", "0/1", "0/0", "0/0", "0/1"]


def test_segregate_table_covers_every_sibship():
    from vcfclick_web.app import _segregation_envelope

    def fam(fid, kids):
        cand = {
            "chrom": "chr1",
            "pos": 1,
            "ref": "A",
            "alt": "G",
            "af": None,
            "status": "consistent",
            "calls": [{"state": "het", "gt": 1} for _ in kids],
        }
        return {
            "family": {"family_id": fid, "children": [{"sample": k} for k in kids]},
            "models": {"dominant": {"candidates": [cand]}},
        }

    env = _segregation_envelope(
        {"families": [fam("A", ["a1", "a2"]), fam("B", ["b1", "b2", "b3"])]}
    )
    assert env["row_count"] == 2
    assert [r[0] for r in env["rows"]] == ["A", "B"]
    assert all(len(r) == len(env["columns"]) for r in env["rows"])


def test_segregate_refuses_an_empty_allele_balance_band(trio_web_store):
    trio_web_store(FIX / "segregation.vcf", ped=FIX / "segregation.ped")
    d = client.get("/api/segregate", params={"min_ab": 0.8, "max_ab": 0.2}).json()
    assert "min_ab (0.8) is above max_ab (0.2)" in d["error"]


def test_segregate_caps_the_limit_and_says_so(trio_web_store):
    trio_web_store(FIX / "segregation.vcf", ped=FIX / "segregation.ped")
    d = client.get("/api/segregate", params={"limit": 10**7}).json()
    assert d["families"][0]["options"]["limit"] == 10000
    assert any("limit was lowered to 10000" in n for n in d["families"][0]["notes"])


def test_segregate_with_a_selector_is_one_document(trio_web_store):
    trio_web_store(FIX / "segregation.vcf", ped=FIX / "segregation.ped")
    d = client.get(
        "/api/segregate",
        params={"family": "fam1", "category": "recessive", "allow_unresolved": True},
    ).json()
    assert "families" not in d and d["family"]["father"] == "FA"
    assert d["models"]["recessive"]["count"] == 6  # 3 consistent + 3 compatible


def test_segregate_says_why_it_refuses(trio_web_store):
    trio_web_store(FIX / "segregation.vcf", ped=FIX / "segregation.ped")
    d = client.get("/api/segregate", params={"family": "nope"}).json()
    assert "no sibship matches" in d["error"]
    d = client.get("/api/segregate", params={"category": "mosaic"}).json()
    assert "unknown category" in d["error"]
    d = client.get(
        "/api/segregate", params={"category": "xlinked", "family": "fam1"}
    ).json()
    assert "error" not in d and list(d["models"]) == ["xlinked"]
    d = client.get("/api/segregate", params={"absent": "maybe"}).json()
    assert "absent must be" in d["error"]


def test_segregate_on_a_database_without_a_pedigree_table(trio_web_store):
    trio_web_store(FIX / "trio.vcf.gz")
    _query("DROP TABLE pedigree")
    d = client.get("/api/segregate").json()
    assert "no pedigree loaded" in d["error"]


def test_trio_endpoint_serves_the_mosaic_model(trio_web_store):
    """category=mosaic lists the 13 planted mosaics of tests/fixtures/mosaic.vcf
    with their read-count columns, as `db trio --category mosaic` does."""
    import json

    trio_web_store(FIX / "mosaic.vcf", ped=FIX / "mosaic.ped")
    truth = json.loads((FIX / "mosaic_truth.json").read_text())
    want = sorted(t["pos"] for t in truth.values() if t["mosaic"])
    d = client.get("/api/trio", params={"proband": "PRO", "category": "mosaic"}).json()
    assert "error" not in d, d
    assert sorted(r[1] for r in d["rows"]) == want and d["row_count"] == 13
    cols = d["columns"]
    for col in ("ab", "alt_reads", "depth", "proband_gq", "pl_ref"):
        assert col in cols, col
    row = next(r for r in d["rows"] if r[1] == 20_000_100)
    assert (row[cols.index("alt_reads")], row[cols.index("depth")]) == (12, 100)
    assert "false positives" in d["note"]
    typo = client.get("/api/trio", params={"proband": "PRO", "category": "mosiac"})
    assert typo.json() == {"error": "unknown category 'mosiac'"}


def test_a_preset_s_mosaic_gate_reaches_the_web_mosaic_model(trio_web_store):
    """The mosaic keys are applied by hand (NON_GATE_KEYS): a user preset's
    mosaic_min_alt 4 admits N04 (4 alt reads) on /api/trio."""
    import json

    trio_web_store(FIX / "mosaic.vcf", ped=FIX / "mosaic.ped")
    subprocess.run(
        [VCFCLICK_BIN, "preset", "save", "m4", "--from-preset", "mosaic-screen",
         "--mosaic-min-alt", "4"],
        env=dict(os.environ), capture_output=True, text=True, check=True,
    )  # fmt: skip
    truth = json.loads((FIX / "mosaic_truth.json").read_text())
    n04 = truth["N04"]["pos"]
    base = client.get("/api/trio", params={"proband": "PRO", "preset": "mosaic-screen"})
    assert n04 not in [r[1] for r in base.json()["rows"]]
    d = client.get("/api/trio", params={"proband": "PRO", "preset": "m4"}).json()
    assert "error" not in d, d
    assert n04 in [r[1] for r in d["rows"]] and d["row_count"] == 14


def test_a_preset_s_mosaic_chrx_reaches_the_web_mosaic_model(trio_web_store, tmp_path):
    """mosaic_chrx in a user preset makes /api/trio read chrX: the female
    proband's NPX mosaic (tests/test_trio_mosaic_chrx.py, N1) is listed."""
    from tests.test_trio_mosaic_chrx import PED, vcf_text

    vcf, ped = tmp_path / "chrx.vcf", tmp_path / "chrx.ped"
    vcf.write_text(vcf_text())
    ped.write_text(PED)
    trio_web_store(vcf, ped=ped)
    subprocess.run(
        [VCFCLICK_BIN, "preset", "save", "mx", "--from-preset", "mosaic-screen",
         "--mosaic-chrx"],
        env=dict(os.environ), capture_output=True, text=True, check=True,
    )  # fmt: skip
    base = client.get("/api/trio", params={"proband": "DAU", "preset": "mosaic-screen"})
    assert [r[0] for r in base.json()["rows"]] == ["chr2"]
    d = client.get("/api/trio", params={"proband": "DAU", "preset": "mx"}).json()
    assert "error" not in d, d
    assert [(r[0], r[1]) for r in d["rows"]] == [
        ("chr2", 1_000_000),
        ("chrX", 30_000_000),
    ]
    assert "chrX" in d["sql"]


def test_segregate_refuses_the_mosaic_screen_preset(trio_web_store):
    """db segregate has no mosaic model: its route says so, no traceback."""
    trio_web_store(FIX / "mosaic.vcf", ped=FIX / "mosaic.ped")
    d = client.get("/api/segregate", params={"preset": "mosaic-screen"}).json()
    assert d == {
        "error": "unknown category 'mosaic'; choose from denovo, recessive, "
        "dominant, comphet, xlinked, all"
    }


# ───────────────────── read-backed phase: /api/trio, /api/rank ─────────────────────


def _phase_store(trio_web_store, tmp_path, monkeypatch, **kw) -> str:
    """tests/fixtures/phase_family.vcf (the planted compound-het cases of
    `db trio --phase`) as a DuckDB trio, each case's gene seeded."""
    import json

    from annotations.db import get_connection

    name = trio_web_store(FIX / "phase_family.vcf", ped=FIX / "phase_family.ped", **kw)
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    conn = get_connection()
    for v in json.loads((FIX / "phase_expected.json").read_text()).values():
        conn.execute(
            "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
            [v["gene"], v["chrom"], v["start"], v["end"]],
        )
    conn.close()
    return name


def test_trio_endpoint_comphet_carries_the_phase_verdicts(
    tmp_path, monkeypatch, trio_web_store
):
    _phase_store(trio_web_store, tmp_path, monkeypatch)
    q = {"proband": "P1", "category": "comphet"}
    d = client.get("/api/trio", params=q).json()
    assert "error" not in d, d
    assert d["phase"]["mode"] == "auto" and d["phase"]["available"] is True
    by = {}
    for p in d["pairs"]:
        by.setdefault(p["gene"], p)  # each gene's best pair first
    assert [by["T04"][k] for k in ("relation", "confidence", "basis")] == [
        "trans",
        "probable",
        "phase_read_backed",
    ]
    assert by["T08"]["flags"]["conflict"] is True
    assert by["T08"]["flags"]["conflict_with"] == "read_backed_phase"
    assert set(d["count_by_confidence"]) == {
        "confirmed",
        "probable",
        "possible",
        "conflict",
    }
    # phase=off: the transmission-only rows, no phase keys
    off = client.get("/api/trio", params={**q, "phase": "off"}).json()
    assert "pairs" not in off and "phase" not in off
    assert off["rows"] == d["rows"]
    bad = client.get("/api/trio", params={**q, "phase": "on"}).json()
    assert set(bad) == {"error"} and "phase" in bad["error"]
    bad = client.get("/api/trio", params={**q, "min_phase_pq": -1}).json()
    assert set(bad) == {"error"} and "between" in bad["error"]


def test_trio_endpoint_without_phase_data_keeps_its_shape(
    tmp_path, monkeypatch, trio_web_store
):
    trio_web_store(FIX / "trio.vcf.gz")
    _seed_gene(tmp_path, monkeypatch)
    d = client.get(
        "/api/trio", params={"proband": "CHILD", "category": "comphet", "max_af": 0.3}
    ).json()
    assert "pairs" not in d and "phase" not in d


def test_rank_endpoint_is_the_cli_json_with_the_phase_column(
    tmp_path, monkeypatch, trio_web_store
):
    import json

    name = _phase_store(trio_web_store, tmp_path, monkeypatch)
    body = {"proband": "P1", "mode": "discovery", "limit": 1000}
    # the CLI first: the app's cached DuckDB session then holds the file
    r = subprocess.run(
        [VCFCLICK_BIN, "db", "rank", name, "--proband", "P1", "--mode",
         "discovery", "--limit", "1000", "--format", "json"],
        env=dict(os.environ), capture_output=True, text=True,
    )  # fmt: skip
    assert r.returncode == 0, r.stderr
    want = json.loads(r.stdout)
    d = client.post("/api/rank", json=body).json()
    assert "error" not in d, d

    def rows(doc):
        return [
            (c["gene"], c["model"], c["score"], c.get("phase"))
            for c in doc["candidates"]
        ]

    assert rows(d) == rows(want)
    assert d["phase"] == want["phase"]
    pair = next(c for c in d["candidates"] if c["gene"] == "T04")
    assert pair["model"] == "comphet" and pair["phase"]["relation"] == "trans"
    off = client.post("/api/rank", json={**body, "phase": "off"}).json()
    assert "phase" not in off and not any("phase" in c for c in off["candidates"])


@pytest.mark.parametrize(
    "body, word",
    [
        ({"hpo": ["@/etc/hosts"]}, "@FILE"),
        ({"hpo_exclude": ["@terms.txt"]}, "@FILE"),
        ({"preset": "/tmp/p.json"}, "preset"),
        ({"phase": "on"}, "phase"),
        ({"close_bp": -5}, "between"),
        ({"max_gene_variants": 201}, "at most 200"),
        ({"hpo": ["HP:0001250"] * 501}, "at most 500"),
        ({"hpo_exclude": ["HP:0001250"] * 501}, "at most 500"),
    ],
)
def test_rank_endpoint_checks_its_input_before_reading(body, word):
    d = client.post("/api/rank", json={"proband": "P1", **body}).json()
    assert set(d) == {"error"} and word in d["error"], d


def test_trio_endpoint_caps_the_gene_variants_of_a_remote_call():
    q = {"proband": "P1", "category": "comphet", "max_gene_variants": 1000}
    d = client.get("/api/trio", params=q).json()
    assert set(d) == {"error"} and "at most 200" in d["error"], d


def test_index_has_the_rank_view_and_the_phase_menus():
    html = client.get("/").text
    assert "/api/rank" in html and 'id="r-phase"' in html and 'id="t-phase"' in html
    assert "<option>read-backed</option>" in html
