"""`vcfclick db optimize`: merges chDB parts, keeps every row, CHECKPOINTs
DuckDB, and refuses while an ingest holds a lock.

Everything runs through the CLI in subprocesses (`run_cli`): no chDB
session is opened in the pytest process.
"""

from __future__ import annotations

import fcntl
import json
import os
import shutil
import subprocess

import pytest

from tests.conftest import CLI_TIMEOUT_S, REPO, run_cli

BACKENDS = ("chdb", "duckdb")

# The DuckDB CI job skips chDB work (see conftest.pytest_collection_modifyitems).
chdb_only = pytest.mark.skipif(
    os.environ.get("VCFCLICK_BACKEND") == "duckdb",
    reason="chDB test skipped under VCFCLICK_BACKEND=duckdb",
)

GENOTYPES_SQL = (
    "SELECT ingest_id, chrom, pos, ref, alt, sample_id, gt "
    "FROM genotypes ORDER BY ingest_id, chrom, pos, ref, alt, sample_id"
)
VARIANTS_SQL = (
    "SELECT ingest_id, chrom, pos, ref, alt, n_called "
    "FROM variants ORDER BY ingest_id, chrom, pos, ref, alt"
)


def _store(home, backend, vcf, ingests=("a", "b", "c")):
    """A DB with one ingest per id: on chDB, one part per ingest per table."""
    run_cli(home, backend, "db", "create", "c1")
    for ingest_id in ingests:
        run_cli(home, backend, "db", "ingest", "c1", str(vcf), "--ingest-id", ingest_id)


def _csv(home, backend, sql):
    return run_cli(home, backend, "db", "query", "c1", sql, "--format", "CSV").stdout


def _optimize_json(home, backend, *args, wait="0"):
    r = run_cli(
        home,
        backend,
        "db",
        "optimize",
        "c1",
        "--format",
        "json",
        "--cleanup-wait",
        wait,
        *args,
    )
    return json.loads(r.stdout)


@pytest.mark.parametrize("backend", BACKENDS)
def test_optimize_keeps_rows_and_results(vcfclick_home, tiny_vcf, backend):
    _store(vcfclick_home, backend, tiny_vcf)
    before = [_csv(vcfclick_home, backend, q) for q in (GENOTYPES_SQL, VARIANTS_SQL)]

    doc = _optimize_json(vcfclick_home, backend)

    assert set(doc) == {
        "db",
        "backend",
        "tables",
        "seconds",
        "outdated_parts",
        "cleanup_seconds",
        "note",
        "warnings",
    }
    assert doc["db"] == "c1" and doc["backend"] == backend
    assert doc["warnings"] == []
    by_table = {t["table"]: t for t in doc["tables"]}
    assert {"genotypes", "variants", "samples", "ingestions"} <= set(by_table)
    for row in doc["tables"]:
        assert set(row) == {
            "table",
            "parts_before",
            "parts_after",
            "partitions",
            "rows_before",
            "rows_after",
            "merged",
            "merge_wait_seconds",
            "seconds",
        }
        assert row["rows_before"] == row["rows_after"]
    assert by_table["genotypes"]["rows_after"] == 30
    assert by_table["variants"]["rows_after"] == 15

    after = [_csv(vcfclick_home, backend, q) for q in (GENOTYPES_SQL, VARIANTS_SQL)]
    assert after == before


@chdb_only
def test_optimize_chdb_merges_to_one_part_per_partition(vcfclick_home, tiny_vcf):
    _store(vcfclick_home, "chdb", tiny_vcf)

    doc = _optimize_json(vcfclick_home, "chdb")

    assert doc["note"] is None
    by_table = {t["table"]: t for t in doc["tables"]}
    for name in ("genotypes", "variants", "samples", "ingestions"):
        row = by_table[name]
        assert row["parts_before"] >= 3, row
        assert row["partitions"] == 1, row
        assert row["parts_after"] == 1, row
        assert row["merged"] is True, row
    # An empty table has no parts and is not rewritten.
    assert by_table["pedigree"]["parts_before"] == 0
    assert by_table["pedigree"]["merged"] is False

    # A second run finds nothing to merge.
    again = {t["table"]: t for t in _optimize_json(vcfclick_home, "chdb")["tables"]}
    assert again["genotypes"]["parts_before"] == 1
    assert again["genotypes"]["merged"] is False


@chdb_only
def test_optimize_chdb_table_option_limits_the_merge(vcfclick_home, tiny_vcf):
    _store(vcfclick_home, "chdb", tiny_vcf)

    doc = _optimize_json(vcfclick_home, "chdb", "--table", "genotypes")

    assert [t["table"] for t in doc["tables"]] == ["genotypes"]
    assert doc["tables"][0]["parts_after"] == 1
    # variants was not touched: still one part per ingest.
    rest = _optimize_json(
        vcfclick_home, "chdb", "--table", "variants", "--table", "samples"
    )
    assert sorted(t["table"] for t in rest["tables"]) == ["samples", "variants"]
    assert all(t["parts_before"] >= 3 for t in rest["tables"])


def test_optimize_duckdb_checkpoints_and_reports_nothing_to_merge(
    vcfclick_home, tiny_vcf
):
    _store(vcfclick_home, "duckdb", tiny_vcf)

    doc = _optimize_json(vcfclick_home, "duckdb")

    assert "CHECKPOINT" in doc["note"] and "nothing to merge" in doc["note"]
    for row in doc["tables"]:
        assert row["parts_before"] is None and row["parts_after"] is None
        assert row["partitions"] is None
        assert row["merged"] is False


@pytest.mark.parametrize("backend", BACKENDS)
def test_optimize_table_format(vcfclick_home, tiny_vcf, backend):
    _store(vcfclick_home, backend, tiny_vcf, ingests=("a",))

    out = run_cli(
        vcfclick_home, backend, "db", "optimize", "c1", "--cleanup-wait", "0"
    ).stdout

    assert out.splitlines()[0].split()[:3] == ["TABLE", "PARTS", "BEFORE"]
    assert any(line.startswith("genotypes ") for line in out.splitlines())
    assert "total" in out
    if backend == "duckdb":
        assert "note: DuckDB stores no parts" in out


@pytest.mark.parametrize("backend", BACKENDS)
def test_optimize_unknown_table_is_refused(vcfclick_home, tiny_vcf, backend):
    _store(vcfclick_home, backend, tiny_vcf, ingests=("a",))

    r = run_cli(
        vcfclick_home, backend, "db", "optimize", "c1", "--table", "nope", ok=False
    )

    assert "no such table" in r.stderr and "nope" in r.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_optimize_refused_while_ingest_lock_held(vcfclick_home, tiny_vcf, backend):
    _store(vcfclick_home, backend, tiny_vcf, ingests=("a",))
    lock = vcfclick_home / "dbs" / "c1" / "locks" / "busy.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(lock, os.O_RDWR | os.O_CREAT, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        r = run_cli(vcfclick_home, backend, "db", "optimize", "c1", ok=False)
    finally:
        fcntl.flock(fd, fcntl.LOCK_UN)
        os.close(fd)

    assert "an ingest is running" in r.stderr and "busy" in r.stderr
    # Once the lock is released the command runs.
    run_cli(vcfclick_home, backend, "db", "optimize", "c1", "--cleanup-wait", "0")


@chdb_only
def test_optimize_chdb_waits_for_merged_parts_to_leave_disk(
    vcfclick_home, tiny_vcf, tmp_path
):
    """chDB deletes replaced parts from a background thread 30 to 40 s
    after a process opens the database; the command waits for that in a
    child process. Run from a directory holding planted `storage` and
    `json` modules: the child must import neither."""
    _store(vcfclick_home, "chdb", tiny_vcf)
    planted = tmp_path / "cwd"
    marker = tmp_path / "planted-module-ran"
    (planted / "storage").mkdir(parents=True)
    payload = f"open({str(marker)!r}, 'w').close()\n"
    (planted / "storage" / "__init__.py").write_text(payload)
    (planted / "json.py").write_text(payload)
    exe = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
    env = {
        **os.environ,
        "VCFCLICK_HOME": str(vcfclick_home),
        "VCFCLICK_BACKEND": "chdb",
    }
    env.pop("VCFCLICK_DB_NAME", None)

    r = subprocess.run(
        [exe, "db", "optimize", "c1", "--format", "json", "--cleanup-wait", "100"],
        cwd=planted,
        env=env,
        capture_output=True,
        text=True,
        timeout=CLI_TIMEOUT_S,
    )

    assert r.returncode == 0, r.stderr
    assert not marker.exists()
    doc = json.loads(r.stdout)
    assert doc["outdated_parts"] == 0
    assert 0 < doc["cleanup_seconds"] <= 100


def test_optimize_duckdb_has_no_outdated_parts(vcfclick_home, tiny_vcf):
    _store(vcfclick_home, "duckdb", tiny_vcf, ingests=("a",))
    doc = _optimize_json(vcfclick_home, "duckdb", wait="100")
    assert doc["outdated_parts"] is None and doc["cleanup_seconds"] == 0


def test_optimize_missing_db_is_refused(vcfclick_home):
    r = run_cli(vcfclick_home, "duckdb", "db", "optimize", "nope", ok=False)
    assert "does not exist" in r.stderr


@chdb_only
def test_optimize_chdb_reports_rows_collapsed_by_the_merge(vcfclick_home, tiny_vcf):
    """Rows sharing a sorting key in two parts collapse when merged; the
    command says how many, on stderr and in `warnings`."""
    _store(vcfclick_home, "chdb", tiny_vcf, ingests=("a",))
    run_cli(
        vcfclick_home,
        "chdb",
        "db",
        "query",
        "c1",
        "INSERT INTO samples SELECT * FROM samples",
    )

    r = run_cli(
        vcfclick_home,
        "chdb",
        "db",
        "optimize",
        "c1",
        "--table",
        "samples",
        "--format",
        "json",
        "--cleanup-wait",
        "0",
    )

    doc = json.loads(r.stdout)
    row = doc["tables"][0]
    assert (row["rows_before"], row["rows_after"]) == (6, 3)
    assert doc["warnings"] == [
        "samples: 3 rows collapsed by the ReplacingMergeTree merge (rows "
        "sharing a sorting key; the newest ingested_at was kept)"
    ]
    assert "warning: samples: 3 rows collapsed" in r.stderr


# `_merge_table` against a stand-in session: no chDB in the pytest process.
_BUSY_ERR = RuntimeError(
    "Code: 388. DB::Exception: Cannot OPTIMIZE table: Timeout (120000 ms) "
    "while waiting for already running merges before running OPTIMIZE with "
    "FINAL. (CANNOT_ASSIGN_OPTIMIZE)"
)
_DISK_ERR = RuntimeError(
    "Code: 388. DB::Exception: Cannot OPTIMIZE table: Insufficient available "
    "disk space. (CANNOT_ASSIGN_OPTIMIZE)"
)


class _Sess:
    def __init__(self, outcomes):
        self.outcomes = list(outcomes)
        self.calls = 0

    def query(self, sql):
        self.calls += 1
        out = self.outcomes.pop(0)
        if isinstance(out, Exception):
            raise out


def _patch_running(monkeypatch, counts):
    import cli.db_optimize as m

    seq = list(counts)
    monkeypatch.setattr(m, "_running_merges", lambda s, t: seq.pop(0) if seq else 0)
    return m


def test_merge_table_waits_for_running_merge_first(monkeypatch):
    m = _patch_running(monkeypatch, [1, 1, 1, 0])
    sess = _Sess([None])
    sleeps = []
    err, _ = m._merge_table(sess, "genotypes", "OPTIMIZE", 60, sleep=sleeps.append)
    assert err is None
    assert len(sleeps) == 3
    assert sess.calls == 1


def test_merge_table_retries_when_chdb_declines_for_a_running_merge(monkeypatch):
    m = _patch_running(monkeypatch, [])
    sess = _Sess([_BUSY_ERR, _BUSY_ERR, None])
    err, _ = m._merge_table(sess, "genotypes", "OPTIMIZE", 60, sleep=lambda s: None)
    assert err is None
    assert sess.calls == 3


def test_merge_table_returns_other_declines_without_retry(monkeypatch):
    m = _patch_running(monkeypatch, [])
    sess = _Sess([_DISK_ERR])
    err, _ = m._merge_table(sess, "genotypes", "OPTIMIZE", 60, sleep=lambda s: None)
    assert "Insufficient available disk space" in err
    assert sess.calls == 1


def test_merge_table_gives_up_after_the_wait_limit(monkeypatch):
    m = _patch_running(monkeypatch, [])
    sess = _Sess([_BUSY_ERR])
    err, _ = m._merge_table(sess, "genotypes", "OPTIMIZE", 0, sleep=lambda s: None)
    assert "already running merges" in err
    assert sess.calls == 1


def test_merge_table_raises_other_errors(monkeypatch):
    m = _patch_running(monkeypatch, [])
    sess = _Sess([RuntimeError("Code: 241. MEMORY_LIMIT_EXCEEDED")])
    with pytest.raises(RuntimeError, match="MEMORY_LIMIT_EXCEEDED"):
        m._merge_table(sess, "genotypes", "OPTIMIZE", 60, sleep=lambda s: None)


def test_merge_sql_throws_on_noop_and_merges_sql_is_quoted(monkeypatch):
    from storage.sql import merge_parts_sql, running_merges_sql

    monkeypatch.setenv("VCFCLICK_BACKEND", "chdb")
    assert merge_parts_sql("genotypes").endswith("optimize_throw_if_noop = 1")
    assert "table = 'genotypes'" in running_merges_sql("genotypes")
    with pytest.raises(ValueError):
        running_merges_sql("g'; DROP")
    monkeypatch.setenv("VCFCLICK_BACKEND", "duckdb")
    assert running_merges_sql("genotypes") is None
