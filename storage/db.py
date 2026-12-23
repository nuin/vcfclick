"""Embedded chDB storage with named-database multi-tenancy.

Storage model
─────────────
vcfclick keeps each cohort / study / VCF in its own small database. Every
named database is a self-contained chDB session directory under
`$VCFCLICK_HOME/dbs/<name>/`. Defaults:

    $VCFCLICK_HOME  →  ~/.vcfclick

This makes vcfclick easy to share, dump, sync, and discard at the unit a
researcher actually thinks about (a cohort), instead of forcing everything
into one mega-store.

Selecting the active database
─────────────────────────────
`get_session(name)` takes an explicit DB name. If `name` is None, the
session falls back to (in order):

  1. the VCFCLICK_DB_NAME env var (used by the CLI, ingest workers, and
     the MCP server so subprocess children inherit the same DB),
  2. the VCFCLICK_DB env var (legacy: explicit path to a chDB directory),
  3. `./.chdb` (legacy: the original single-DB layout, kept for
     backward compatibility).

The legacy paths exist because earlier versions of vcfclick had no notion
of multiple named databases. New code should pass `name` explicitly or
set VCFCLICK_DB_NAME.
"""

from __future__ import annotations

import contextlib
import importlib
import json
import logging
import os
import re
import shutil
import tempfile
import threading
from collections.abc import Iterable
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from storage.sql import bulk_insert_settings_sql as bulk_insert_settings_sql
from storage.sql import count_expr as count_expr
from storage.sql import delete_where_sql as delete_where_sql
from storage.sql import map_keys_from as map_keys_from
from storage.sql import parquet_file_expr as parquet_file_expr
from storage.sql import populated_expr as populated_expr
from storage.sql import session_lockdown_sql as session_lockdown_sql
from storage.sql import sql_quote_str as sql_quote_str
from storage.sql import typed_columns_sql as typed_columns_sql

log = logging.getLogger(__name__)


# `VCFCLICK_BACKEND` picks the variant store:
#   - "chdb"    → chDB (ClickHouse engine, requires the [chdb] extra)
#   - "duckdb"  → DuckDB (no extra needed; always available)
# If unset, auto-detect: prefer chdb (legacy default; existing user
# DBs are chdb-format) when the import succeeds; fall back to duckdb.
# A future major release may flip the default once duckdb is the
# common case via bioconda. Until then no user gets surprised by a
# silent backend change.
_VALID_BACKENDS = ("chdb", "duckdb")


def backend() -> str:
    """Return the active storage backend name."""
    raw = os.environ.get("VCFCLICK_BACKEND")
    if raw:
        b = raw.strip().lower()
        if b not in _VALID_BACKENDS:
            raise ValueError(
                f"VCFCLICK_BACKEND={raw!r} not recognised; "
                f"expected one of {_VALID_BACKENDS}"
            )
        return b
    # Auto-detect: chdb wins if importable (legacy default), else duckdb.
    try:
        import chdb  # noqa: F401

        return "chdb"
    except ImportError:
        return "duckdb"


# Paths are computed at every call rather than cached at import time.
# Tests (and any in-process flow that changes VCFCLICK_HOME after import)
# depend on this — module-level caching was a footgun: a test that
# monkeypatched the env after `import storage` would still see the
# old path.
def _vcfclick_home() -> Path:
    return Path(os.environ.get("VCFCLICK_HOME", str(Path.home() / ".vcfclick")))


def _db_root() -> Path:
    return _vcfclick_home() / "dbs"


# Backward-compatible attribute access — code that imports
# `storage.VCFCLICK_HOME` / `storage.DB_ROOT` still works, but the
# value is recomputed on every attribute lookup via __getattr__ below.
LEGACY_DEFAULT_PATH = Path.cwd() / ".chdb"


def __getattr__(name: str):
    if name == "VCFCLICK_HOME":
        return _vcfclick_home()
    if name == "DB_ROOT":
        return _db_root()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


_TABLE_NAME_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_DB_NAME_RE = re.compile(r"^[a-zA-Z][a-zA-Z0-9_-]{0,62}$")

_sessions: dict[str, object] = {}
# Serialises the check-and-open in get_session and the one-time lockdown in
# get_readonly_session: `vcfclick web` calls both from a threadpool.
_sessions_lock = threading.RLock()


def _resolve_name(name: str | None) -> str | None:
    """Return the name to use, after checking the env-var fallback."""
    if name:
        return name
    return os.environ.get("VCFCLICK_DB_NAME") or None


def db_path(name: str | None = None) -> Path:
    """On-disk directory for a database (named or legacy)."""
    resolved = _resolve_name(name)
    if resolved is None:
        # Legacy fallbacks for pre-multi-DB layouts.
        if env := os.environ.get("VCFCLICK_DB"):
            return Path(env)
        return LEGACY_DEFAULT_PATH
    if not _DB_NAME_RE.match(resolved):
        raise ValueError(
            f"Unsafe DB name {resolved!r}; allowed: letter then letters, "
            "digits, underscores, or hyphens (max 63 chars)."
        )
    return _db_root() / resolved


class DatabaseBusy(RuntimeError):
    """Another process held the database file for longer than the lock wait."""


def _open_session(path: Path):
    """Open a backend-specific session at `path`."""
    if backend() == "duckdb":
        from storage._duckdb import DuckDBSession

        return DuckDBSession(path)
    from storage._chdb import open_session as _open_chdb

    return _open_chdb(path)


def get_session(name: str | None = None):
    """Open (and cache) the storage session for a named DB."""
    resolved = _resolve_name(name)
    # Cache key includes the backend so the same Python process
    # juggling both engines (tests, in-process backend switch)
    # doesn't hand back the wrong handle.
    cache_key = f"{backend()}::{resolved or '_legacy'}"
    with _sessions_lock:
        if cache_key not in _sessions:
            path = db_path(name)
            path.mkdir(parents=True, exist_ok=True)
            _sessions[cache_key] = _open_session(path)
        return _sessions[cache_key]


# Marker set on a session once `session_lockdown_sql` has run on it.
_LOCKED_ATTR = "_vcfclick_locked"


def get_readonly_session(name: str | None = None):
    """The cached session for `name`, locked at the engine level.

    Runs `storage.sql.session_lockdown_sql()` once per session object
    (DuckDB: `enable_external_access = false` + `lock_configuration`;
    chDB: `readonly = 1`) and returns the same object `get_session` gives
    everyone else, so every later statement in the process is covered.
    The lock cannot be undone for the life of the session: this is for
    the processes that only read the cohort (`vcfclick web`, the MCP
    server), and backs the parse-time check in `storage.sql_guard`.
    """
    with _sessions_lock:
        sess = get_session(name)
        if not getattr(sess, _LOCKED_ATTR, False):
            for stmt in session_lockdown_sql():
                sess.query(stmt)
            setattr(sess, _LOCKED_ATTR, True)
        return sess


def list_dbs() -> list[str]:
    """All named DBs under VCFCLICK_HOME/dbs/, sorted.

    A directory whose name no DB can have (fails _DB_NAME_RE), or a
    serial-ingest stage directory an older version left in the root
    after a killed run (`vcfclick_ingest_*`), is not a DB.
    """
    root = _db_root()
    if not root.exists():
        return []
    return sorted(
        p.name
        for p in root.iterdir()
        if p.is_dir()
        and _DB_NAME_RE.match(p.name)
        and not p.name.startswith("vcfclick_ingest_")
    )


def drop_db(name: str) -> None:
    """Remove a named DB and any cached session pointing at it."""
    path = db_path(name)
    if not path.exists():
        raise FileNotFoundError(f"db {name!r} does not exist at {path}")
    close_session(name)
    shutil.rmtree(path)


def close_session(name: str | None = None) -> None:
    """Close and forget the cached session for `name`, if one is open.

    Another process can then open the database: DuckDB holds a file lock
    and chDB a directory lock for as long as a session is open.
    """
    cache_key = f"{backend()}::{_resolve_name(name) or '_legacy'}"
    with _sessions_lock:
        session = _sessions.pop(cache_key, None)
    if session is None:
        return
    if backend() != "duckdb":
        from storage import _chdb

        try:
            _chdb._open_sessions.remove(session)  # no second close at exit
        except ValueError:
            pass
    if hasattr(session, "close"):
        session.close()


def db_disk_size(name: str | None = None) -> int:
    """Total bytes on disk for a named DB."""
    path = db_path(name)
    if not path.exists():
        return 0
    return sum(f.stat().st_size for f in path.rglob("*") if f.is_file())


# Ingest IDs come from user CLI input. Validating them up front lets us
# safely interpolate the value into the rollback DELETE statements below
# without quote-escaping — chDB's parameterised binding does not extend
# to ALTER TABLE ... DELETE expressions.
_INGEST_ID_RE = re.compile(r"^[A-Za-z0-9_.\-]+$")


def validate_ingest_id(ingest_id: str) -> None:
    """Reject ingest IDs that aren't safe to interpolate into SQL.

    Allowed: ASCII letters, digits, underscore, dot, hyphen. This covers
    UUIDs, batch labels like `batch_a`, dated tags like `2026.05.31`,
    and the slugs users actually type. Anything else (quotes, spaces,
    semicolons) is rejected.
    """
    if not _INGEST_ID_RE.fullmatch(ingest_id):
        raise ValueError(
            f"invalid ingest_id {ingest_id!r}: only ASCII letters, "
            f"digits, underscore, dot, hyphen allowed"
        )


# Tables that carry per-ingestion rows — these are the ones rollback
# has to scrub when an ingest fails mid-stream. Keep in sync with the
# schema/*.sql files. `missing_genotypes` and `consequences` are newer
# than the rest, so an older database may not have them yet (rollback
# skips absent tables).
# `pedigree` and `populations` are NOT here: they are loaded separately
# from VCF ingest and survive a re-ingest under the same ingest_id.
_INGESTION_SCOPED_TABLES = (
    "variants",
    "genotypes",
    "missing_genotypes",
    "consequences",
    "samples",
    "ingestions",
)
_OPTIONAL_INGESTION_TABLES = frozenset({"missing_genotypes", "consequences"})


def _fcntl_module():
    """Load POSIX fcntl only where the ingest lock is used."""
    return importlib.import_module("fcntl")


@contextlib.contextmanager
def ingest_id_lock(ingest_id: str):
    """Serialize concurrent ingests under the same `(DB, ingest_id)`.

    Without this, two `vcfclick db ingest` invocations sharing an
    ingest_id (across subprocesses, or two threads, or a workflow
    runner firing them in parallel) would race on the staging
    directory, the rollback_ingest() call, and the bulk-import
    glob — one run could delete or overwrite the other's Parquets
    and import a mixed set.

    Uses an exclusive `fcntl.flock` on a per-id lockfile under
    `<DB>/locks/`. Blocking — the second caller waits until the
    first releases. Auto-released when the context exits (process
    death, exception, or normal completion all close the FD).

    Unix-only: fcntl is a Linux + macOS API. Windows isn't a
    supported target for vcfclick today.
    """
    validate_ingest_id(ingest_id)
    lock_dir = db_path() / "locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    lock_path = lock_dir / f"{ingest_id}.lock"

    fd = os.open(lock_path, os.O_RDWR | os.O_CREAT, 0o600)
    fcntl = _fcntl_module()
    try:
        # LOCK_EX blocks until acquired. If the holding process dies
        # mid-ingest, the kernel releases the lock automatically and
        # the next caller proceeds.
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


class IngestInProgress(RuntimeError):
    """An ingest (or schema upgrade) holds a lock on the database."""

    def __init__(self, held: list[str]):
        self.held = held
        super().__init__(
            "an ingest is running on this database (lock held: "
            + ", ".join(held)
            + "); wait for it to finish"
        )


@contextlib.contextmanager
def no_ingest_running():
    """Hold every ingest and schema lock of the active DB, without waiting.

    Takes `fcntl.flock(LOCK_EX | LOCK_NB)` on each lockfile under
    `<DB>/locks/` (the per-ingest_id locks of `ingest_id_lock` and the
    `@schema.lock` of `upgrade_schema`). Raises `IngestInProgress` naming
    the ones another process holds, and releases what it took. While the
    block runs, an ingest under any of those ids waits at its lock. An
    ingest under a new ingest_id creates a new lockfile and is not held
    off; on both backends the engine's own file lock keeps a second
    writing process out of the database.
    """
    lock_dir = db_path() / "locks"
    paths = sorted(lock_dir.glob("*.lock")) if lock_dir.is_dir() else []
    fcntl = _fcntl_module()
    taken: list[int] = []
    held: list[str] = []
    try:
        for path in paths:
            try:
                fd = os.open(path, os.O_RDWR)
            except FileNotFoundError:
                continue
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                os.close(fd)
                held.append(path.stem)
                continue
            taken.append(fd)
        if held:
            raise IngestInProgress(held)
        yield
    finally:
        for fd in taken:
            try:
                fcntl.flock(fd, fcntl.LOCK_UN)
            finally:
                os.close(fd)


def rollback_ingest(ingest_id: str) -> None:
    """Delete every row carrying `ingest_id` from the active DB.

    Used by both ingest paths to leave the DB clean when ingestion
    fails partway — without this, a half-loaded ingest_id stays
    queryable and the user has to `db rm` the whole cohort to recover.

    Backend-specific:
      * chDB uses `ALTER TABLE … DELETE WHERE` with
        `mutations_sync = 2` so the deletion is observable before
        the next INSERT runs.
      * DuckDB uses standard `DELETE FROM … WHERE`; deletions are
        synchronous and observable in the same transaction.
    """
    validate_ingest_id(ingest_id)
    sess = get_session()
    for table in _INGESTION_SCOPED_TABLES:
        if table in _OPTIONAL_INGESTION_TABLES and not table_exists(table):
            continue
        sess.query(delete_where_sql(table, f"ingest_id = '{ingest_id}'"))


def table_exists(name: str) -> bool:
    """Return True if `name` is a table in the active database.

    chDB exposes a `system.tables` table; DuckDB exposes the SQL-standard
    `information_schema.tables`. Wrap the dialect difference here.
    """
    if not _TABLE_NAME_RE.match(name):
        raise ValueError(f"Unsafe table name: {name!r}")
    sess = get_session()
    if backend() == "duckdb":
        sql = (
            "SELECT count(*) FROM information_schema.tables "
            f"WHERE table_name = '{name}'"
        )
    else:
        sql = (
            "SELECT count() FROM system.tables "
            f"WHERE database = currentDatabase() AND name = '{name}'"
        )
    result = sess.query(sql, "CSV").bytes().decode().strip()
    # Strip a possible CSV header on the DuckDB path (chDB CSV is headerless).
    last = result.splitlines()[-1].strip() if result else "0"
    return int(last) > 0


def insert_via_parquet(table: str, schema: pa.Schema, rows: list[dict]) -> None:
    """Bulk-insert rows into the active DB via a Parquet staging file.

    Same Parquet-staging path the variants/genotypes loaders use, just
    exposed for small writes (samples, ingestions catalog) so we never
    string-interpolate user-controlled data into SQL.
    """
    if not rows:
        return
    if not _TABLE_NAME_RE.match(table):
        raise ValueError(f"Unsafe table name: {table!r}")

    sess = get_session()
    with tempfile.NamedTemporaryFile(suffix=".parquet", delete=False) as f:
        tmp_path = Path(f.name)
    try:
        arrays = [
            pa.array([r.get(field.name) for r in rows], type=field.type)
            for field in schema
        ]
        pq.write_table(pa.Table.from_arrays(arrays, schema=schema), tmp_path)
        # Explicit column list derived from the Arrow schema so the
        # INSERT is immune to either engine shifting Parquet handling
        # from name-based to positional mapping. Same rationale as the
        # variants/genotypes loaders in ingest.vcf_load / ingest.parallel.
        # Double-quoted identifiers work on both chDB and DuckDB.
        cols = ", ".join(f'"{f.name}"' for f in schema)
        sess.query(
            f"INSERT INTO {table} ({cols}) "
            f"SELECT {cols} FROM {parquet_file_expr(str(tmp_path))}"
        )
    finally:
        tmp_path.unlink(missing_ok=True)


def schema_dir_for_backend() -> Path:
    """Return the SQL-file directory matching the active backend.

      * chDB    → repo/schema/*.sql       (the original chDB-flavoured DDL)
      * DuckDB  → repo/schema/duckdb/*.sql

    The two directories carry the same set of CREATE TABLE statements
    and the same column names and column ORDER; only the type names
    and engine clauses differ.
    """
    base = Path(__file__).parent.parent / "schema"
    if backend() == "duckdb":
        return base / "duckdb"
    return base


def apply_schema(schema_dir: Path | None = None) -> None:
    """Apply every .sql file in `schema_dir` in name order.

    Strips `--` line comments before splitting on `;` so multi-statement
    files apply cleanly. Idempotent against a fresh DB; CREATE TABLE
    statements are not IF NOT EXISTS, so callers are expected to invoke
    this once at db_create.
    """
    if schema_dir is None:
        schema_dir = schema_dir_for_backend()

    for f in sorted(Path(schema_dir).glob("*.sql")):
        _apply_schema_file(f)


def _apply_schema_file(path: Path) -> None:
    """Run every statement in one schema .sql file."""
    sess = get_session()
    text = Path(path).read_text()
    clean = "\n".join(re.sub(r"--.*$", "", ln) for ln in text.splitlines())
    for stmt in clean.split(";"):
        stmt = stmt.strip()
        if stmt:
            sess.query(stmt)


def table_columns(table: str, sess=None) -> list[str]:
    """Column names of `table` in the active database (or on `sess`), in
    storage order (empty when the table does not exist)."""
    if not _TABLE_NAME_RE.match(table):
        raise ValueError(f"Unsafe table name: {table!r}")
    if sess is None:
        sess = get_session()
    if backend() == "duckdb":
        sql = (
            "SELECT column_name FROM information_schema.columns "
            f"WHERE table_name = '{table}' ORDER BY ordinal_position"
        )
    else:
        sql = (
            "SELECT name FROM system.columns "
            f"WHERE database = currentDatabase() AND table = '{table}' "
            "ORDER BY position"
        )
    raw = sess.query(sql, "TSV").bytes().decode()
    return [line.split("\t", 1)[0] for line in raw.splitlines() if line.strip()]


# Schema additions made after databases were already in the wild. Each
# entry is idempotent: `upgrade_schema` only adds what is missing. This
# is deliberately not a migration framework — just the additive changes
# a newer vcfclick needs to write into an older database.
_ADDED_VARIANT_COLUMNS = ("n_called", "an_called", "ac_called")
_ADDED_SAMPLE_COLUMNS = {"ref_rows_kept": ("UTINYINT", "Nullable(UInt8)")}
# genotypes.alt_hap (phase step Ph): (DuckDB type, chDB type, chDB AFTER).
_ADDED_GENOTYPE_COLUMNS = {"alt_hap": ("UTINYINT", "Nullable(UInt8)", "format_extra")}
_ADDED_TABLE_FILES = {
    "missing_genotypes": "05_missing_genotypes.sql",
    "populations": "06_populations.sql",
    "consequences": "07_consequences.sql",
}


@contextlib.contextmanager
def _schema_lock():
    """Exclusive per-database lock around schema upgrades, so two ingests
    starting together cannot race on ALTER/CREATE. `@` cannot occur in an
    ingest_id, so the lockfile never collides with `ingest_id_lock`."""
    lock_dir = db_path() / "locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    fd = os.open(lock_dir / "@schema.lock", os.O_RDWR | os.O_CREAT, 0o600)
    fcntl = _fcntl_module()
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


def upgrade_schema() -> list[str]:
    """Bring an older database up to the current schema, in place.

    Adds the called-count columns to `variants`, `samples.ref_rows_kept`
    and `genotypes.alt_hap` (NULL for existing rows, meaning "not
    recorded") and creates any table that is newer than the
    database. Never rewrites or drops existing data. Returns what was
    added, e.g. ``["variants.n_called", "populations"]``.

    Safe under concurrent ingests: it holds a per-database lock, the
    column additions are `ADD COLUMN IF NOT EXISTS`, and a table that
    another process created first is accepted rather than an error.
    """
    added: list[str] = []
    with _schema_lock():
        sess = get_session()
        existing = set(table_columns("variants"))
        previous = "info_extra"
        for col in _ADDED_VARIANT_COLUMNS:
            if existing and col not in existing:
                if backend() == "duckdb":
                    # Appended after ingested_at, which is also where the
                    # fresh DuckDB DDL declares them, so fresh and upgraded
                    # databases agree on column order.
                    sess.query(
                        f"ALTER TABLE variants ADD COLUMN IF NOT EXISTS {col} UINTEGER"
                    )
                else:
                    sess.query(
                        f"ALTER TABLE variants ADD COLUMN IF NOT EXISTS {col} "
                        f"Nullable(UInt32) AFTER {previous}"
                    )
                added.append(f"variants.{col}")
            previous = col
        existing_samples = set(table_columns("samples"))
        for col, (duck_type, ch_type) in _ADDED_SAMPLE_COLUMNS.items():
            if existing_samples and col not in existing_samples:
                # Nullable, no backfill: NULL means "written before this
                # column" and reference_samples() probes for gt = 0 rows.
                ddl_type = duck_type if backend() == "duckdb" else ch_type
                sess.query(
                    f"ALTER TABLE samples ADD COLUMN IF NOT EXISTS {col} {ddl_type}"
                )
                added.append(f"samples.{col}")
        existing_genotypes = set(table_columns("genotypes"))
        for col, (duck_type, ch_type, after) in _ADDED_GENOTYPE_COLUMNS.items():
            if existing_genotypes and col not in existing_genotypes:
                # Nullable, no backfill: NULL is "not recorded", which is
                # what every row written before the column was. DuckDB
                # appends (fresh DDL declares it after ingested_at too).
                ddl = duck_type if backend() == "duckdb" else f"{ch_type} AFTER {after}"
                sess.query(
                    f"ALTER TABLE genotypes ADD COLUMN IF NOT EXISTS {col} {ddl}"
                )
                added.append(f"genotypes.{col}")
        for table, filename in _ADDED_TABLE_FILES.items():
            if table_exists(table):
                continue
            try:
                _apply_schema_file(schema_dir_for_backend() / filename)
            except Exception:
                if not table_exists(table):  # not a lost race: a real error
                    raise
                continue
            added.append(table)
    if added:
        log.info("[storage] upgraded schema: added %s", ", ".join(added))
    return added


def query_json(sess, sql: str) -> dict:
    """Run `sql` on `sess` and return the decoded JSONCompact document:
    `{"meta": [{"name", "type"}, ...], "data": [[...], ...], ...}`."""
    return json.loads(sess.query(sql, "JSONCompact").bytes().decode())


def query_rows(sess, sql: str) -> list[list]:
    """Run `sql` on `sess` and return its rows (JSONCompact `data`)."""
    return query_json(sess, sql)["data"]


def arrow_rows(sess, sql: str) -> list[tuple]:
    """Run `sql` on `sess` and return its rows as tuples, through Arrow: for
    a bulk read, the DuckDB session skips rendering JSONCompact text the
    caller would parse back. Use it where every column is an integer or a
    string; a float or a Map comes back in Arrow's form (a float32 widened,
    a Map as key/value pairs), not as the JSON text shows it."""
    table = query_arrow(sql, sess)
    return list(zip(*(col.to_pylist() for col in table.columns), strict=True))


def has_reference_rows(sess, ingest_id: str | None = None) -> bool:
    """Does `genotypes` hold any stored hom-reference (gt = 0) row, in the
    whole database or under `ingest_id`? Only a --keep-reference ingest
    writes them. `LIMIT 1` lets a keep-reference store answer at the first
    such row; a count would read all of them."""
    where = "gt = 0"
    if ingest_id is not None:
        where = f"ingest_id = {sql_quote_str(ingest_id)} AND {where}"
    return bool(query_rows(sess, f"SELECT 1 FROM genotypes WHERE {where} LIMIT 1"))


def reference_samples(
    sess,
    ingest_id: str | None = None,
    samples: Iterable[str] | None = None,
) -> set[str]:
    """The sample ids whose 0/0 calls are stored as `gt = 0` rows, in the
    whole database or under `ingest_id`, limited to `samples` when given.

    `samples.ref_rows_kept` = 1 says so. A sample written before that
    column existed (NULL) falls back to a probe of its ingestion: those
    ingestions kept every sample or none, so one `gt = 0` row under the
    ingest_id makes all its NULL-flag samples count. A sample id kept
    under any matching ingestion counts as kept.
    """
    where = []
    if ingest_id is not None:
        where.append(f"ingest_id = {sql_quote_str(ingest_id)}")
    if samples is not None:
        wanted = sorted(set(samples))
        if not wanted:
            return set()
        where.append(f"sample_id IN ({', '.join(sql_quote_str(s) for s in wanted)})")
    clause = f" WHERE {' AND '.join(where)}" if where else ""
    flag = (
        "ref_rows_kept" if "ref_rows_kept" in table_columns("samples", sess) else "NULL"
    )
    rows = query_rows(
        sess,
        f"SELECT DISTINCT ingest_id, sample_id, {flag} FROM samples{clause}",
    )
    kept: set[str] = set()
    legacy: dict[str, set[str]] = {}
    for ing, sid, f in rows:
        if f is not None and int(f) == 1:
            kept.add(sid)
        elif f is None:
            legacy.setdefault(ing, set()).add(sid)
    for ing, sids in legacy.items():
        if sids <= kept:
            continue
        if has_reference_rows(sess, ing):
            kept |= sids
    return kept


def query_arrow(sql: str, sess=None) -> pa.Table:
    """Run a SELECT and return the result as a pyarrow Table, on `sess` (the
    active DB's session when None).

    DuckDB hands Arrow over natively; chDB returns an Arrow IPC stream
    (`ArrowStream`), which carries the schema even for an empty result.
    Column types follow the engine, so cast aggregates explicitly in SQL
    (e.g. `CAST(sum(x) AS BIGINT)`) where both must agree. `sess` is the
    session to run on (default: the current DB's).
    """
    if sess is None:
        sess = get_session()
    if backend() == "duckdb":
        return sess.query_arrow(sql)
    import pyarrow.ipc as ipc

    payload = sess.query(sql, "ArrowStream").bytes()
    return ipc.open_stream(pa.BufferReader(payload)).read_all()
