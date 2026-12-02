"""`vcfclick db optimize` — merge a database's table parts (chDB).

    vcfclick db optimize cohort
    vcfclick db optimize cohort --table genotypes --format json

chDB opens a database by attaching every active part of every table, about
8 ms per part, and every CLI command is a fresh process. A parallel import
leaves tens to hundreds of parts per table; `OPTIMIZE TABLE ... FINAL`
merges them into one per partition, so later commands start faster. On
DuckDB there are no parts: the command runs CHECKPOINT and says so.

The tables are ReplacingMergeTree: a merge collapses rows that share a
sorting key. A normal store has none, so the row counts before and after
must agree; a difference is reported as a warning, never hidden.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path

import click

from cli.main import _set_db, db
from cli.options import command_options


@dataclass(frozen=True)
class OptimizeOptions:
    name: str
    tables: tuple[str, ...]
    merge_wait: float
    cleanup_wait: float
    out_format: str


def _part_counts(sess) -> dict[str, tuple[int, int]] | None:
    """{table: (active parts, partitions)}, or None on DuckDB."""
    from storage.db import query_rows
    from storage.sql import table_parts_sql

    sql = table_parts_sql()
    if sql is None:
        return None
    return {t: (int(p), int(n)) for t, p, n in query_rows(sess, sql)}


def _row_count(sess, table: str) -> int:
    from storage.db import query_rows
    from storage.sql import count_expr

    return int(query_rows(sess, f"SELECT {count_expr()} FROM {table}")[0][0])


def _outdated_parts(sess) -> int | None:
    from storage.db import query_rows
    from storage.sql import outdated_parts_sql

    sql = outdated_parts_sql()
    return None if sql is None else int(query_rows(sess, sql)[0][0])


# chDB's text for a merge it declined because one of its own background
# merges on the table did not finish within its fixed 120 s wait.
_BUSY = "waiting for already running merges"


def _running_merges(sess, table: str) -> int:
    from storage.db import query_rows
    from storage.sql import running_merges_sql

    sql = running_merges_sql(table)
    return 0 if sql is None else int(query_rows(sess, sql)[0][0])


def _merge_table(sess, table: str, sql: str, limit_s: float, sleep=time.sleep):
    """Run `sql` (OPTIMIZE ... FINAL) on `table`; return (error text or
    None, seconds spent waiting for chDB's own merges).

    Opening a store with many parts starts a background merge, and
    OPTIMIZE FINAL declines after 120 s if that merge is still running.
    So wait (up to `limit_s` in all) until the table has no running merge,
    and retry while the decline names a running merge. Any other decline
    (CANNOT_ASSIGN_OPTIMIZE, e.g. too little free disk) is returned.
    """
    t0 = time.perf_counter()
    waited = 0.0
    while True:
        while _running_merges(sess, table) and time.perf_counter() - t0 < limit_s:
            w0 = time.perf_counter()
            sleep(1.0)
            waited += time.perf_counter() - w0
        try:
            sess.query(sql)
            return None, round(waited, 3)
        except Exception as e:  # chDB raises RuntimeError with the server text
            text = str(e)
            if "CANNOT_ASSIGN_OPTIMIZE" not in text:
                raise
            if _BUSY in text and time.perf_counter() - t0 < limit_s:
                continue
            return text.strip().splitlines()[0], round(waited, 3)


# Run in a fresh process: polls the outdated-part count once a second until
# it is 0 or the limit passes, then prints [parts left, seconds waited].
# argv: install root, db name, limit. The child runs with `-I` (no current
# directory, PYTHONPATH or user site on sys.path) and imports vcfclick only
# from the install root, which goes first on sys.path.
_CLEANUP_CHILD = """\
import sys
sys.path.insert(0, sys.argv.pop(1))
import json, time
from storage.db import get_session, query_rows
from storage.sql import outdated_parts_sql
sess = get_session(sys.argv[1])
limit, t0 = float(sys.argv[2]), time.perf_counter()
while True:
    left = int(query_rows(sess, outdated_parts_sql())[0][0])
    waited = time.perf_counter() - t0
    if left == 0 or waited >= limit:
        break
    time.sleep(min(1.0, limit - waited))
print(json.dumps([left, round(waited, 3)]))
"""


def wait_for_cleanup(name: str, limit_s: float) -> tuple[int, float]:
    """Wait up to `limit_s` for chDB to delete the merged-away parts of
    NAME; return (parts still on disk, seconds waited).

    chDB deletes them from a background thread that first runs 30 to 40 s
    after the engine starts, then backs off to every 300 s while it finds
    nothing to do. A process that spent minutes merging has backed off,
    so this closes the caller's session and waits in a new process.
    """
    import json
    import os
    import subprocess
    import sys

    import storage
    from storage.db import close_session

    # The directory holding the `storage` package this process imported:
    # the repo for an editable install, site-packages otherwise.
    root = str(Path(storage.__file__).resolve().parent.parent)
    close_session(name)
    env = {**os.environ, "VCFCLICK_DB_NAME": name}
    r = subprocess.run(
        [sys.executable, "-I", "-c", _CLEANUP_CHILD, root, name, str(limit_s)],
        cwd=root,
        env=env,
        capture_output=True,
        text=True,
        timeout=limit_s + 120,
    )
    if r.returncode != 0:
        raise click.ClickException(
            "waiting for the merged-away parts to be deleted failed: "
            + (r.stderr.strip().splitlines() or ["(no message)"])[-1]
        )
    left, waited = json.loads(r.stdout.strip().splitlines()[-1])
    return int(left), float(waited)


def optimize_tables(sess, tables: list[str], merge_wait: float = 1800.0) -> dict:
    """Merge the parts of each of `tables`; return the report document.

    A table already at one part per partition (or empty) is not rewritten:
    `OPTIMIZE ... FINAL` would copy it again for no gain. `outdated_parts`
    counts the replaced parts still on disk (None on DuckDB). A table
    chDB declined to merge, or left above one part per partition, gets a
    warning.
    """
    from storage.db import backend
    from storage.sql import checkpoint_sql, merge_parts_sql

    started = time.perf_counter()
    before = _part_counts(sess)
    rows: list[dict] = []
    warnings: list[str] = []
    for table in tables:
        t0 = time.perf_counter()
        rows_before = _row_count(sess, table)
        parts_before, partitions = (before or {}).get(table, (0, 0))
        sql = merge_parts_sql(table)
        merged = sql is not None and parts_before > partitions
        merge_wait_s = 0.0
        if merged:
            error, merge_wait_s = _merge_table(sess, table, sql, merge_wait)
            if error is not None:
                merged = False
                warnings.append(f"{table}: not merged: {error}")
        rows_after = _row_count(sess, table) if merged else rows_before
        rows.append(
            {
                "table": table,
                "parts_before": parts_before if before is not None else None,
                "parts_after": None,
                "partitions": partitions if before is not None else None,
                "rows_before": rows_before,
                "rows_after": rows_after,
                "merged": merged,
                "merge_wait_seconds": merge_wait_s,
                "seconds": round(time.perf_counter() - t0, 3),
            }
        )
        if rows_after != rows_before:
            warnings.append(
                f"{table}: {rows_before - rows_after} rows collapsed by the "
                "ReplacingMergeTree merge (rows sharing a sorting key; "
                "the newest ingested_at was kept)"
            )
    after = _part_counts(sess)
    for row in rows:
        if after is not None:
            row["parts_after"] = after.get(row["table"], (0, 0))[0]
            parts_left, partitions_left = after.get(row["table"], (0, 0))
            if row["merged"] and parts_left > partitions_left:
                warnings.append(
                    f"{row['table']}: {parts_left} parts left in "
                    f"{partitions_left} partitions after the merge"
                )
    outdated = _outdated_parts(sess)
    note = None
    ckpt = checkpoint_sql()
    if ckpt is not None:
        sess.query(ckpt)
        note = "DuckDB stores no parts; ran CHECKPOINT, nothing to merge"
    return {
        "backend": backend(),
        "tables": rows,
        "seconds": round(time.perf_counter() - started, 3),
        "outdated_parts": outdated,
        "cleanup_seconds": 0.0,
        "note": note,
        "warnings": warnings,
    }


def _text(doc: dict) -> str:
    def num(v) -> str:
        return "-" if v is None else f"{v:,}"

    header = (
        f"{'TABLE':20s} {'PARTS BEFORE':>12s} {'PARTS AFTER':>11s} "
        f"{'ROWS BEFORE':>14s} {'ROWS AFTER':>14s} {'SECONDS':>8s}"
    )
    lines = [header]
    for r in doc["tables"]:
        lines.append(
            f"{r['table']:20s} {num(r['parts_before']):>12s} "
            f"{num(r['parts_after']):>11s} {num(r['rows_before']):>14s} "
            f"{num(r['rows_after']):>14s} {r['seconds']:>8.2f}"
        )
    lines.append(f"total {doc['seconds']:.2f} s")
    if doc["outdated_parts"]:
        lines.append(
            f"{doc['outdated_parts']} merged-away parts still on disk; chDB "
            "deletes them 30 to 40 s after a process opens the database "
            "(run `db optimize` again: it merges nothing and waits)"
        )
    if doc["note"]:
        lines.append(f"note: {doc['note']}")
    return "\n".join(lines)


@db.command(name="optimize")
@click.argument("name")
@click.option(
    "--table",
    "tables",
    multiple=True,
    help="Table to merge (repeatable). Default: every table of the database.",
)
@click.option(
    "--merge-wait",
    type=click.FloatRange(min=0),
    default=1800.0,
    show_default=True,
    help="Seconds to wait, per table, for chDB's own background merges on "
    "it to finish before merging it. Opening a store with many parts "
    "starts one, and chDB declines OPTIMIZE FINAL after 120 s while it "
    "runs.",
)
@click.option(
    "--cleanup-wait",
    type=click.FloatRange(min=0),
    default=120.0,
    show_default=True,
    help="Seconds to wait after a merge for chDB to delete the replaced "
    "parts from disk (it does so 30 to 40 s after a process opens the "
    "database; the wait runs in a new process). Until deleted "
    "they keep their disk space and slow every start. 0: do not wait.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["table", "json"]),
    default="table",
    show_default=True,
    help="json: {db, backend, tables: [{table, parts_before, parts_after, "
    "partitions, rows_before, rows_after, merged, merge_wait_seconds, "
    "seconds}], seconds, "
    "outdated_parts, cleanup_seconds, note, warnings}.",
)
@command_options(OptimizeOptions)
def db_optimize(options: OptimizeOptions) -> None:
    """Merge the data parts of NAME's tables into one per partition.

    On chDB every command attaches each table part at start-up (about
    8 ms a part), and a parallel ingest leaves many. Merging them makes
    later commands start faster; the merge rewrites the tables and can
    take minutes on a large store. On DuckDB it runs CHECKPOINT and
    reports nothing to merge. Refused while an ingest holds a lock on NAME.
    """
    from storage import db_path, get_session
    from storage.db import IngestInProgress, no_ingest_running, query_rows
    from storage.sql import table_names_sql

    if not db_path(options.name).exists():
        raise click.ClickException(f"db {options.name!r} does not exist.")
    _set_db(options.name)
    try:
        with no_ingest_running():
            sess = get_session(options.name)
            present = [r[0] for r in query_rows(sess, table_names_sql())]
            if options.tables:
                unknown = sorted(set(options.tables) - set(present))
                if unknown:
                    raise click.ClickException(
                        f"no such table in {options.name!r}: {', '.join(unknown)} "
                        f"(tables: {', '.join(present)})"
                    )
                tables = [t for t in present if t in set(options.tables)]
            else:
                tables = present
            doc = {
                "db": options.name,
                **optimize_tables(sess, tables, options.merge_wait),
            }
            if doc["outdated_parts"] and options.cleanup_wait > 0:
                left, waited = wait_for_cleanup(options.name, options.cleanup_wait)
                doc["outdated_parts"] = left
                doc["cleanup_seconds"] = waited
                doc["seconds"] = round(doc["seconds"] + waited, 3)
    except IngestInProgress as e:
        raise click.ClickException(str(e)) from None
    for w in doc["warnings"]:
        click.echo(f"warning: {w}", err=True)
    if options.out_format == "json":
        click.echo(json.dumps(doc, indent=2))
    else:
        click.echo(_text(doc))
