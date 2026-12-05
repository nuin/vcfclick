"""Pure service layer for the vcfclick Textual UI.

This module intentionally imports no Textual symbols. The TUI and tests both
use these functions so parsing, SQL generation, and backend behavior stay
testable without a terminal event loop.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from typing import Any

from tui.service_types import AnnotationUnavailableError as AnnotationUnavailableError
from tui.service_types import DatabaseError as DatabaseError
from tui.service_types import DatabaseSummary as DatabaseSummary
from tui.service_types import IngestResult as IngestResult
from tui.service_types import LocusInputError as LocusInputError
from tui.service_types import LocusSummary as LocusSummary
from tui.service_types import ParsedLocus as ParsedLocus
from tui.service_types import QueryResult as QueryResult
from tui.service_types import ResolvedLocus as ResolvedLocus
from tui.service_types import TuiServiceError as TuiServiceError
from tui.service_types import UnsupportedFeatureError as UnsupportedFeatureError


def list_database_names() -> list[str]:
    """Return local database names sorted by the storage layer."""
    from storage import list_dbs

    return list_dbs()


def validate_database(name: str) -> str:
    """Return `name` when it exists, otherwise raise a recoverable error."""
    from storage import db_path

    try:
        path = db_path(name)
    except ValueError as exc:
        raise DatabaseError(str(exc)) from exc
    if not path.exists():
        raise DatabaseError(f"Database {name!r} does not exist.")
    return name


def _query_json(name: str, sql: str) -> QueryResult:
    """Execute SQL and normalize chDB/DuckDB JSONCompact output."""
    from storage import get_session, query_json

    validate_database(name)
    parsed = query_json(get_session(name), sql)
    columns = [m["name"] for m in parsed.get("meta", [])]
    rows = parsed.get("data", [])
    return QueryResult(
        sql=sql,
        columns=columns,
        rows=rows,
        row_count=len(rows),
    )


def execute_sql(name: str, sql: str) -> QueryResult:
    """Run user-entered SQL against a named database."""
    cleaned = sql.strip()
    if not cleaned:
        raise TuiServiceError("Enter a SQL query.")
    try:
        return _query_json(name, cleaned)
    except TuiServiceError:
        raise
    except Exception as exc:
        raise TuiServiceError(f"Unable to execute SQL: {exc}") from exc


_TABLE_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


def _table_exists(name: str, table: str) -> bool:
    """Return whether `table` exists in the explicitly named database."""
    from storage import backend, get_session

    if not _TABLE_RE.fullmatch(table):
        raise TuiServiceError(f"Unsafe table name: {table!r}")

    sess = get_session(name)
    if backend() == "duckdb":
        sql = (
            "SELECT count(*) FROM information_schema.tables "
            f"WHERE table_name = '{table}'"
        )
    else:
        sql = (
            "SELECT count() FROM system.tables "
            f"WHERE database = currentDatabase() AND name = '{table}'"
        )
    result = sess.query(sql, "CSV").bytes().decode().strip()
    last = result.splitlines()[-1].strip() if result else "0"
    return int(last) > 0


def _scalar_count(name: str, table: str) -> int | None:
    from storage import count_expr

    result = _query_json(name, f"SELECT {count_expr()} AS n FROM {table}")
    if not result.rows:
        return None
    return int(result.rows[0][0])


def database_summary(name: str) -> DatabaseSummary:
    """Return basic DB metadata for the Operations mode."""
    from storage import db_disk_size, db_path

    validate_database(name)
    path = db_path(name)
    counts: dict[str, int | None] = {}
    for table in ("variants", "genotypes", "samples", "ingestions"):
        try:
            if not _table_exists(name, table):
                counts[table] = None
                continue
            counts[table] = _scalar_count(name, table)
        except TuiServiceError:
            raise
        except Exception as exc:
            raise TuiServiceError(
                f"Unable to summarize database {name!r}: {exc}"
            ) from exc

    return DatabaseSummary(
        name=name,
        path=str(path),
        size_bytes=db_disk_size(name),
        variants=counts["variants"],
        genotypes=counts["genotypes"],
        samples=counts["samples"],
        ingestions=counts["ingestions"],
    )


def stats_summary(name: str, top: int = 20) -> dict[str, Any]:
    """Return the `db stats` payload for `name` on the active backend."""
    from storage import get_session

    validate_database(name)

    from cli.db_stats import _stats_payload

    try:
        return _stats_payload(get_session(name), top)
    except TuiServiceError:
        raise
    except Exception as exc:
        raise TuiServiceError(f"Unable to summarize stats for {name!r}: {exc}") from exc


def _stats_pct(num: int, denom: int) -> str:
    if denom == 0:
        return "  0.0%"
    return f"{100.0 * num / denom:>5.1f}%"


def _population_lines(title: str, total: int, population: dict[str, int]) -> list[str]:
    lines = ["", f"{title} (of {total:,} rows):"]
    if not population:
        lines.append("  (none)")
        return lines
    for col, n in sorted(population.items(), key=lambda kv: (-kv[1], kv[0])):
        lines.append(f"  {col:<32} {n:>12,}  ({_stats_pct(n, total)})")
    return lines


def _map_key_lines(
    title: str, rows: list[tuple[str, int]], n_distinct: int, total: int
) -> list[str]:
    if not n_distinct:
        return ["", f"{title} - overflow keys: (none)"]
    lines = ["", f"{title} - overflow keys (top {len(rows)} of {n_distinct})"]
    for key, n in rows:
        lines.append(f"  {key:<32} {int(n):>12,}  ({_stats_pct(int(n), total)})")
    return lines


def render_stats(payload: dict[str, Any]) -> str:
    """Render the db-stats payload as readable text (mirrors `db stats`)."""
    counts = payload["counts"]
    lines: list[str] = ["counts:"]
    for table in ("variants", "genotypes", "samples", "ingestions"):
        lines.append(f"  {table:<12} {counts[table]:>12,}")

    if payload.get("cohorts"):
        lines.append("")
        lines.append("cohorts:")
        for cohort, n in payload["cohorts"]:
            lines.append(f"  {cohort:<20} {int(n):>12,} samples")

    if payload.get("contigs"):
        lines.append("")
        lines.append("contigs:")
        for chrom, n in payload["contigs"]:
            lines.append(f"  {chrom:<20} {int(n):>12,} variants")

    v_total = counts["variants"]
    g_total = counts["genotypes"]
    info_rows, info_n = payload["info_extra"]
    fmt_rows, fmt_n = payload["format_extra"]
    lines += _population_lines(
        "variants - typed INFO column population", v_total, payload["variants_pop"]
    )
    lines += _map_key_lines("variants.info_extra", info_rows, info_n, v_total)
    lines += _population_lines(
        "genotypes - typed column population", g_total, payload["genotypes_pop"]
    )
    lines += _map_key_lines("genotypes.format_extra", fmt_rows, fmt_n, g_total)
    return "\n".join(lines)


_RANGE_RE = re.compile(
    r"^(?P<chrom>[A-Za-z0-9_.-]+):(?P<start>[0-9,]+)-(?P<end>[0-9,]+)$"
)
_GENE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_.-]*$")
_BARE_CHROM_RE = re.compile(r"^chr(?:[0-9]+|[XYM]|MT)$", re.IGNORECASE)


def parse_locus_input(raw: str) -> ParsedLocus:
    """Parse a user-entered gene symbol or `chrom:start-end` range."""
    text = raw.strip()
    if not text:
        raise LocusInputError("Enter a gene symbol or chrom:start-end range.")

    range_match = _RANGE_RE.fullmatch(text)
    if range_match:
        chrom = range_match.group("chrom")
        start_pos = int(range_match.group("start").replace(",", ""))
        end_pos = int(range_match.group("end").replace(",", ""))
        if start_pos < 1 or end_pos < start_pos:
            raise LocusInputError(
                "Range must use positive coordinates with start <= end."
            )
        label = f"{chrom}:{start_pos}-{end_pos}"
        return ParsedLocus(
            kind="range",
            label=label,
            chrom=chrom,
            start_pos=start_pos,
            end_pos=end_pos,
            gene_symbol=None,
        )

    if _GENE_RE.fullmatch(text) and not _BARE_CHROM_RE.fullmatch(text):
        symbol = text.upper()
        return ParsedLocus(
            kind="gene",
            label=symbol,
            chrom=None,
            start_pos=None,
            end_pos=None,
            gene_symbol=symbol,
        )

    raise LocusInputError("Use a gene symbol or range like chr17:43044295-43125483.")


def resolve_locus(parsed: ParsedLocus) -> ResolvedLocus:
    """Resolve parsed user input into concrete coordinates."""
    if parsed.kind == "range":
        assert parsed.chrom is not None
        assert parsed.start_pos is not None
        assert parsed.end_pos is not None
        return ResolvedLocus(
            label=parsed.label,
            chrom=parsed.chrom,
            start_pos=parsed.start_pos,
            end_pos=parsed.end_pos,
            gene_symbol=None,
            source="range",
        )

    assert parsed.gene_symbol is not None
    try:
        import annotations

        gene = annotations.position_for_gene(parsed.gene_symbol)
    except Exception as exc:
        raise AnnotationUnavailableError(
            f"Gene annotations are unavailable: {exc}"
        ) from exc

    if gene is None:
        raise AnnotationUnavailableError(f"Gene {parsed.gene_symbol!r} was not found.")

    return ResolvedLocus(
        label=parsed.gene_symbol,
        chrom=gene.chrom,
        start_pos=int(gene.start_pos),
        end_pos=int(gene.end_pos),
        gene_symbol=gene.gene_symbol,
        source="gene",
    )


def _locus_where(locus: ResolvedLocus, alias: str | None = None) -> str:
    from storage import sql_quote_str

    prefix = f"{alias}." if alias else ""
    return (
        f"{prefix}chrom = {sql_quote_str(locus.chrom)} "
        f"AND {prefix}pos BETWEEN {int(locus.start_pos)} AND {int(locus.end_pos)}"
    )


def _quality_sql(locus: ResolvedLocus) -> str:
    from storage import count_expr

    where = _locus_where(locus)
    return (
        "SELECT "
        f"{count_expr()} AS genotype_rows, "
        "count(gq) AS rows_with_gq, "
        "count(dp) AS rows_with_dp "
        f"FROM genotypes WHERE {where}"
    )


def build_locus_summary(name: str, locus: ResolvedLocus) -> LocusSummary:
    """Run the v1 summary query set for a resolved locus."""
    from storage import count_expr

    where_v = _locus_where(locus, "v")
    where_g = _locus_where(locus, "g")

    counts_sql = (
        "SELECT "
        f"(SELECT {count_expr()} FROM ("
        "SELECT DISTINCT v.ingest_id, v.chrom, v.pos, v.ref, v.alt "
        f"FROM variants v WHERE {where_v}"
        ") variant_rows) AS variants, "
        f"(SELECT {count_expr()} FROM ("
        "SELECT DISTINCT g.ingest_id, g.sample_id "
        f"FROM genotypes g WHERE {where_g} AND g.gt > 0"
        ") carrier_rows) AS carrier_samples, "
        f"(SELECT {count_expr()} FROM genotypes g WHERE {where_g} AND g.gt > 0) "
        "AS non_ref_genotype_rows"
    )
    cohorts_sql = (
        "SELECT cohort, "
        f"{count_expr()} AS samples "
        "FROM (SELECT DISTINCT ingest_id, sample_id, cohort FROM samples) sample_rows "
        "GROUP BY cohort ORDER BY samples DESC, cohort"
    )
    preview_sql = (
        "SELECT chrom, pos, ref, alt, vcf_id, qual, filter, info_AF, info_AC "
        "FROM variants "
        f"WHERE {_locus_where(locus)} "
        "ORDER BY chrom, pos, ref, alt LIMIT 50"
    )

    try:
        return LocusSummary(
            locus=locus,
            counts=_query_json(name, counts_sql),
            cohorts=_query_json(name, cohorts_sql),
            quality=_query_json(name, _quality_sql(locus)),
            preview=_query_json(name, preview_sql),
        )
    except TuiServiceError:
        raise
    except Exception as exc:
        raise TuiServiceError(f"Unable to summarize locus: {exc}") from exc


def _vcfclick_argv() -> list[str]:
    """Command line that runs the CLI in a child process.

    The child is the same code path as `vcfclick db ingest`. It also keeps
    chDB (one embedded server per process) and DuckDB (one file lock) out of
    the TUI process while a load runs.
    """
    import sys

    # The running interpreter, so the child is the same install as the TUI
    # (a second vcfclick earlier on PATH could be another version). `-I`
    # keeps the current directory, PYTHONPATH and user site off sys.path, so
    # a planted cli/ or click.py there is never imported; vcfclick comes
    # only from the install root, which goes first on sys.path.
    child = "import sys; sys.path.insert(0, sys.argv.pop(1)); from cli.main import cli; cli()"
    return [sys.executable, "-I", "-c", child, _install_root()]


def _install_root() -> str:
    """Directory holding the `cli` package: the repo for an editable
    install, site-packages otherwise."""
    from pathlib import Path

    import cli

    return str(Path(cli.__file__).resolve().parent.parent)


def ingest_vcf(
    name: str,
    vcf_path: str,
    *,
    cohort: str = "default",
    create: bool = False,
    serial: bool = False,
    keep_reference: bool = False,
    on_line: Callable[[str], None] | None = None,
) -> IngestResult:
    """Load `vcf_path` into database `name` with `vcfclick db ingest`.

    `create=True` runs `db create` first and refuses an existing name;
    `create=False` refuses a missing one. Each line the CLI prints (stdout and
    stderr merged) goes to `on_line`. A failed command raises
    `TuiServiceError` carrying the last output lines; a database created
    for the run stays on disk, as it does on the CLI.
    """
    import subprocess
    from pathlib import Path

    from storage import db_path
    from storage.db import close_session

    name = name.strip()
    cohort = cohort.strip()
    if not name:
        raise DatabaseError("Enter a database name.")
    try:
        exists = db_path(name).exists()
    except ValueError as exc:
        raise DatabaseError(str(exc)) from exc
    if create and exists:
        raise DatabaseError(f"Database {name!r} already exists.")
    if not create and not exists:
        raise DatabaseError(
            f"Database {name!r} does not exist. Tick 'Create new database'."
        )
    if not cohort:
        raise TuiServiceError("Enter a cohort label.")
    vcf = Path(vcf_path.strip()).expanduser().resolve()
    if not vcf.is_file():
        raise TuiServiceError(f"VCF file not found: {vcf}")

    # Release any session this process holds so the child can lock the DB.
    if exists:
        close_session(name)

    base = _vcfclick_argv()
    commands = []
    if create:
        commands.append([*base, "db", "create", name])
    ingest = [*base, "db", "ingest", name, str(vcf), "--cohort", cohort]
    if serial:
        ingest.append("--serial")
    if keep_reference:
        ingest.append("--keep-reference")
    commands.append(ingest)

    tail: list[str] = []
    for argv in commands:
        try:
            proc = subprocess.Popen(
                argv,
                cwd=_install_root(),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
            )
        except OSError as exc:
            raise TuiServiceError(f"Unable to start vcfclick: {exc}") from exc
        assert proc.stdout is not None
        for raw in proc.stdout:
            line = raw.rstrip("\n")
            tail = [*tail, line][-8:]
            if on_line is not None:
                on_line(line)
        if proc.wait() != 0:
            detail = "\n".join(tail)
            raise TuiServiceError(
                f"`{' '.join(argv[len(base) :])}` failed (exit {proc.returncode})"
                + (f":\n{detail}" if detail else ".")
            )
    return IngestResult(
        name=name,
        vcf_path=str(vcf),
        cohort=cohort,
        created=create,
        summary=database_summary(name),
    )
