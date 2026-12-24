"""SQL fragments for the supported variant-store dialects."""

import re

_TABLE_NAME_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


def sql_quote_str(s: str) -> str:
    """A string literal for the active backend; the one quoting helper.

    ClickHouse / chDB recognises two escape forms inside string
    literals: `''` is a single quote, and `\\'` is also a single
    quote. Plain quote-doubling (the portable-SQL form) is therefore
    NOT enough on its own: a payload like `\\'; DROP TABLE …` would,
    after quote-doubling, become `\\''; DROP TABLE …` — the engine
    reads the first quote as backslash-escaped, the second as the
    string terminator, and arbitrary SQL after it. So on chDB every
    backslash is doubled FIRST (each `\\` → `\\\\`), then every quote
    (each `'` → `''`); the other order would double the just-added
    backslashes again.

    DuckDB reads a backslash inside a plain literal as a character like
    any other and knows only `''`. Doubling the backslash there builds a
    literal that is not the value: `'DOM\\\\kid'` is 8 characters and never
    equals the 7-character sample id, so the sample silently vanishes from
    every WHERE, JOIN and IN. DuckDB gets quote-doubling only.
    """
    from storage.db import backend

    if backend() == "duckdb":
        return "'" + s.replace("'", "''") + "'"
    return "'" + s.replace("\\", "\\\\").replace("'", "''") + "'"


def delete_where_sql(table: str, where: str) -> str:
    """Return the backend-specific synchronous DELETE statement."""

    from storage.db import backend

    if backend() == "duckdb":
        return f"DELETE FROM {table} WHERE {where}"
    return f"ALTER TABLE {table} DELETE WHERE {where} SETTINGS mutations_sync = 2"


def bulk_insert_settings_sql() -> str:
    """Return the ` SETTINGS ...` tail for a Parquet `INSERT ... SELECT`.

      * chDB:    `max_insert_threads` / `max_threads` set to the core count
                 (at most 8; memory grows about 1.4 GB per thread). chDB's default of one insert thread sorts and
                 compresses every row of a large genotypes import, and
                 builds the sample-major projection, on one core. The
                 settings change who does the work, not what is stored.
      * DuckDB:  empty.

    The ReplacingMergeTree dedup on insert (`optimize_on_insert`) stays at
    its default, so rows of a block that share a sorting key still collapse
    at insert as before.
    """

    from storage.db import backend

    if backend() == "duckdb":
        return ""
    n = chdb_insert_threads()
    return f" SETTINGS max_insert_threads = {n}, max_threads = {n}"


def _physical_memory_gb() -> float | None:
    import os

    try:
        return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") / 2**30
    except (AttributeError, OSError, ValueError):
        return None


def chdb_insert_threads() -> int:
    """Threads for a chDB bulk import.

    `VCFCLICK_CHDB_INSERT_THREADS` sets it (1 is the single-thread import
    of earlier releases). Otherwise the CPU count, capped at 8 and at one
    thread per 4 GB of memory: on the 3,202-sample chr22 import, peak
    memory was 4.8 GB with 1 thread, 8.5 GB with 4 and 12.9 GB with 8.
    """
    import os

    raw = os.environ.get("VCFCLICK_CHDB_INSERT_THREADS", "").strip()
    if raw:
        try:
            return max(1, int(raw))
        except ValueError:
            raise ValueError(
                f"VCFCLICK_CHDB_INSERT_THREADS must be a whole number, got {raw!r}"
            ) from None
    n = min(os.cpu_count() or 1, 8)
    mem = _physical_memory_gb()
    if mem is not None:
        n = min(n, int(mem // 4))
    return max(1, n)


def parquet_file_expr(path: str) -> str:
    """Return the backend-specific SQL fragment for reading a Parquet file.

      * chDB:    `file('/abs/path.parquet', 'Parquet')`
      * DuckDB:  `read_parquet('/abs/path.parquet')`

    The raw path is escaped and quoted with `sql_quote_str` here.
    """

    from storage.db import backend

    if backend() == "duckdb":
        return f"read_parquet({sql_quote_str(path)})"
    return f"file({sql_quote_str(path)}, 'Parquet')"


def session_lockdown_sql() -> tuple[str, ...]:
    """Statements that lock a session against anything but the cohort.

      * DuckDB: `enable_external_access = false` refuses file, URL and
        ATTACH access on every connection to the database, then
        `lock_configuration = true` makes both settings final.
      * chDB: `readonly = 1` refuses writes, DDL, table functions such as
        `file()` / `url()`, and any later SET or SETTINGS clause.

    Both are irreversible for the life of the session, so only a process
    that never writes to the cohort (`vcfclick web`, the MCP server) runs
    them; see `storage.db.get_readonly_session`.
    """

    from storage.db import backend

    if backend() == "duckdb":
        return ("SET enable_external_access = false", "SET lock_configuration = true")
    return ("SET readonly = 1",)


def table_names_sql() -> str:
    """SQL listing the active database's base tables, one `name` per row.

    * chDB:    the MergeTree-family tables of `currentDatabase()` in
               `system.tables` (views and table functions excluded).
    * DuckDB:  the `BASE TABLE`s of the `main` schema.
    """

    from storage.db import backend

    if backend() == "duckdb":
        return (
            "SELECT table_name FROM information_schema.tables "
            "WHERE table_schema = 'main' AND table_type = 'BASE TABLE' "
            "ORDER BY table_name"
        )
    return (
        "SELECT name FROM system.tables WHERE database = currentDatabase() "
        "AND engine LIKE '%MergeTree' ORDER BY name"
    )


def table_parts_sql() -> str | None:
    """SQL giving (table, active parts, partitions) per table, or None on a
    backend that stores no parts (DuckDB).

    chDB attaches every active part of every table when a process opens
    the database, so the part count sets the cost of each CLI start.
    """

    from storage.db import backend

    if backend() == "duckdb":
        return None
    return (
        "SELECT table, count() AS parts, uniqExact(partition_id) AS partitions "
        "FROM system.parts WHERE database = currentDatabase() AND active "
        "GROUP BY table"
    )


def outdated_parts_sql() -> str | None:
    """SQL counting the inactive (merged-away) parts still on disk, or None
    on DuckDB.

    chDB deletes a part a merge replaced only from a background thread
    that runs about every 30 to 40 s, so a short CLI process leaves them
    behind. Until they go, they hold their disk space and each new
    process still loads them (about 60 ms on a 100-sample chr22 store).
    """

    from storage.db import backend

    if backend() == "duckdb":
        return None
    return (
        "SELECT count() FROM system.parts "
        "WHERE database = currentDatabase() AND NOT active"
    )


def merge_parts_sql(table: str) -> str | None:
    """SQL merging every part of `table` into one per partition, or None on
    a backend with nothing to merge (DuckDB).

    chDB: `OPTIMIZE TABLE ... FINAL` with `optimize_throw_if_noop = 1`.
    Without that setting a merge chDB declines (for instance after
    waiting 120 s for one of its own background merges on the table)
    returns as if it had succeeded. On a ReplacingMergeTree the merge
    also collapses rows sharing a sorting key, as any merge eventually
    would, so the caller compares row counts before and after.
    """

    from storage.db import backend

    if not _TABLE_NAME_RE.match(table):
        raise ValueError(f"Unsafe table name: {table!r}")
    if backend() == "duckdb":
        return None
    return f"OPTIMIZE TABLE {table} FINAL SETTINGS optimize_throw_if_noop = 1"


def running_merges_sql(table: str) -> str | None:
    """SQL counting the background merges chDB is running on `table`, or
    None on DuckDB.

    Opening a store with many parts starts a background merge at once
    (98 of 112 genotypes parts, about 120 s, on a 3,202-sample chr22
    store), and `OPTIMIZE ... FINAL` waits at most 120 s for it.
    """

    from storage.db import backend

    if not _TABLE_NAME_RE.match(table):
        raise ValueError(f"Unsafe table name: {table!r}")
    if backend() == "duckdb":
        return None
    return (
        "SELECT count() FROM system.merges "
        f"WHERE database = currentDatabase() AND table = {sql_quote_str(table)}"
    )


def checkpoint_sql() -> str | None:
    """SQL writing the write-ahead log into the database file, or None on a
    backend without one (chDB). DuckDB: `CHECKPOINT`."""

    from storage.db import backend

    return "CHECKPOINT" if backend() == "duckdb" else None


def count_expr() -> str:
    """ClickHouse permits `count()`; DuckDB requires `count(*)`."""

    from storage.db import backend

    return "count(*)" if backend() == "duckdb" else "count()"


def typed_columns_sql(table: str) -> str:
    """SQL listing a table's columns as (name, type, is_flag).

    `is_flag` marks a column whose "populated" test is `!= 0` rather than
    `IS NOT NULL`: in ClickHouse those are the non-`Nullable` flag columns;
    in DuckDB the same columns are nullable but declared `DEFAULT 0`, so
    `IS NOT NULL` would count every row.
    """

    from storage.db import backend

    if not _TABLE_NAME_RE.match(table):
        raise ValueError(f"Unsafe table name: {table!r}")
    if backend() == "duckdb":
        return (
            "SELECT column_name, data_type, "
            "CASE WHEN column_default = '0' THEN 1 ELSE 0 END "
            "FROM information_schema.columns "
            f"WHERE table_name = '{table}' ORDER BY ordinal_position"
        )
    # '%Nullable%', not 'Nullable%': ClickHouse wraps types, so a nullable
    # column can read `LowCardinality(Nullable(String))`. A prefix match would
    # misclassify those as flags and emit `!= 0` against a String.
    return (
        "SELECT name, type, CASE WHEN type LIKE '%Nullable%' THEN 0 ELSE 1 END "
        "FROM system.columns "
        f"WHERE table = '{table}' AND database = currentDatabase() "
        "ORDER BY position"
    )


def populated_expr(col: str, is_flag: bool) -> str:
    """Per-column "is populated" aggregate. ClickHouse has `countIf`; DuckDB
    uses the SQL-standard `count(*) FILTER (WHERE ...)`."""

    from storage.db import backend

    test = f'"{col}" != 0' if is_flag else f'"{col}" IS NOT NULL'
    if backend() == "duckdb":
        return f'count(*) FILTER (WHERE {test}) AS "{col}"'
    test = test.replace('"', "`")
    return f"countIf({test}) AS `{col}`"


def map_keys_from(table: str, map_col: str) -> str:
    """A FROM-clause exposing one row per Map key as `k`.

    ClickHouse flattens a Map with `ARRAY JOIN mapKeys(m)`; DuckDB uses
    `unnest(map_keys(m))` in a subquery.
    """

    from storage.db import backend

    if not _TABLE_NAME_RE.match(table) or not _TABLE_NAME_RE.match(map_col):
        raise ValueError(f"Unsafe identifier: {table!r}/{map_col!r}")
    if backend() == "duckdb":
        return f"(SELECT unnest(map_keys({map_col})) AS k FROM {table})"
    return f"{table} ARRAY JOIN mapKeys({map_col}) AS k"


# Small builders every genotype query repeats. They exist so a lesson learned
# the hard way (a LEFT JOIN that reads an absent parent as 0/0 on chDB, an
# unsigned add that overflows on DuckDB) is encoded once, with a test on both
# backends, instead of being rediscovered by each feature.

_IDENT_PATH_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*(\.[A-Za-z_][A-Za-z0-9_]*)?$")


def _ident(name: str) -> str:
    if not _IDENT_PATH_RE.match(name):
        raise ValueError(f"Unsafe identifier: {name!r}")
    return name


def str_list(values) -> str:
    """`'a', 'b'` for an `IN (...)` list; every value through sql_quote_str."""
    return ", ".join(sql_quote_str(v) for v in values)


def sample_join(
    alias: str, sample_id: str, *, base: str = "g", table: str = "genotypes"
) -> str:
    """`INNER JOIN genotypes <alias> ...` bringing in SAMPLE_ID's call at the
    same (ingest_id, chrom, pos, ref, alt) as `base`.

    Always an INNER join, on purpose. A LEFT JOIN would hand back, for a
    sample with no stored row at that site, a default instead of NULL on
    chDB (an unmatched row reads gt = 0), so absence would look like a
    proven 0/0. With an INNER join a site where the sample has no row simply
    does not match. Use `genotype_pivot_sql` when absence must be visible.
    """
    a, b = _ident(alias), _ident(base)
    key = " AND ".join(
        f"{a}.{c} = {b}.{c}" for c in ("ingest_id", "chrom", "pos", "ref", "alt")
    )
    return (
        f"INNER JOIN {_ident(table)} {a} ON {key} AND "
        f"{a}.sample_id = {sql_quote_str(sample_id)}"
    )


def sample_left_join(
    alias: str, sample_id: str, *, base: str = "g", table: str = "genotypes"
) -> tuple[str, str]:
    """(`LEFT JOIN genotypes <alias> ...`, presence predicate) for a sample
    whose absence must not drop the row of `base`.

    An unmatched row reads defaults on chDB (gt = 0, sample_id = '') and
    NULL on DuckDB, so no column of `alias` may be read without the
    predicate: `COALESCE(<alias>.sample_id, '') = '<sample_id>'` is true
    only when the sample has a stored row, on both backends."""
    inner = sample_join(alias, sample_id, base=base, table=table)
    present = f"(COALESCE({_ident(alias)}.sample_id, '') = {sql_quote_str(sample_id)})"
    return "LEFT" + inner[len("INNER") :], present


def to_int64(expr: str) -> str:
    """NULL-safe widening to a 64-bit integer. chDB's CAST(x AS BIGINT)
    throws on a NULL in a Nullable column; toInt64 propagates the NULL."""
    from storage.db import backend

    if backend() == "duckdb":
        return f"CAST({expr} AS BIGINT)"
    return f"toInt64({expr})"


def to_double(expr: str) -> str:
    from storage.db import backend

    if backend() == "duckdb":
        return f"CAST({expr} AS DOUBLE)"
    return f"toFloat64({expr})"


def allele_fraction_sql(alt_col: str, ref_col: str) -> str:
    """alt / (ref + alt) as a double, NULL when either count is NULL.

    The read counts are 16-bit unsigned columns. DuckDB adds two USMALLINTs
    in USMALLINT and raises on overflow (65535 + 1), so both are widened to
    BIGINT before they are added. A zero denominator is the caller's to
    guard (`ref + alt > 0`): both engines return nan or inf, not NULL.
    """
    alt, ref = to_int64(_ident(alt_col)), to_int64(_ident(ref_col))
    return f"({to_double(alt)} / {to_double(f'{alt} + {ref}')})"


def genotype_pivot_sql(
    ingest_id: str,
    samples: dict[str, str],
    fields: tuple[str, ...] = ("gt",),
    *,
    where: str | None = None,
) -> str:
    """A subquery with one row per site and, per ROLE in `samples`
    ({"p": "CHILD", "f": "DAD"}), one column per field named `<role>_<field>`
    (`p_gt`, `f_gt`, ...), plus ingest_id, chrom, pos, ref, alt.

    A sample with no stored row at the site reads NULL, never 0: the value
    is `max(CASE WHEN sample_id = ... THEN field END)`, and an aggregate
    over no matching row is NULL on both backends. That is the null-safe
    way to see an absent parent; the equivalent LEFT JOIN reads gt = 0 on
    chDB. Only sites where at least one listed sample has a row appear.
    Wrap it as `FROM (<this>) x` and alias the columns you select.
    `where`, when given, is ANDed to the row filter (a chromosome or region
    predicate on the unqualified `genotypes` columns).
    """
    if not samples:
        raise ValueError("genotype_pivot_sql needs at least one sample")
    cols = []
    for role, sample in samples.items():
        for field in fields:
            cols.append(
                f"max(CASE WHEN sample_id = {sql_quote_str(sample)} "
                f"THEN {_ident(field)} END) AS {_ident(role)}_{_ident(field)}"
            )
    return (
        "SELECT ingest_id, chrom, pos, ref, alt, "
        + ", ".join(cols)
        + f" FROM genotypes WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id IN ({str_list(samples.values())}) "
        + (f"AND {where} " if where else "")
        + "GROUP BY ingest_id, chrom, pos, ref, alt"
    )


def chrom_in_sql(col: str, names) -> str:
    """`col IN ('chrX', 'X', ...)`: a contig alias set (storage.contigs)."""
    return f"{_ident(col)} IN ({str_list(names)})"


def in_intervals_sql(col: str, intervals) -> str:
    """`(col BETWEEN lo AND hi OR ...)` for closed integer intervals; `1 = 0`
    for none, so the predicate is always a boolean."""
    c = _ident(col)
    parts = [f"{c} BETWEEN {int(lo)} AND {int(hi)}" for lo, hi in intervals]
    return "(" + " OR ".join(parts) + ")" if parts else "(1 = 0)"


def int_div_sql(expr: str, divisor: int) -> str:
    """Integer division of a non-negative integer expression by a constant:
    `intDiv` on chDB, `//` on DuckDB."""
    from storage.db import backend

    d = int(divisor)
    if d <= 0:
        raise ValueError(f"divisor must be positive, got {divisor!r}")
    if backend() == "duckdb":
        return f"({_ident(expr)} // {d})"
    return f"intDiv({_ident(expr)}, {d})"


def float32_literal(x: float) -> str:
    """A threshold as a 32-bit float literal, `CAST(x AS REAL)`.

    Every Float32 column (`qual`, `info_AF`, `info_MQ`, ...) holds the VCF
    text rounded to 32 bits: "0.01" is stored as 0.0099999998. chDB widens
    the column to Float64 when the other side is a plain decimal literal, so
    `info_AF < 0.01` is true for a stored 0.01 there. DuckDB casts the
    literal down to REAL, so the same text is false. Rounding the threshold
    to 32 bits as well makes both engines compare two Float32 values:
    equal text is equal, and the inclusive or exclusive direction of the
    comparison is the only thing that decides the boundary. `REAL` is
    Float32 on chDB and on DuckDB, so one form serves both.
    """
    return f"CAST({float(x)!r} AS REAL)"


def float32_round(x: float) -> float:
    """`x` rounded to the nearest 32-bit float, for Python-side comparisons
    with a value read from a Float32 column."""
    import struct

    return struct.unpack("f", struct.pack("f", float(x)))[0]


def af_gate_sql(col: str, max_af: float) -> str:
    """The rarity gate: NULL AF passes (absence is not rarity evidence
    either way), otherwise AF <= max_af, both as 32-bit floats."""
    c = _ident(col)
    return f"({c} IS NULL OR {c} <= {float32_literal(max_af)})"


def alt_call_site_sql(alias: str, samples, bound: str = "") -> str:
    """A predicate true where one of `samples` has a stored ALT call
    (`genotypes` row with gt > 0; a kept 0/0 row does not count) at the same
    (ingest_id, chrom, pos, ref, alt) as `alias`. DuckDB gets a correlated
    EXISTS, ClickHouse a tuple IN over the subquery. `bound` (a predicate on
    alias `gs`) narrows the subquery, so ClickHouse builds its set from the
    region asked about, not every ALT call of the samples."""
    from storage.db import backend

    a = _ident(alias)
    if not samples:
        return "1 = 0"
    lit = str_list(samples)
    extra = f" AND ({bound})" if bound else ""
    if backend() == "duckdb":
        return (
            "EXISTS (SELECT 1 FROM genotypes gs WHERE "
            f"gs.ingest_id = {a}.ingest_id AND gs.chrom = {a}.chrom "
            f"AND gs.pos = {a}.pos AND gs.ref = {a}.ref AND gs.alt = {a}.alt "
            f"AND gs.gt > 0 AND gs.sample_id IN ({lit}){extra})"
        )
    return (
        f"({a}.ingest_id, {a}.chrom, {a}.pos, {a}.ref, {a}.alt) IN "
        "(SELECT gs.ingest_id, gs.chrom, gs.pos, gs.ref, gs.alt FROM genotypes gs "
        f"WHERE gs.gt > 0 AND gs.sample_id IN ({lit}){extra})"
    )


def consequence_site_sql(
    alias: str, terms: tuple[str, ...] = (), impacts: tuple[str, ...] = ()
) -> str:
    """A predicate on the variant `alias`: some `consequences` entry for the
    same (ingest_id, chrom, pos, ref, alt) carries one of `terms` (SO names,
    any source) or has one of `impacts`. With both given, an entry matching
    either counts. The terms and impacts are quoted as string literals."""
    from storage.db import backend

    a = _ident(alias)
    conds = []
    if terms:
        lit = ", ".join(sql_quote_str(t) for t in terms)
        if backend() == "duckdb":
            conds.append(f"list_has_any(c.consequence, [{lit}])")
        else:
            conds.append(f"hasAny(c.consequence, [{lit}])")
    if impacts:
        lit = ", ".join(sql_quote_str(i) for i in impacts)
        conds.append(f"c.impact IN ({lit})")
    if not conds:
        raise ValueError("consequence_site_sql needs terms or impacts")
    cond = " OR ".join(conds)
    if backend() == "duckdb":
        return (
            "EXISTS (SELECT 1 FROM consequences c WHERE "
            f"c.ingest_id = {a}.ingest_id AND c.chrom = {a}.chrom "
            f"AND c.pos = {a}.pos AND c.ref = {a}.ref AND c.alt = {a}.alt "
            f"AND ({cond}))"
        )
    return (
        f"({a}.ingest_id, {a}.chrom, {a}.pos, {a}.ref, {a}.alt) IN "
        "(SELECT c.ingest_id, c.chrom, c.pos, c.ref, c.alt FROM consequences c "
        f"WHERE {cond})"
    )
