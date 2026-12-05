# Backends

vcfclick has one logical schema and two local storage engines:

- **chDB**: embedded ClickHouse engine. This is the default when `chdb`
  imports successfully and is the best fit for cohort-scale local
  work.
- **DuckDB**: embedded single-file engine. This is useful for
  Bioconda/conda environments, constrained installs, and lightweight
  local workflows.

Both backends expose the same main tables: `variants`, `genotypes`,
`samples`, and `ingestions`. Every command runs on both. The differences
are the `db query --format` details under [DuckDB](#duckdb) below, and
`db optimize`, which merges parts on chDB and runs `CHECKPOINT` on
DuckDB.

## Select A Backend

Set `VCFCLICK_BACKEND` before running a command:

```bash
VCFCLICK_BACKEND=chdb vcfclick db list
VCFCLICK_BACKEND=duckdb vcfclick db list
```

If the variable is unset, vcfclick auto-detects:

1. use chDB if the `chdb` Python package is importable;
2. otherwise fall back to DuckDB.

Use the same backend consistently for a database name. The backends use
different on-disk formats, even though they live under the same
`VCFCLICK_HOME/dbs/<name>/` naming scheme.

## Where Data Lives

By default:

```text
~/.vcfclick/dbs/<name>/
```

Change that with:

```bash
export VCFCLICK_HOME=/path/to/vcfclick-home
```

This is the easiest way to keep separate workspaces, for example one
home for production-like chDB cohorts and one for DuckDB test imports.

## chDB

chDB is the default install path from PyPI because `chdb` is a runtime
dependency of the package. Note that chDB ships only as a PyPI wheel —
it is **not packaged for conda**, so a `conda install` cannot pull it
in. conda / Bioconda installs run on DuckDB (see below).

Use it when:

- the cohort is large enough that ClickHouse-style scans matter;
- you want `vcfclick db stats`;
- you are using the default PyPI install on macOS or Linux.

Example:

```bash
export VCFCLICK_BACKEND=chdb
vcfclick db create study
vcfclick db ingest study cohort.vcf.gz --cohort cases
vcfclick db stats study
```

### macOS: why chDB is version-pinned

On macOS, `pyproject.toml` pins `chdb==4.5.1` and `chdb-core==26.11.1`
rather than tracking the latest release. This is a workaround for an
upstream packaging bug, not a preference.

chDB's prebuilt `_chdb.abi3.so` places its `__LINKEDIT` symbol string
table on a 4-byte boundary in most published builds. macOS 26+ (Darwin
27) tightened dyld's Mach-O checks to require **8-byte** alignment, so
those builds fail to load at import:

```
ImportError: dlopen(.../chdb/_chdb.abi3.so):
  mis-aligned LINKEDIT string pool, fileOffset=0x12C00DE4
```

The reported offset is exactly the binary's `LC_SYMTAB.stroff`. You can
check any build yourself:

```bash
otool -l .../chdb/_chdb.abi3.so | grep -A5 LC_SYMTAB | grep stroff
# stroff % 8 == 0  -> loads;  != 0  -> dyld refuses
```

Measured across published wheels (arm64):

| package | `stroff % 8` | loads on macOS 26+ |
|---|---|---|
| chdb 4.1.8 (bundled engine) | 4 | no |
| chdb-core 26.3.0 | 4 | no |
| chdb-core 26.5.0 | 0 | yes |
| chdb-core 26.7.3 | 4 | no |
| **chdb-core 26.11.1** (chdb 4.5.1) | **0** | **yes** |

`chdb` 4.2+ ships no macOS wheel of its own; the engine comes from
`chdb-core`. vcfclick used chdb 4.2.0 with chdb-core 26.5.0 until
2026-12-01, then moved to chdb 4.5.1 with chdb-core 26.11.1, which loads
and does not crash at session open (see "Stuck chDB processes"). Linux
is unaffected and tracks `chdb>=4.1.8` as before.

**Moving the pin**: check `stroff % 8` of the new core first, then rerun
the bare-open loop below. Drop the two `sys_platform == 'darwin'`
entries once every published core is aligned.

### Stuck chDB processes

chdb 4.5.1 / chdb-core 26.11.1, the current macOS pin, did not crash at
session open: 0 of 2,600 bare opens with the default loader, against 16
of 2,600 for chdb 4.2.0 / chdb-core 26.5.0 on the same store, run
alternately in blocks of 600 and 1,000 (Fisher p about 1.5e-5). The
guards below stay on for Linux, which is not pinned, and for any later
build. The rest of this section describes 4.2.0 / 26.5.0.

On chdb 4.2.0 / chdb-core 26.5.0 (macOS 27), a vcfclick process could
sit for about 304 s, burning CPU or idle, then die with SIGABRT (rc -6)
or SIGTRAP (rc -5) and print nothing. The command itself is not at
fault: a chDB engine thread crashes, and chDB's fatal-signal handler
parks that thread for about 300 s before the process aborts. Other
engine threads waiting on the allocator lock the crashed thread holds
spin meanwhile, which shows up as several cores of system time.

Two places can crash:

| where | cause | crashes without the guard | with the guard | guard |
|---|---|---|---|---|
| session open | the parallel table loader (`AsyncTblLoader` threads) frees memory it does not own; libmalloc aborts | 9 / 600 bare opens (1.5%); 4 / 600 with `async_load_databases=0`; 3 / 400 CLI runs | 0 / 1,400 bare opens; 0 / 400 CLI runs | tables load on one thread |
| process exit | an open session is torn down by C++ static destructors while its thread pools still run ([chdb#738](https://github.com/chdb-io/chdb/issues/738)) | 20 / 20 exits with a live Python daemon thread | not measured | sessions are closed at exit |

The bare-open loop separates the two settings (13 crashes vs 0). The
CLI loop alone does not: 3 / 400 vs 0 / 400 gives Fisher p of about
0.12. The exit crash needs a Python daemon thread alive at exit; the
vcfclick CLI starts none (`db relatedness` and `db qc` end with only the
main thread), and none of the observed 304 s hangs was traced to it.

What vcfclick does (`storage/_chdb.py`):

- Every chDB session loads its tables on one thread
  (`tables_loader_foreground_pool_size=1`,
  `tables_loader_background_pool_size=1` in the connection string).
  Open time and output on a 100-sample chr22 cohort did not change
  (`db relatedness`, 0.95 s). `VCFCLICK_CHDB_SERIAL_LOAD=0` turns it off.
- An `atexit` handler closes every chDB session before the interpreter
  exits (the upstream fix in chdb#775). It is a precaution; exit codes
  are unchanged.
- A watchdog child process stops a session open that has not returned
  in 60 s: it prints `vcfclick: the chDB engine did not finish
  opening …` on stderr and kills the process with SIGKILL (rc -9, 137
  in a shell). Normal opens take well under 2 s. What the kill loses
  depends on when the open happens. A CLI command opens its database
  before any query, and `db ingest` opens it before parsing, so neither
  has done work yet; rerun the command. `vcfclick web` and the MCP
  server open a database on the first request for it, so a stuck open
  stops the whole server; without the watchdog the same crash ends it
  with SIGABRT after about 300 s. Callers that drive vcfclick should
  retry once on that exit. `VCFCLICK_CHDB_OPEN_TIMEOUT=<seconds>`
  changes the limit and `0` turns the watchdog off. The watchdog
  ignores Ctrl-C, so an interrupted open is still stopped at the limit.

A crash that happens while a query runs is not covered; it still ends
in SIGABRT after about 300 s. `sample <pid> 5` on a stuck process shows
which case it is: `AsyncTblLoader` threads with
`___BUG_IN_CLIENT_OF_LIBMALLOC_POINTER_BEING_FREED_WAS_NOT_ALLOCATED`
for the open, `exit` → `__cxa_finalize_ranges` on the main thread for
the exit. `PYTHONFAULTHANDLER=1` prints nothing here, because chDB's
signal handler replaces Python's.

## DuckDB

DuckDB is selected explicitly:

```bash
export VCFCLICK_BACKEND=duckdb
vcfclick db create study
vcfclick db ingest study cohort.vcf.gz --cohort cases
```

Use it when:

- you are installing through Bioconda or a conda-first workflow;
- you want a simple single-file backend;
- you are testing backend-portable behavior.

DuckDB lets one process open a database file at a time. A command that
finds the file held by another `vcfclick` process waits up to 60 seconds
for it, then stops with `Error: the database 'study' is in use by process
N`. Set `VCFCLICK_DUCKDB_LOCK_WAIT` to the number of seconds to wait (`0`
fails at once). Two commands on one database still run one after the
other: the second starts when the first exits.

`vcfclick db query --format` prints the same bytes on DuckDB as on chDB
for these formats (names are case-insensitive):

- `JSON`, `JSONCompact`, `JSONEachRow` (also `JSONLines`, `NDJSON`),
  `JSONStrings`, `JSONCompactStrings`, `JSONStringsEachRow`,
  `JSONCompactEachRow`, `JSONCompactStringsEachRow` (each also with
  `WithNames` and `WithNamesAndTypes`), `JSONColumns`,
  `JSONCompactColumns`, `JSONColumnsWithMetadata`, `JSONObjectEachRow`;
- `TSV` (`TabSeparated`), `TSVRaw`, `TSVWithNames`, `TSVRawWithNames`,
  `TSVWithNamesAndTypes`, `TSVRawWithNamesAndTypes`, `CSV`,
  `CSVWithNames`, `CSVWithNamesAndTypes`;
- `Values`, `Markdown`, `SQLInsert`, `XML`, `Null`.

The reference is chDB 26.x (`chdb` 4.5.1, the macOS pin). Older chDB
(4.1.8, still allowed on Linux) writes a `Tuple` column in the
`CSVWithNames` and `CSVWithNamesAndTypes` headers as one name and one
`Tuple(...)` type; DuckDB, like chDB 26.x, writes one `name.element`
header and one type per element. The value rows are the same.

Three parts differ:

- a type name (in `meta`, in `WithNamesAndTypes` rows and in `XML`) has
  no `Nullable(...)` or `LowCardinality(...)` wrapper (`Float32` where
  chDB says `Nullable(Float32)`);
- `statistics` holds `elapsed` only, with no `rows_read` or `bytes_read`;
- there is no `rows_before_limit_at_least`.

`PrettyCompact`, `Pretty` and `Vertical` print a plain approximation of
chDB's box tables. Any other name fails with `Format X is not supported
on the DuckDB backend`: the binary formats (`Parquet`, `Arrow`,
`Native`, `RowBinary`, ...), the template formats (`Template`,
`CustomSeparated`) and the rest of the `Pretty*` and key-value variants
(`TSKV`, `PrettyJSONEachRow`, ...). The test
`tests/test_query_format_parity.py` runs every supported format on both
backends and compares the bytes.

## Move Data Between Backends

Do not copy backend directories between engines. Use Parquet:

```bash
# Export from the source backend.
VCFCLICK_BACKEND=chdb vcfclick db dump study --out study-dump

# Import into the target backend.
VCFCLICK_BACKEND=duckdb vcfclick db create study-duck
VCFCLICK_BACKEND=duckdb vcfclick db ingest-parquet study-duck study-dump \
  --cohort cases \
  --ingest-id imported-from-chdb
```

The same path also works in the other direction.

## Bundles Are Backend-Neutral

`vcfclick db push` creates a tarball containing Parquet files:

```bash
vcfclick db push study study.tar.gz
```

`vcfclick db pull` restores those files into the active backend:

```bash
VCFCLICK_BACKEND=duckdb vcfclick db pull study study.tar.gz
```

That makes bundles suitable for sharing demo cohorts, moving data
between machines, and migrating between backends.

## Ingest Time

Measured on a 16-core Mac (macOS 27) on 1000 Genomes chr22, one run each,
with the code in the Unreleased changelog. Dataset B has 100 samples and
625,481 records and was ingested with `--keep-reference`. Dataset A has
3,202 samples and 2,204,789 records and was ingested with default flags.
Parse is the VCF to Parquet step in the worker processes; import is the
Parquet to INSERT step. The machine ran other jobs. Load average at the
start was 3.8 (A chDB 8 workers), 10.4 (A DuckDB 8), 23.2 (A chDB 4),
8.6 (B chDB) and 9.1 (B DuckDB), so times can move by a factor of 1.5.

| Data | Backend | Workers | Wall | Parse | Import | Store | Peak RSS |
|---|---|---|---|---|---|---|---|
| B | DuckDB | 6 | 31 s | 18 s | 13 s | 720 MB | 4.3 GB |
| B | chDB | 6 | 26 s | 19 s | 8 s | 1.4 GB | 9.0 GB |
| A | DuckDB | 8 | 160 s | 100 s | 60 s | 2.5 GB | 12.3 GB |
| A | chDB | 8 | 145 s | 102 s | 43 s | 3.7 GB | 12.9 GB |
| A | chDB | 4 | 234 s | 193 s | 41 s | 3.8 GB | 12.7 GB |

- The genotypes table decides the import time. On A it took 23 s on
  DuckDB and 36 to 38 s on chDB, which now inserts on 8 threads.
- Parse does the same work on both backends. A parse took 100 s on
  DuckDB and 102 s on chDB with 8 workers.
- chDB peak memory rose with the 8 insert threads, from 5.3 GB to
  12.9 GB on A and from 4.1 GB to 9.0 GB on B. The thread count is the
  CPU count, capped at 8 and at one thread per 4 GB of memory, so a
  16 GB machine imports on 4 threads (8.5 GB peak on A). Set
  `VCFCLICK_CHDB_INSERT_THREADS` to choose it; `1` is the single-thread
  import of earlier releases.
- Before the Unreleased changes, A took 620 s (4 workers) and 319 s
  (8 workers) on DuckDB and 609 s (4) and 492 s (8) on chDB. B took
  63 s on DuckDB and 87 s on chDB. Earlier still, B took 110 s on
  DuckDB and 149 s on chDB on a quiet machine. An earlier benchmark
  reported 1,076 s for B on DuckDB at load average 17 to 32, and runs
  of A stopped after 30 to 51 min.

## Part Count And db optimize

Every vcfclick command on chDB is a new process, and opening a database
attaches every active part of every table, about 8 ms a part. The
8-thread import writes many parts: 57 genotypes parts on store B above,
273 on store A. `vcfclick db optimize NAME` merges each table into one
part per partition with `OPTIMIZE TABLE ... FINAL`, then waits for chDB
to delete the replaced parts.

Measured on store B (100 samples, 625,481 records, `--keep-reference`,
61,183,630 genotypes rows) with chdb 4.5.1 / chdb-core 26.11.1 on a
16-core Mac, load average 5 to 8, 3 runs each:

| | before | after |
|---|---|---|
| genotypes parts | 57 | 1 |
| missing_genotypes parts | 2 | 1 |
| store on disk | 1.4 GB | 1.3 GB |
| `db query` (Q2, PASS and AF < 0.01) | 0.38 to 0.44 s | 0.28 to 0.29 s |
| `db trio --category denovo` (T1) | 1.01 to 1.07 s | 0.59 to 0.61 s |

- `db optimize` took 158 s: 119 s merging genotypes on one core, 0.2 s
  for missing_genotypes, 37 s waiting for the cleanup. Peak RSS was
  1.9 GB. Row counts and the trio output were identical before and
  after.
- chDB deletes merged-away parts from a background thread that first
  runs 30 to 40 s after a process opens the database, then backs off to
  every 300 s. Left on disk they doubled the store (3.1 GB) and kept
  `db query` at 0.35 to 0.38 s and `db trio` at 0.66 s. The command
  therefore closes its session and waits in a new process, up to
  `--cleanup-wait` seconds (default 120). A rerun merges nothing and
  finishes the cleanup.
- Opening a store with many parts starts a chDB background merge at
  once. On a 3,202-sample chr22 store with 3 trio members' 0/0 calls kept
  (119,352,757 genotypes rows, 112 parts) it merged 98 parts in about
  120 s. `OPTIMIZE ... FINAL` waits 120 s for such a merge, then
  declines without an error, which left 103 parts before the command
  learned to wait. It waits for the table's running merges first (up to
  `--merge-wait` seconds, default 1800), retries a decline that names a
  running merge, and warns when a table is not merged or keeps more
  than one part per partition.
- Larger insert blocks give fewer parts at import (B with 4M-row blocks:
  15 parts) but raised import peak memory from 8.8 GB to 13.2 GB, so the
  import default stays and the merge is a separate, opt-in step.
- The tables are ReplacingMergeTree. A merge collapses rows sharing a
  sorting key; a store written by `db ingest` has none, and the command
  warns with the count if any rows go.
- DuckDB stores no parts. `db optimize` runs `CHECKPOINT` there and
  reports nothing to merge.

## Choosing For A Lab

For individual labs and core facilities, the practical default is:

- use chDB for normal local cohort work;
- use DuckDB when packaging constraints require it;
- share data as Parquet bundles, not backend directories;
- set `VCFCLICK_HOME` explicitly on shared workstations so users know
  where cohort data is stored.

### Ingesting a cohort of thousands of samples

For a cohort like A (3,202 samples), use `--workers 8` and no
`--keep-reference`. That run took 145 s on chDB and 160 s on DuckDB.

- Backend: the two ingest in about the same time now. chDB imported A's
  genotypes in 38 s against 23 s on DuckDB. The DuckDB store was 2.5 GB
  against 3.7 GB. Query speed on the finished store is a separate
  question that this table does not measure.
- `--workers`: going from 4 to 8 cut the chDB run from 234 s to 145 s.
  Each worker holds one batch of at most 250,000 rows. Both backends
  peaked at 12 to 13 GB on A, so plan for 16 GB of memory.
- `--keep-reference` stores every confident 0/0 call, so the genotypes
  table grows with samples times records. Use it only when the analysis
  needs proof that a sample is 0/0, as `db trio` de novo calls on a
  family VCF do. On the 3,202-sample chr22 20 to 36.3 Mb slice it adds
  about 808,600 rows per sample (1.45 billion for all trio members).
  `--keep-reference-samples IDS` stores them for the listed samples only:
  keeping the 3 members of one trio adds 2,434,657 rows (119,352,757
  genotype rows against 116,918,100 sparse).
- `--no-record-missing`: on the first 2,000 records of A, no-calls made
  1,110,997 `missing_genotypes` rows against 143,267 genotype rows.
  Pass the flag when `db popgen` is not needed, since popgen reads
  those rows.
- Disk: the staged Parquet files sit next to the store until the
  import ends. Their size was not measured; an earlier run of A on
  chDB filled a disk with 21 GB free during its genotypes import.
- Progress: `db ingest` logs staged records out of the total, the rate
  and an ETA at most every 5 s while it parses, then each table's
  import time.
