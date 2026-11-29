# Backends

vcfclick has one logical schema and two local storage engines:

- **chDB**: embedded ClickHouse engine. This is the default when `chdb`
  imports successfully and is the best fit for cohort-scale local
  work.
- **DuckDB**: embedded single-file engine. This is useful for
  Bioconda/conda environments, constrained installs, and lightweight
  local workflows.

Both backends expose the same main tables: `variants`, `genotypes`,
`samples`, and `ingestions`. Some operations are still chDB-first,
especially `vcfclick db stats`, because it uses ClickHouse-specific
catalog and Map functions.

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

On macOS, `pyproject.toml` pins `chdb==4.2.0` and `chdb-core==26.5.0`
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
| **chdb-core 26.5.0** | **0** | **yes** |
| chdb-core 26.7.3 | 4 | no |

`chdb` 4.2+ ships no macOS wheel of its own — the engine comes from
`chdb-core` — and 4.2.0 is the matching Python package (4.2.1 hits an
unrelated circular import on Python 3.14; 4.3+ require a misaligned
core). Linux is unaffected and tracks `chdb>=4.1.8` as before.

**Lift the pin** once upstream links the string table aligned: drop the
two `sys_platform == 'darwin'` entries from `pyproject.toml`.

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

Current caveat: `vcfclick db stats` is not yet implemented for DuckDB.
Use `vcfclick db info` for basic counts.

DuckDB lets one process open a database file at a time. A command that
finds the file held by another `vcfclick` process waits up to 60 seconds
for it, then stops with `Error: the database 'study' is in use by process
N`. Set `VCFCLICK_DUCKDB_LOCK_WAIT` to the number of seconds to wait (`0`
fails at once). Two commands on one database still run one after the
other: the second starts when the first exits.

`vcfclick db query --format` prints the same bytes on DuckDB as on chDB
for `JSON`, `JSONCompact`, `JSONEachRow`, `TSV` (`TabSeparated`),
`TSVWithNames`, `CSV` and `CSVWithNames`. Three parts differ:

- a type name in `meta` has no `Nullable(...)` or `LowCardinality(...)`
  wrapper (`Float32` where chDB says `Nullable(Float32)`);
- `statistics` holds `elapsed` only, with no `rows_read` or `bytes_read`;
- there is no `rows_before_limit_at_least`.

`PrettyCompact`, `Pretty` and `Vertical` print a plain approximation of
chDB's box tables. DuckDB supports only these formats and the seven
above. Any other name fails with `Format X is not supported on the DuckDB
backend`, including formats chDB prints (`Markdown`, `Values`, `TSVRaw`,
`JSONStrings`, ...).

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
Parquet to INSERT step. The machine ran other jobs during the A runs
(load average 13 to 62), so A times can be off by a factor of up to 1.7.

| Data | Backend | Workers | Wall | Parse | Import | Store | Peak RSS |
|---|---|---|---|---|---|---|---|
| B | DuckDB | 4 | 63 s | 46 s | 16 s | 720 MB | 4.2 GB |
| B | chDB | 4 | 87 s | 39 s | 47 s | 2.2 GB | 4.1 GB |
| A | DuckDB | 4 | 620 s | 575 s | 42 s | 2.5 GB | 10.1 GB |
| A | chDB | 4 | 609 s | 327 s | 280 s | 6.1 GB | 5.3 GB |
| A | DuckDB | 8 | 319 s | 243 s | 74 s | 2.5 GB | 10.0 GB |
| A | chDB | 8 | 492 s | 205 s | 284 s | 5.1 GB | 5.3 GB |

- The genotypes table decides the import time. On A it took 23 to 33 s
  on DuckDB and 250 to 260 s on chDB.
- Parse does the same work on both backends. The A parse times differ
  because of the machine load, not the backend.
- Before the Unreleased changes, B took 110 s on DuckDB and 149 s on
  chDB on a quiet machine. An earlier benchmark reported 1,076 s for B
  on DuckDB at load average 17 to 32, and runs of A stopped after 30 to
  51 min.

## Choosing For A Lab

For individual labs and core facilities, the practical default is:

- use chDB for normal local cohort work;
- use DuckDB when packaging constraints require it;
- share data as Parquet bundles, not backend directories;
- set `VCFCLICK_HOME` explicitly on shared workstations so users know
  where cohort data is stored.

### Ingesting a cohort of thousands of samples

For a cohort like A (3,202 samples), ingest on DuckDB with
`--workers 8` and without `--keep-reference`. That run took 319 s.

- Backend: DuckDB imported A's genotypes in 23 to 33 s against 250 to
  260 s on chDB, and its store was 2.5 GB against 5.1 to 6.1 GB. Query
  speed on the finished store is a separate question that this table
  does not measure.
- `--workers`: going from 4 to 8 cut the DuckDB run from 620 s to 319 s.
  Each worker holds one batch of at most 250,000 rows. On DuckDB the
  main process peaked at 10 GB on A, so plan for 12 GB of memory or
  more.
- `--keep-reference` stores every confident 0/0 call, so the genotypes
  table grows with samples times records. Use it only when the analysis
  needs proof that a sample is 0/0, as `db trio` de novo calls on a
  family VCF do.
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
