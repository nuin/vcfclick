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

Measured on a 16-core Mac (macOS) with 4 workers, on 1000 Genomes chr22.
Dataset B has 100 samples and 625,481 records and was ingested with
`--keep-reference`. Dataset A has 3,202 samples and 2,204,789 records and
was ingested with default flags. Parse is the VCF to Parquet step, which
is the same for both backends. Import is the Parquet to INSERT step.

| Data | Backend | Flags | Workers | Wall | Parse | Import | Store | Peak RSS |
|---|---|---|---|---|---|---|---|---|
| B | DuckDB | `--keep-reference` | 4 | 110 s | 95.0 s | 13.9 s | 720 MB | 4.1 GB |
| B | chDB | `--keep-reference` | 4 | 149 s | 96.1 s | 52.0 s | 2.2 GB | 3.3 GB |
| A | DuckDB | default | 4 | 644 s | 583 s | 61.0 s | 2.5 GB | not measured |
| A | chDB | default | 4 | failed | not measured | not measured | not measured | not measured |

- The A import on DuckDB took 28.7 s for variants, 22.6 s for genotypes
  and 9.7 s for missing_genotypes. A parsed at 3,780 records/s.
- The A run on chDB failed because the disk filled during the genotypes
  import. Disk space was 74 GB free afterwards.
- The B rows ran on the code before the parse speedups in the
  Unreleased changelog. The A DuckDB row ran with part of them.
- An earlier benchmark reported 1,076 s for B on DuckDB. That machine
  ran at load average 17 to 32 alongside other tools.

## Choosing For A Lab

For individual labs and core facilities, the practical default is:

- use chDB for normal local cohort work;
- use DuckDB when packaging constraints require it;
- share data as Parquet bundles, not backend directories;
- set `VCFCLICK_HOME` explicitly on shared workstations so users know
  where cohort data is stored.

### Ingesting a cohort of thousands of samples

For 3,202 samples, ingest on DuckDB and leave `--keep-reference` off.

- Backend: DuckDB imported B in 13.9 s against 52.0 s on chDB, with a
  720 MB store against 2.2 GB. A finished on DuckDB in 644 s and did not
  finish on chDB. Query speed on the finished store is a separate
  question and this table does not measure it.
- `--keep-reference` stores every confident 0/0 call, so the genotypes
  table grows with samples times records. Use it only when the analysis
  reads hom-ref calls. A ran without it and stored 2.5 GB.
- `--workers`: all runs used 4. Parse was 583 s of 644 s on A, so it is
  the step that more workers could shorten. Other worker counts were not
  measured.
- `--no-record-missing`: on 2,000 A records, no-calls made 1,110,997
  `missing_genotypes` rows against 143,267 genotype rows. Pass the flag
  only when `db popgen` is not needed, since popgen reads those rows.
- Disk: expect the store (2.5 GB for A on DuckDB) plus the Parquet
  staging files. Staging size was not measured. Keep tens of GB free,
  because the A run on chDB ran out of disk during import.
- Progress: `db ingest` prints a progress line with an ETA at most every
  5 s while it parses, then logs each table as it imports.
