# Interfaces: CLI JSON and Python use

The supported interface to vcfclick is the command line and the JSON it
prints. vcfclick is not a Python library in the way sgkit, Hail or
scikit-allel are. A few Python functions work when imported, and they
are listed under [Python use](#python-use), with no stability promise.
Everything else in the packages is internal and may change in any
release.

## CLI JSON

These commands print JSON. The desktop apps (`vcfclick-desktop`) and
scripts read it. The Output column lists the top-level keys. For
`db qc`, `db relatedness`, `db gene`, `db diff`, `db popgen` and
`preset`, this table is the only key list. The page in the last column
describes what the command computes.

| Command | Flag | Output | What it computes |
|---|---|---|---|
| `db query NAME SQL` | `--format JSON` (also `JSONCompact`, `JSONEachRow`) | engine JSON: `meta`, `data`, `rows`, `statistics` | [CLI.md](CLI.md#db-query), [BACKENDS.md](BACKENDS.md#duckdb) |
| `db diff NAME --cohort-a A --cohort-b B` | `--format JSON` | engine JSON, as `db query` | [CLI.md](CLI.md#db-diff) |
| `db families NAME` | `--format json` | `{ingest_id, families: [...], problems}` | [TRIO.md](TRIO.md#probands-and-db-families) |
| `db trio NAME` | `--format json` | one document per proband, `models`, `gates`, `trio` | [TRIO.md](TRIO.md#machine-readable-output) |
| `db segregate NAME` | `--format json` | one document per sibship | [TRIO.md](TRIO.md#json) |
| `db relatedness NAME` | `--format json` | list, one object per ingest: `ingest_id`, `mode`, `n_samples`, `n_sites`, `sites_used`, `span_bp`, `pass_only`, `markers`, `warning`, `pairs`, `pedigree_checks`, `sample_filter` | [QC.md](QC.md#relatedness) |
| `db qc NAME` | `--format json` | list, one object per sample: `ingest_id`, `sample_id`, `variants`, `het`, `hom_alt`, `het_hom_ratio`, `ti_tv`, `chrx_het_frac`, `inferred_sex`, `pedigree_sex`, `sex_mismatch`, `sites`, `no_calls`, `call_rate`, `call_rate_unavailable` | [QC.md](QC.md) |
| `db gene NAME SYMBOL` | `--format json` | `{gene, region, sql, columns, variants, row_count, truncated}` | [CLI.md](CLI.md#db-gene) |
| `db popgen summary/sfs/fst/windows` | `--format json` | per-population statistics | [POPGEN.md](POPGEN.md#output-conventions) |
| `db popgen pca NAME` | `--format json` | `{ingest_id, n_pcs, eigenvalues, variance_explained, ...}` | [POPGEN.md](POPGEN.md#pca) |
| `db optimize NAME` | `--format json` | `{db, backend, tables: [...], seconds}` | [CLI.md](CLI.md#db-optimize) |
| `preset list` / `preset show` / `preset validate` | `--format json` | preset objects | [PRESETS.md](PRESETS.md#the-file) |
| `annotations hpo-genes` | `--format json` | list of `{gene_symbol, n_terms, terms, score}` | [PHENOTYPE.md](PHENOTYPE.md#1-hpo-terms-to-a-gene-list) |

### What is stable

The desktop apps drive 10 commands as subprocesses: `db query --format
JSON`, `db create`, `db ingest` (with `--serial` and
`--keep-reference`), `db ped` (with `--proband`, `--father`,
`--mother`), `db families --format json`, `db trio --format json`,
`db relatedness --format json`, `db qc --format json`, `db gene
--format json` and `db export`. For these:

- JSON keys are only added. An existing key is never renamed, removed
  or retyped.
- Arguments and flags keep their names and meaning.
- `db trio` follows the stricter rules in
  [TRIO.md, Compatibility policy](TRIO.md#compatibility-policy): key
  order is fixed, and golden files pin the bytes.
- `db query --format JSON` prints the engine's document. Its `data` is
  the query result, so it changes when the SQL or the schema changes.
  Schema changes are additive ([SCHEMA.md](SCHEMA.md)).

The other JSON outputs in the table carry no stability promise. Their
keys may change in any release. Read them with a reader that ignores
unknown keys, and check the CHANGELOG on upgrade.

`tests/test_trio_contract.py` checks the `db trio` document on both
backends. `tests/goldens/` pins `db trio` and `db families`.

## Python use

The wheel installs 11 top-level packages: `annotations`, `benchmark`,
`cli`, `export`, `ingest`, `popgen`, `schema`, `storage`, `tui`,
`vcfclick_mcp` and `vcfclick_web`. There is no `vcfclick` package. The
names `storage`, `cli` and `ingest` can clash with other installed
packages, so use a separate virtual environment.

The 13 functions below take plain arguments, raise no Click
exceptions and call no `sys.exit`. The TUI, the web UI and the MCP
server use them. They may still change between 0.x releases.
`tests/test_public_api.py` fails when one of them is renamed or its
parameters change, so a change shows up in the CHANGELOG.

| Function | Returns |
|---|---|
| `storage.db.backend()` | `"chdb"` or `"duckdb"` |
| `storage.db.list_dbs()` | names of the databases under `VCFCLICK_HOME` |
| `storage.db.db_path(name=None)` | directory of a database |
| `storage.db.get_session(name=None)` | cached session for a database |
| `storage.db.get_readonly_session(name=None)` | the same session, locked against writes |
| `storage.db.close_session(name=None)` | closes the cached session |
| `storage.db.query_rows(sess, sql)` | rows as lists |
| `storage.db.query_json(sess, sql)` | `{meta, data, ...}` (JSONCompact) |
| `storage.sql_guard.is_read_only(sql, dialect=None)` | `True` only for a single statement that cannot write |
| `annotations.position_for_gene(symbol)` | `GeneRange` or `None` |
| `annotations.gene_at(chrom, pos)` | list of `GeneRange` |
| `annotations.clinvar_lookup(chrom, pos, ref, alt)` | `ClinVarRecord` or `None` |
| `annotations.gnomad_af(chrom, pos, ref, alt)` | `GnomadAF` or `None` |
| `annotations.db.coverage_at(chrom, pos)` | list of `CoverageBin`, one per dataset loaded |

Build the database with the CLI, then read it from Python. This runs as
written from a checkout of the repository:

```bash
export VCFCLICK_BACKEND=duckdb
vcfclick db create demo
vcfclick db ingest demo tests/fixtures/tiny.vcf.gz --cohort demo
```

```python
from storage.db import close_session, get_readonly_session, query_json, query_rows
from storage.sql_guard import is_read_only

sql = "SELECT chrom, pos, ref, alt FROM variants ORDER BY pos"
assert is_read_only(sql)
sess = get_readonly_session("demo")
for chrom, pos, ref, alt in query_rows(sess, sql):
    print(chrom, pos, ref, alt)
print("genotypes:", query_json(sess, "SELECT count(*) FROM genotypes")["data"][0][0])
close_session("demo")
```

It prints:

```text
chr1 100 A G
chr1 250 C T
chr1 500 G A
chr1 750 T C
chr1 900 A T
genotypes: 10
```

`genotypes` holds 10 rows for 15 calls because hom-ref calls are not
stored ([SCHEMA.md](SCHEMA.md#common-query-patterns)).

### Traps

- chDB runs one embedded server per process, bound to the first
  database it opens. A second database in the same process fails or
  hangs. Use DuckDB (`VCFCLICK_BACKEND=duckdb`), or one subprocess per
  database.
- `VCFCLICK_HOME` and `VCFCLICK_BACKEND` are read on every call, so a
  change to `os.environ` after import applies to the next call. Unset,
  `VCFCLICK_HOME` is `~/.vcfclick`, and the backend is chDB when it can
  be imported, else DuckDB.
- `name=None` falls back to `VCFCLICK_DB_NAME`. With neither set,
  `db_path` returns `VCFCLICK_DB`, read on every call, or `.chdb` in
  the working directory at import time. An `os.chdir` after import
  does not move that fallback.
- `get_session` creates the directory of a database that does not
  exist and applies no schema. Create databases with `vcfclick db
  create`.
- An open session holds a lock (a file lock on DuckDB, a directory lock
  on chDB). Another process cannot open the database until
  `close_session` runs or the process exits.
- `get_readonly_session` locks the cached session for its lifetime.
  `get_session` in the same process then returns the locked session.
  Call `close_session` first to get a writable one.
- A chDB open that takes over 60 s stops the process with SIGKILL
  (`VCFCLICK_CHDB_OPEN_TIMEOUT`, [BACKENDS.md](BACKENDS.md)).
- The `annotations` functions read the DuckDB store at
  `VCFCLICK_ANNOTATIONS_DB` (default `annotations/annotations.duckdb`
  in the package directory), whatever the variant backend. With no
  store they return `None` or an empty list.
