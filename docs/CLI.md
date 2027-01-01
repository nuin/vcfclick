# CLI reference

Every `vcfclick` command, with a one-line summary, an example, and its full option list (verbatim from `--help`). Commands are grouped by task; deeper how-to guides are linked where they exist.

Run `vcfclick --help` or `vcfclick <command> --help` any time for the same information at the terminal. The terminal UI, web UI, and benchmark commands need their optional extras (`vcfclick[tui]`, `[web]`, `[benchmark]`).

Which JSON outputs are stable for scripts, and the few Python functions usable as is, are in [API.md](API.md).

## Commands

- **Databases** — [`db create`](#db-create) · [`db list`](#db-list) · [`db info`](#db-info) · [`db path`](#db-path) · [`db rm`](#db-rm) · [`db query`](#db-query) · [`db stats`](#db-stats) · [`db diff`](#db-diff) · [`db gene`](#db-gene) · [`db optimize`](#db-optimize)
- **Ingesting variants** — [`db ingest`](#db-ingest) · [`db ingest-batch`](#db-ingest-batch) · [`merge`](#merge) · [`combine`](#combine) · [`liftover`](#liftover) · [`discover`](#discover)
- **Population genetics** — [`db panel`](#db-panel) · [`db popgen`](#db-popgen) ([`summary`](#db-popgen-summary) · [`sfs`](#db-popgen-sfs) · [`fst`](#db-popgen-fst) · [`windows`](#db-popgen-windows) · [`pca`](#db-popgen-pca))
- **Family / trio analysis** — [`db ped`](#db-ped) · [`db families`](#db-families) · [`db trio`](#db-trio) · [`db segregate`](#db-segregate) · [`db compare`](#db-compare) · [`db rank`](#db-rank) · [`db case`](#db-case) · [`db phase`](#db-phase) · [`db qc`](#db-qc) · [`db relatedness`](#db-relatedness)
- **Filter presets** — [`preset list`](#preset-list) · [`preset show`](#preset-show) · [`preset save`](#preset-save) · [`preset set` / `unset` / `edit` / `rename` / `rm`](#preset-set-unset-edit-rename-rm) · [`preset export` / `import`](#preset-export-import) · [`preset validate`](#preset-validate) · [`preset diff`](#preset-diff) · [`preset path`](#preset-path)
- **Benchmarking** — [`benchmark`](#benchmark) · [`benchmark-cohort`](#benchmark-cohort) · [`benchmark-rank`](#benchmark-rank) · [`benchmark-acmg`](#benchmark-acmg) · [`benchmark-emedgene`](#benchmark-emedgene)
- **Annotations** — [`annotations load`](#annotations-load) · [`annotations load-clinvar`](#annotations-load-clinvar) · [`annotations load-transcripts`](#annotations-load-transcripts) · [`annotations load-gnomad`](#annotations-load-gnomad) · [`annotations load-coverage`](#annotations-load-coverage) · [`annotations load-hgnc`](#annotations-load-hgnc) · [`annotations load-hpo`](#annotations-load-hpo) · [`annotations load-hpo-ontology`](#annotations-load-hpo-ontology) · [`annotations load-gene-disease`](#annotations-load-gene-disease) · [`annotations load-mondo-xref`](#annotations-load-mondo-xref) · [`annotations load-dosage`](#annotations-load-dosage) · [`annotations load-constraint`](#annotations-load-constraint) · [`annotations load-predictor`](#annotations-load-predictor) · [`annotations load-repeats`](#annotations-load-repeats) · [`annotations load-domains`](#annotations-load-domains) · [`annotations load-cspec`](#annotations-load-cspec) · [`annotations hpo-genes`](#annotations-hpo-genes) · [`annotations hpo-check`](#annotations-hpo-check) · [`annotations build-disease-ic`](#annotations-build-disease-ic) · [`annotations hpo-diseases`](#annotations-hpo-diseases) · [`annotations sources`](#annotations-sources) · [`annotations fetch-literature`](#annotations-fetch-literature)
- **Export & sharing** — [`db export`](#db-export) · [`db dump`](#db-dump) · [`db ingest-parquet`](#db-ingest-parquet) · [`db push`](#db-push) · [`db pull`](#db-pull)
- **Interactive UIs** — [`tui`](#tui) · [`web`](#web)

## Databases

One named database per cohort, under `~/.vcfclick` (or `$VCFCLICK_HOME`). See the [User guide](USER_GUIDE.md).

### db create

Create an empty database with the vcfclick schema.

```bash
vcfclick db create trio
```

<details><summary>options</summary>

```
Usage: vcfclick db create [OPTIONS] NAME

  Create a new empty database with the vcfclick schema applied.

Options:
  --help  Show this message and exit.
```

</details>

### db list

List all named databases.

```bash
vcfclick db list
```

<details><summary>options</summary>

```
Usage: vcfclick db list [OPTIONS]

  List all named databases.

Options:
  --help  Show this message and exit.
```

</details>

### db info

Row counts, ingestions, and metadata for a database.

```bash
vcfclick db info trio
```

<details><summary>options</summary>

```
Usage: vcfclick db info [OPTIONS] NAME

  Show metadata about a database (row counts, ingestions, size).

Options:
  --help  Show this message and exit.
```

</details>

### db path

Print a database's on-disk path (no existence check).

```bash
vcfclick db path trio
```

<details><summary>options</summary>

```
Usage: vcfclick db path [OPTIONS] NAME

  Print the on-disk path of a named database (no checks).

Options:
  --help  Show this message and exit.
```

</details>

### db rm

Permanently delete a database and all its data.

```bash
vcfclick db rm --yes trio
```

<details><summary>options</summary>

```
Usage: vcfclick db rm [OPTIONS] NAME

  Permanently delete a named database and all its data.

Options:
  --yes   Confirm the action without prompting.
  --help  Show this message and exit.
```

</details>

### db query

Run SQL against a database and print the result. See [SCHEMA.md](SCHEMA.md).

```bash
vcfclick db query trio "SELECT count() FROM variants"
```

These formats print byte for byte on DuckDB, with the exceptions
listed in [BACKENDS.md](BACKENDS.md#duckdb): `JSON`,
`JSONCompact`, `JSONEachRow` (`JSONLines`, `NDJSON`), the `JSONStrings`,
`JSONCompactStrings`, `JSONColumns` and `JSONCompactEachRow` families,
`JSONObjectEachRow`, `TSV`, `TSVRaw`, `CSV` and their `WithNames` /
`WithNamesAndTypes` forms, `Values`, `Markdown`, `SQLInsert`, `XML` and
`Null`. `Pretty`, `PrettyCompact` and `Vertical` print a plain
approximation on DuckDB. An unknown format name is an error. On DuckDB,
binary formats (`Parquet`, `Arrow`, `Native`, `RowBinary`, ...),
template formats (`Template`, `CustomSeparated`), `TSKV` and the
`PrettyJSONEachRow` and other `Pretty` variants are an error too,
though chDB prints them.
An SQL error exits 1 and prints `Error: ` and the engine's message on
stderr.

<details><summary>options</summary>

```
Usage: vcfclick db query [OPTIONS] NAME SQL

  Run a SQL query against a named database and print the result.

Options:
  --format TEXT  chDB output format (PrettyCompact, JSON, CSV, TSV, Vertical,
                 ...).  [default: PrettyCompact]
  --help         Show this message and exit.
```

</details>

### db stats

Schema-population stats for an ingested cohort (chDB backend).

```bash
vcfclick db stats trio
```

<details><summary>options</summary>

```
Usage: vcfclick db stats [OPTIONS] NAME

  Schema-population stats for an ingested cohort.

Options:
  --top INTEGER  Show at most TOP overflow-Map keys per table.  [default: 20]
  --help         Show this message and exit.
```

</details>

### db diff

Per-variant allele-frequency comparison across two cohorts.

```bash
vcfclick db diff trio --cohort-a A --cohort-b B
```

<details><summary>options</summary>

```
Usage: vcfclick db diff [OPTIONS] NAME

  Per-variant allele-frequency comparison across two cohorts.

Options:
  --cohort-a TEXT  First cohort name (as stored on samples.cohort).
                   [required]
  --cohort-b TEXT  Second cohort name.  [required]
  --top INTEGER    Limit to the top N variants by absolute AF difference. 0 =
                   no limit.  [default: 50]
  --format TEXT    chDB output format (PrettyCompact, JSON, CSV, TSV, ...).
                   [default: PrettyCompact]
  --help           Show this message and exit.
```

</details>

### db gene

Every variant in a gene (HGNC symbol), with how many samples carry it and how many are homozygous. Needs gene coordinates loaded once with [`annotations load`](#annotations-load); `chr17` and `17` naming both match. The gene may also be an Ensembl gene id and, after [`annotations load-hgnc`](#annotations-load-hgnc), a previous symbol, an alias, an HGNC or Entrez id, as for `db trio --genes`; `db export --gene` and `db popgen --gene` take the same tokens.

```bash
vcfclick db gene brca_cohort BRCA1
vcfclick db gene brca_cohort BRCA1 --flank 5000 --format tsv > brca1_variants.tsv
```

<details><summary>options</summary>

```
Usage: vcfclick db gene [OPTIONS] NAME SYMBOL

  Variants in a gene (by HGNC symbol), with carrier and hom-alt counts.

Options:
  --flank INTEGER            Extend the gene by this many bp on each side.
                             [default: 0]
  --limit INTEGER            At most this many variants.  [default: 500]
  --format [table|json|tsv]  [default: table]
  --help                     Show this message and exit.
```

</details>

### db optimize

Merge each table's data parts into one per partition (chDB). Every chDB
command is a new process that attaches each part at start-up, about 8 ms a
part, and a parallel ingest leaves many (57 genotypes parts on a 100-sample
chr22 store). Run it once after the last ingest; numbers are in
[BACKENDS.md](BACKENDS.md#part-count-and-db-optimize).

```bash
vcfclick db optimize trio
vcfclick db optimize trio --table genotypes --format json
```

- A table already at one part per partition, or empty, is not rewritten.
- Opening a store with many parts starts a chDB background merge, and
  chDB declines `OPTIMIZE ... FINAL` after waiting 120 s for it. The
  command first waits for the table's running merges, up to
  `--merge-wait` seconds (default 1800), and retries that decline.
  `merge_wait_seconds` is the time spent waiting. A table chDB still
  declines to merge, or that keeps more than one part per partition,
  gets a `warning:`.
- The tables are ReplacingMergeTree: a merge collapses rows sharing a
  sorting key. A normal store has none, so the row counts match. A
  difference is printed as a `warning:` on stderr and listed in `warnings`.
- chDB deletes the replaced parts from a background thread that runs 30
  to 40 s after a process opens the database. The command closes its
  session and waits in a new process, up to `--cleanup-wait` seconds.
  Parts left behind keep their disk space and slow every start; a rerun
  merges nothing and deletes them.
- On DuckDB there are no parts: it runs `CHECKPOINT`, `parts_*` and
  `partitions` are `null`, and `note` says there is nothing to merge.
- Refused (exit 1) while another process holds an ingest or schema lock
  on the database.

<details><summary>options</summary>

```
Usage: vcfclick db optimize [OPTIONS] NAME

  Merge the data parts of NAME's tables into one per partition.

  On chDB every command attaches each table part at start-up (about 8 ms a
  part), and a parallel ingest leaves many. Merging them makes later commands
  start faster; the merge rewrites the tables and can take minutes on a large
  store. On DuckDB it runs CHECKPOINT and reports nothing to merge. Refused
  while an ingest holds a lock on NAME.

Options:
  --table TEXT                Table to merge (repeatable). Default: every
                              table of the database.
  --merge-wait FLOAT RANGE    Seconds to wait, per table, for chDB's own
                              background merges on it to finish before merging
                              it. Opening a store with many parts starts one,
                              and chDB declines OPTIMIZE FINAL after 120 s
                              while it runs.  [default: 1800.0; x>=0]
  --cleanup-wait FLOAT RANGE  Seconds to wait after a merge for chDB to delete
                              the replaced parts from disk (it does so 30 to
                              40 s after a process opens the database; the
                              wait runs in a new process). Until deleted they
                              keep their disk space and slow every start. 0:
                              do not wait.  [default: 120.0; x>=0]
  --format [table|json]       json: {db, backend, tables: [{table,
                              parts_before, parts_after, partitions,
                              rows_before, rows_after, merged,
                              merge_wait_seconds, seconds}], seconds,
                              outdated_parts, cleanup_seconds, note,
                              warnings}.  [default: table]
  --help                      Show this message and exit.
```

</details>

## Ingesting variants

Get VCFs into a database. Multi-allelics are rejected unless `db ingest --split-multiallelic` is given or the VCF was decomposed first (`bcftools norm -m -`).

### db ingest

Ingest one normalized VCF into a database.

```bash
vcfclick db ingest trio joint.vcf.gz --cohort trio
```

`--keep-reference` stores the 0/0 calls of every sample. In a cohort of
thousands that is about 808,600 extra rows per sample on a 3,202-sample
chr22 slice (20 to 36.3 Mb). `--keep-reference-samples IDS` stores them for
the listed samples only (the trio members), so the same slice grows by
2,434,657 rows for three samples. Both are recorded per sample in
`samples.ref_rows_kept`, and `db trio`, `db segregate`, `db relatedness` and
`db export` read it per sample.

`--split-multiallelic` splits records with several ALTs into one row per ALT,
as `bcftools norm -m -any` does, on the serial and the parallel loader. For
ALT k of a record: GT keeps allele k as 1 and recodes every other called
allele (REF included) to 0, `.` stays `.`, phasing stays; Number=A values
take the k-th value; Number=R values take REF and the k-th ALT; Number=G
values (PL, GL) take the 0/0, 0/k and k/k entries (ploidy 1 and 2 only,
other counts become `.`). ID, QUAL, FILTER and Number=1 fields are copied.
Alleles are not trimmed or left-aligned (that needs `bcftools norm -f`). The
split goes to a temporary copy under the database directory, removed after
the ingest; the parallel loader bgzips and indexes it, so it needs `bgzip`
and `tabix` on PATH. `ingestions.vcf_path` keeps the path you gave. The
stored rows equal those of ingesting the `bcftools norm -m -any` output
(`tests/test_split_multiallelic.py`). Without the flag a multi-allelic
record is an error that names the bcftools command.

`--csq-gff FILE --fasta FILE` runs `bcftools csq` on the input (after
`--split-multiallelic`, when given) and ingests the annotated copy, so the
`consequences` table fills from `BCSQ` for a VCF that carries no
annotation. A GENCODE GFF3 works as downloaded; MANE Select transcripts get
`canonical = 1`. One flag without the other, or either with
`--no-record-consequences`, is a usage error (exit 2). A VCF that already
carries `CSQ`, `ANN` or `BCSQ` is refused. See
[Consequence annotation](CONSEQUENCES.md#annotate-at-ingest).

```bash
vcfclick db ingest cohort cohort.vcf.gz --keep-reference-samples CHILD,FATHER,MOTHER
vcfclick db ingest cohort cohort.vcf.gz --keep-reference-samples @trio_members.txt
```

Timings, store sizes and advice for cohorts of thousands of samples are in
[Ingest Time](BACKENDS.md#ingest-time).
On chDB, run [`db optimize`](#db-optimize) after the last ingest: the
parallel import leaves many table parts, and each one adds to the start-up
time of every later command.

<details><summary>options</summary>

```
Usage: vcfclick db ingest [OPTIONS] NAME VCF_PATH

  Ingest a (normalised) VCF into a named database.

Options:
  --cohort TEXT                   Cohort label this VCF belongs to.  [default:
                                  default]
  --ingest-id TEXT                Stable upload identifier (UUID4 if omitted).
                                  Reuse to replace prior data.
  --workers INTEGER               Parallel worker processes for ingestion.
                                  [default: 4]
  --serial                        Use the single-process serial ingester
                                  instead of parallel.
  --keep-reference                Also store confident hom-reference (0/0)
                                  genotype calls, not just non-reference.
                                  Needed for defensible trio de-novo analysis
                                  (a parent must be provably 0/0, not merely
                                  absent). Stores more rows — use for
                                  trios/families from a joint-called VCF, not
                                  large cohorts. No-calls (./.) are still not
                                  stored as genotypes (see --record-missing).
  --keep-reference-samples IDS    Store hom-reference (0/0) calls for these
                                  samples only; every other sample stays
                                  sparse. IDS is a comma-separated list of
                                  sample ids, or @FILE with one id per line;
                                  repeat the option to add more. Use it for
                                  the trio members of a large cohort: de novo
                                  needs the parents' 0/0 rows, and keeping
                                  three samples costs about 2.4 M rows on a
                                  3,202-sample chromosome slice, where --keep-
                                  reference costs about 808,600 rows per
                                  sample. An id the VCF does not carry is an
                                  error. Exclusive with --keep-reference.
  --record-missing / --no-record-missing
                                  Record each fully missing call (./.) in the
                                  missing_genotypes table, so per-population
                                  called counts can be derived (needed by `db
                                  popgen` on cohorts with missing data). Per-
                                  site called counts on `variants` (n_called,
                                  an_called, ac_called) are always recorded.
                                  Adds one row per sample per site with a no-
                                  call (about samples x sites x missing rate),
                                  so on large cohorts with much missing data
                                  it can outgrow the genotypes table; skip it
                                  if you will not run `db popgen`.  [default:
                                  record-missing]
  --record-consequences / --no-record-consequences
                                  Parse the VEP CSQ, SnpEff ANN and bcftools
                                  csq BCSQ INFO fields into the consequences
                                  table (one row per entry for the variant's
                                  ALT; the raw string stays in info_extra
                                  either way). Annotate after `bcftools norm
                                  -m -`; see docs/CONSEQUENCES.md.  [default:
                                  record-consequences]
  --split-multiallelic            Split multi-allelic records (several ALTs)
                                  into one row per ALT while ingesting, as
                                  `bcftools norm -m -any` does: GT recoded per
                                  ALT (that ALT 1, every other allele 0),
                                  Number=A/R/G INFO and FORMAT values subset.
                                  Alleles are not trimmed or left-aligned.
                                  Without it a multi-allelic record is an
                                  error. Writes a temporary split copy of the
                                  VCF under the database directory; the
                                  parallel loader also needs bgzip and tabix
                                  on PATH.
  --csq-gff FILE                  Run `bcftools csq` with this GFF3 (Ensembl
                                  or GENCODE, plain or gzipped) and --fasta
                                  before parsing, so the consequences table
                                  fills from its BCSQ field; MANE Select
                                  transcripts get canonical = 1. Needs
                                  bcftools on PATH. A VCF that already carries
                                  CSQ, ANN or BCSQ is refused. See
                                  docs/CONSEQUENCES.md.
  --fasta FILE                    Reference FASTA for --csq-gff (indexed, or
                                  indexable by bcftools). A `chr` prefix that
                                  differs between the VCF, GFF3 and FASTA is
                                  reconciled.
  --phasing [auto|statistical|off]
                                  Which phased het calls record which
                                  haplotype carries the ALT
                                  (genotypes.alt_hap, read by `db trio
                                  --phase` and `db phase`). auto: a phased het
                                  with a FORMAT/PS phase-set id (read-backed
                                  phasing such as WhatsHap); nothing when the
                                  header declares GATK local phase tags (PGT,
                                  PID, HP). statistical: every phased het, PS
                                  or not (a file population-phased on this
                                  cohort: one block per chromosome). off:
                                  none.  [default: auto]
  --help                          Show this message and exit.
```

</details>

### db ingest-batch

Ingest many per-sample VCFs as one cohort (from a dir or manifest).

```bash
vcfclick db ingest-batch trio --from-dir vcfs/
```

<details><summary>options</summary>

```
Usage: vcfclick db ingest-batch [OPTIONS] NAME

  Ingest many per-sample VCFs into NAME as one cohort.

Options:
  --from-dir DIRECTORY            Ingest every *.vcf.gz under DIR. ingest_id
                                  is the filename stem.
  --manifest FILE                 TSV with required `vcf_path` column;
                                  optional `sample_id`/`ingest_id` and
                                  `cohort` columns override the defaults.
  --cohort TEXT                   Default cohort label. Required with --from-
                                  dir; used as the fallback for manifest rows
                                  that don't carry their own `cohort`.
  --record-missing / --no-record-missing
                                  Record fully missing calls (./.) in
                                  missing_genotypes (see `db ingest --help`).
                                  [default: record-missing]
  --record-consequences / --no-record-consequences
                                  Parse CSQ / ANN / BCSQ INFO fields into the
                                  consequences table (see `db ingest --help`).
                                  [default: record-consequences]
  --phasing [auto|statistical|off]
                                  Which phased het calls record
                                  genotypes.alt_hap, for every file (see `db
                                  ingest --help`).  [default: auto]
  --help                          Show this message and exit.
```

</details>

### merge

Merge per-sample VCFs into one joint VCF (needs bcftools).

```bash
vcfclick merge a.vcf.gz b.vcf.gz -o joint.vcf.gz
```

`--multiallelic` passes a `bcftools merge -m` mode. The default, `none`,
keeps records split one ALT per line, so the output can be ingested as it is
(`db ingest` rejects multi-allelic sites).

### combine

Combine callers' call sets with `set=` provenance (GATK3 CombineVariants). `--gatk3` reproduces GATK 3.8-1 `CombineVariants` record for record. See [COMBINE.md](COMBINE.md).

```bash
vcfclick combine gatk.vcf dv.vcf -o out.vcf --name gatk --name dv

# GATK 3.8-1: --genotypemergeoption UNSORTED --mergeInfoWithMaxAC --minimumN 2
vcfclick combine --gatk3 fb.vcf gatk.vcf gatk3.vcf octopus.vcf -o merged.vcf \
    --reference ref.fasta --name freebayes --name gatk --name gatk3 --name octopus \
    --genotype-merge unsorted --merge-info-with-max-ac --min-callsets 2
```

<details><summary>options</summary>

```
Usage: vcfclick combine [OPTIONS] VCFS...

  Combine two or more VCF call sets into one, with set= provenance.

  Inputs are unionized by (chrom, pos, ref, alt); a sample shared across
  inputs is resolved by PRIORITY (input order, highest first). Output carries
  GT + GQ/DP/AD from the priority source, plus a set= INFO field.

  Opt-in GATK CombineVariants parity (defaults keep current behaviour):
  --pass-only, --count-by site, --reference (split + normalize internally, so
  raw multi-allelic/padded inputs combine with no bcftools step), and --carry-
  info (carry QUAL/FILTER/INFO from the priority input).

  --gatk3 reproduces GATK 3.8-1 CombineVariants exactly (see docs/COMBINE.md
  for the equivalent of `--genotypemergeoption UNSORTED --mergeInfoWithMaxAC
  --minimumN 2`).

Options:
  -o, --out FILE                  Output combined VCF path (.vcf or .vcf.gz).
                                  [required]
  --name TEXT                     Set name for an input (repeat once per
                                  input, in order). Default: derived from each
                                  filename.
  --min-callsets INTEGER          Keep only sites present in at least this
                                  many inputs (consensus filter).  [default:
                                  1]
  --pass-only                     Count only PASS calls toward --min-callsets;
                                  a filtered input is still named
                                  filterIn<name> in set= (GATK convention).
                                  FILTER '.' counts as PASS.
  --count-by [allele|site]        Count inputs by exact allele (default) or by
                                  position. 'site' keeps every allele at a
                                  position counted by enough inputs (GATK
                                  --minimumN).  [default: allele]
  --reference FILE                Reference FASTA. Split multi-allelics and
                                  left-align/trim internally (the bcftools
                                  norm -m - -f equivalent) instead of
                                  refusing. Needs pyfaidx
                                  (vcfclick[benchmark]).
  --atomize                       Split complex alleles into primitives (SNPs
                                  + one indel) after left-alignment, so a
                                  caller packing substitutions into one record
                                  converges with one that emits them
                                  separately. Requires --reference.
  --carry-info                    Carry QUAL, FILTER, and INFO (plus their
                                  header lines) from the highest-priority
                                  input that called each allele.
  --genotype-merge [prioritize|unsorted|uniquify|require-unique]
                                  Genotype of a sample present in several
                                  inputs. 'prioritize' takes the first input
                                  with a non-missing call (a ./. does not
                                  win). 'unsorted' is GATK3 UNSORTED: the
                                  first input that has the sample wins, even
                                  with ./. (identical to GATK3 PRIORITIZE in
                                  input order). With --gatk3 only: 'uniquify'
                                  keeps every input's samples as separate
                                  columns named SAMPLE.INPUTNAME (GATK
                                  UNIQUIFY); 'require-unique' stops when two
                                  records merged at one position carry the
                                  same sample (GATK REQUIRE_UNIQUE).
                                  [default: prioritize]
  --merge-info-with-max-ac        Take INFO (and with the normalising engine
                                  QUAL and FILTER) from the input with the
                                  highest INFO AC for the allele; the first
                                  input wins a tie (GATK3
                                  --mergeInfoWithMaxAC). Implies --carry-info
                                  without --gatk3.
  --gatk3                         Reproduce GATK 3.8-1 CombineVariants record
                                  for record: no normalisation (records merge
                                  by position and exact alleles), records
                                  counted and split by type as GATK does,
                                  GATK's QUAL/FILTER/ID/INFO/AC/AF/AN/set
                                  rules and header merge. --min-callsets is
                                  then GATK --minimumN (records at the
                                  position, minus filtered ones). --reference
                                  only supplies contig order and ##contig
                                  lines.
  --filtered-are-uncalled         With --gatk3: treat filtered records as
                                  uncalled (GATK -filteredAreUncalled): they
                                  are left out of the merge. Filtered records
                                  never count toward --min-callsets, with or
                                  without this flag.
  --priority TEXT                 With --gatk3 and --genotype-merge
                                  prioritize: comma-separated input names,
                                  highest priority first (GATK -priority).
                                  Default: input order.
  --filtered-records-merge [keep-if-any-unfiltered|keep-unconditional]
                                  With --gatk3: FILTER of records merged at
                                  one position (GATK
                                  --filteredRecordsMergeType). 'keep-if-any-
                                  unfiltered': PASS when any record is
                                  unfiltered, else the union. 'keep-
                                  unconditional': always the union of the
                                  filters. KEEP_IF_ALL_UNFILTERED is not
                                  offered.  [default: keep-if-any-unfiltered]
  --multiple-alleles-merge [by-type|mix-types]
                                  With --gatk3: 'by-type' writes one record
                                  per variant type at a position; 'mix-types'
                                  merges every record at the position into one
                                  (GATK --multipleAllelesMergeType).
                                  [default: by-type]
  --minimal-vcf                   With --gatk3: GATK -minimalVCF. INFO keeps
                                  only set=; each genotype keeps GT, GQ and FT
                                  (AD, DP, PL and other FORMAT fields are
                                  dropped).
  --exclude-non-variants          With --gatk3: GATK -env /
                                  --excludeNonVariants. Drop merged records in
                                  which no sample carries a called non-
                                  reference allele (this includes records
                                  without genotype columns).
  --help                          Show this message and exit.
```

</details>

### liftover

Lift a GRCh37 (hg19, b37) VCF to GRCh38 offline, through a UCSC chain file you supply and an indexed GRCh38 FASTA. The output is sorted, bgzipped and tabix-indexed, with GRCh38 `##contig` lines from the FASTA index and a `##vcfclick_liftover` line (chain sha256, counts). Stdout prints totals per reason only; rejected records go only to `--reject`. A GRCh38 header is refused; a header whose contig lengths name no build needs `--assume-grch37`. Multi-allelic input is refused (`bcftools norm -m -` first). `-o` or `--reject` inside a git checkout is refused without `--force`. `--format json` prints a byte-stable summary (`vcfclick-liftover/1`). SIGTERM and SIGHUP remove the work directory beside `-o`; a SIGKILLed run's directory is removed by the next run into it. See [LIFTOVER.md](LIFTOVER.md).

```bash
vcfclick liftover case.vcf.gz --chain hg19ToHg38.over.chain.gz --fasta GRCh38.fa \
    -o ~/lifted/case.grch38.vcf.gz --reject ~/lifted/case.rejects.vcf.gz
```

<details><summary>options</summary>

```
Usage: vcfclick liftover [OPTIONS] VCF

  Lift a GRCh37 VCF to GRCh38. A record lifts when every base it needs lies in
  one ungapped block of one chain and its REF equals the GRCh38 FASTA there;
  minus-strand records are reverse-complemented and re-anchored. INFO and
  FORMAT are not edited (bcftools sort re-prints numbers: 0.10 as 0.1). Multi-
  allelic input is refused (bcftools norm -m - first). Prints totals per
  reason only.

Options:
  --chain FILE          UCSC chain file, GRCh37 to GRCh38
                        (hg19ToHg38.over.chain[.gz]).  [required]
  --fasta FILE          Indexed GRCh38 FASTA: the REF check and the minus-
                        strand anchors.  [required]
  -o, --out FILE        The lifted VCF (.vcf.gz: bgzipped, sorted, tabix-
                        indexed).  [required]
  --reject FILE         Also write the records that did not lift (.vcf.gz,
                        GRCh37, INFO LIFTOVER_REJECT names the reason). Holds
                        case data.
  --assume-grch37       Lift an input whose ##contig lengths name no build.
  --force               Write inside a git checkout.
  --format [text|json]  Stdout: totals as text, or the JSON summary.
                        [default: text]
  --help                Show this message and exit.
```

</details>

### discover

Report which VCF fields land in typed columns vs the overflow map.

```bash
vcfclick discover calls.vcf.gz
```

## Population genetics

Per-population diversity, neutrality tests, site-frequency spectra and F_ST, computed from a database. See [POPGEN.md](POPGEN.md) for definitions, filters and the choices made.

### db panel

Load a sample -> population panel (1000 Genomes `.panel` format, or any TSV/CSV with a header).

```bash
vcfclick db panel kg integrated_call_samples_v3.20130502.ALL.panel
```

<details><summary>options</summary>

```
Usage: vcfclick db panel [OPTIONS] NAME PANEL_PATH

  Load a sample -> population panel into NAME.

  Reads the 1000 Genomes panel format (sample, pop, super_pop, gender; tab-
  separated with a header) as is, or any TSV/CSV with a header — columns are
  matched by name, or named with the --*-col options. A panel replaces the
  whole labelling of each ingestion it applies to, so samples it does not list
  end up unlabelled.

Options:
  --ingest-id TEXT      Apply the panel to this ingestion only (default: every
                        ingestion that contains each sample).
  --sample-col TEXT     Sample-id column name.
  --pop-col TEXT        Population column name.
  --super-pop-col TEXT  Super-population column name (optional).
  --sex-col TEXT        Sex/gender column name (optional).
  --help                Show this message and exit.
```

</details>

### db popgen

Group of population-genetics subcommands. They share the scope, site-filter, grouping, polarisation and output options; each analyses one ingestion.

<details><summary>options</summary>

```
Usage: vcfclick db popgen [OPTIONS] COMMAND [ARGS]...

  Population-genetics statistics (θ, π, Tajima's D, SFS, F_ST).

Options:
  --help  Show this message and exit.

Commands:
  fst      Pairwise Hudson F_ST between groups (Bhatia et al.
  pca      Principal components (plink2 --pca model) of the SNV genotype...
  sfs      Per group site-frequency spectrum, projected for missing data.
  summary  Per group: S, θ_W, π, Tajima's D, Fay & Wu's H, Ho/He/F.
  windows  Sliding-window S, θ_W, π, Tajima's D per group (+ F_ST).
```

</details>

### db popgen summary

Per group: S, θ_W, π, Tajima's D, normalised Fay & Wu's H, Ho/He/F.

```bash
vcfclick db popgen summary kg --by super_population
```

<details><summary>options</summary>

```
Usage: vcfclick db popgen summary [OPTIONS] NAME

  Per group: S, θ_W, π, Tajima's D, Fay & Wu's H, Ho/He/F.

Options:
  --project INTEGER RANGE         SFS projection size in haplotypes (default:
                                  the smallest number of called haplotypes at
                                  any retained site, per group).  [x>=2]
  --ingest-id TEXT                Ingestion to analyse (required when NAME has
                                  several).
  --region TEXT                   chr, chr:pos or chr:start-end (repeatable).
  --gene TEXT                     Restrict to a gene (needs `vcfclick
                                  annotations load`).
  --by [population|super_population|all]
                                  Grouping. Falls back to one group 'all' when
                                  no panel is loaded for the ingestion.
                                  [default: population]
  --include-indels                Also use biallelic indels (default:
                                  biallelic SNVs only).
  --pass-only / --all-filters     Keep only sites whose FILTER is PASS or
                                  missing.  [default: pass-only]
  --min-call-rate FLOAT RANGE     Minimum call rate a site needs in EVERY
                                  group.  [default: 0.9; 0<=x<=1]
  --maf FLOAT RANGE               Minimum cohort-wide minor-allele frequency
                                  (0 keeps monomorphic sites, which θ per site
                                  needs).  [default: 0.0; 0<=x<=0.5]
  --ancestral [aa|aa-high|ref|none]
                                  Polarisation: INFO/AA at any confidence
                                  (aa), high-confidence only (aa-high), REF as
                                  ancestral (ref), or folded statistics only
                                  (none). Default: aa when any site carries
                                  INFO/AA, else none.
  --include-sex-chroms            Add chrX and chrY. Ploidy per sample comes
                                  from its sex: males are haploid on non-PAR X
                                  and on Y, PAR is diploid, females are left
                                  out of Y. Samples of unknown sex are left
                                  out of X and Y.
  --sex-source [auto|pedigree|inferred]
                                  Where --include-sex-chroms takes sex from:
                                  the pedigree (`db ped`), the chrX
                                  heterozygosity `db qc` uses, or auto
                                  (pedigree first, inference for the rest).
                                  [default: auto]
  --build [auto|GRCh37|GRCh38]    Genome build for the X and Y PAR (--include-
                                  sex-chroms). auto uses GRCh38 when a chrX
                                  position exceeds the GRCh37 chrX length.
                                  [default: auto]
  --allow-untracked               Compute even when the ingestion has no
                                  missing-call tracking (ingested before it
                                  existed, or with --no-record-missing).
                                  Output then says missing_data_tracked:
                                  false.
  --format [table|tsv|json]       [default: table]
  --help                          Show this message and exit.
```

</details>

### db popgen sfs

Per group folded (and, when polarised, unfolded) SFS, projected to a common sample size for missing data.

```bash
vcfclick db popgen sfs kg --project 20 --format json
```

<details><summary>options</summary>

```
Usage: vcfclick db popgen sfs [OPTIONS] NAME

  Per group site-frequency spectrum, projected for missing data.

Options:
  --project INTEGER RANGE         SFS projection size in haplotypes (default:
                                  the smallest number of called haplotypes at
                                  any retained site, per group).  [x>=2]
  --ingest-id TEXT                Ingestion to analyse (required when NAME has
                                  several).
  --region TEXT                   chr, chr:pos or chr:start-end (repeatable).
  --gene TEXT                     Restrict to a gene (needs `vcfclick
                                  annotations load`).
  --by [population|super_population|all]
                                  Grouping. Falls back to one group 'all' when
                                  no panel is loaded for the ingestion.
                                  [default: population]
  --include-indels                Also use biallelic indels (default:
                                  biallelic SNVs only).
  --pass-only / --all-filters     Keep only sites whose FILTER is PASS or
                                  missing.  [default: pass-only]
  --min-call-rate FLOAT RANGE     Minimum call rate a site needs in EVERY
                                  group.  [default: 0.9; 0<=x<=1]
  --maf FLOAT RANGE               Minimum cohort-wide minor-allele frequency
                                  (0 keeps monomorphic sites, which θ per site
                                  needs).  [default: 0.0; 0<=x<=0.5]
  --ancestral [aa|aa-high|ref|none]
                                  Polarisation: INFO/AA at any confidence
                                  (aa), high-confidence only (aa-high), REF as
                                  ancestral (ref), or folded statistics only
                                  (none). Default: aa when any site carries
                                  INFO/AA, else none.
  --include-sex-chroms            Add chrX and chrY. Ploidy per sample comes
                                  from its sex: males are haploid on non-PAR X
                                  and on Y, PAR is diploid, females are left
                                  out of Y. Samples of unknown sex are left
                                  out of X and Y.
  --sex-source [auto|pedigree|inferred]
                                  Where --include-sex-chroms takes sex from:
                                  the pedigree (`db ped`), the chrX
                                  heterozygosity `db qc` uses, or auto
                                  (pedigree first, inference for the rest).
                                  [default: auto]
  --build [auto|GRCh37|GRCh38]    Genome build for the X and Y PAR (--include-
                                  sex-chroms). auto uses GRCh38 when a chrX
                                  position exceeds the GRCh37 chrX length.
                                  [default: auto]
  --allow-untracked               Compute even when the ingestion has no
                                  missing-call tracking (ingested before it
                                  existed, or with --no-record-missing).
                                  Output then says missing_data_tracked:
                                  false.
  --format [table|tsv|json]       [default: table]
  --help                          Show this message and exit.
```

</details>

### db popgen fst

Pairwise Hudson F_ST (ratio of averages), overall and optionally per window.

```bash
vcfclick db popgen fst kg --window 1000000
```

<details><summary>options</summary>

```
Usage: vcfclick db popgen fst [OPTIONS] NAME

  Pairwise Hudson F_ST between groups (Bhatia et al. 2013).

Options:
  --ingest-id TEXT                Ingestion to analyse (required when NAME has
                                  several).
  --region TEXT                   chr, chr:pos or chr:start-end (repeatable).
  --gene TEXT                     Restrict to a gene (needs `vcfclick
                                  annotations load`).
  --by [population|super_population|all]
                                  Grouping. Falls back to one group 'all' when
                                  no panel is loaded for the ingestion.
                                  [default: population]
  --include-indels                Also use biallelic indels (default:
                                  biallelic SNVs only).
  --pass-only / --all-filters     Keep only sites whose FILTER is PASS or
                                  missing.  [default: pass-only]
  --min-call-rate FLOAT RANGE     Minimum call rate a site needs in EVERY
                                  group.  [default: 0.9; 0<=x<=1]
  --maf FLOAT RANGE               Minimum cohort-wide minor-allele frequency
                                  (0 keeps monomorphic sites, which θ per site
                                  needs).  [default: 0.0; 0<=x<=0.5]
  --ancestral [aa|aa-high|ref|none]
                                  Polarisation: INFO/AA at any confidence
                                  (aa), high-confidence only (aa-high), REF as
                                  ancestral (ref), or folded statistics only
                                  (none). Default: aa when any site carries
                                  INFO/AA, else none.
  --include-sex-chroms            Add chrX and chrY. Ploidy per sample comes
                                  from its sex: males are haploid on non-PAR X
                                  and on Y, PAR is diploid, females are left
                                  out of Y. Samples of unknown sex are left
                                  out of X and Y.
  --sex-source [auto|pedigree|inferred]
                                  Where --include-sex-chroms takes sex from:
                                  the pedigree (`db ped`), the chrX
                                  heterozygosity `db qc` uses, or auto
                                  (pedigree first, inference for the rest).
                                  [default: auto]
  --build [auto|GRCh37|GRCh38]    Genome build for the X and Y PAR (--include-
                                  sex-chroms). auto uses GRCh38 when a chrX
                                  position exceeds the GRCh37 chrX length.
                                  [default: auto]
  --allow-untracked               Compute even when the ingestion has no
                                  missing-call tracking (ingested before it
                                  existed, or with --no-record-missing).
                                  Output then says missing_data_tracked:
                                  false.
  --format [table|tsv|json]       [default: table]
  --window INTEGER RANGE          Window size (bp).  [x>=1]
  --step INTEGER RANGE            Window step (bp; default = window).  [x>=1]
  --help                          Show this message and exit.
```

</details>

### db popgen windows

Sliding-window S, θ_W, π, Tajima's D per group, plus pairwise F_ST with `--fst`. TSV by default, one row per window.

```bash
vcfclick db popgen windows kg --region 22:16000000-17000000 --window 100000 --fst > win.tsv
```

<details><summary>options</summary>

```
Usage: vcfclick db popgen windows [OPTIONS] NAME

  Sliding-window S, θ_W, π, Tajima's D per group (+ F_ST).

Options:
  --project INTEGER RANGE         SFS projection size in haplotypes (default:
                                  the smallest number of called haplotypes at
                                  any retained site, per group).  [x>=2]
  --ingest-id TEXT                Ingestion to analyse (required when NAME has
                                  several).
  --region TEXT                   chr, chr:pos or chr:start-end (repeatable).
  --gene TEXT                     Restrict to a gene (needs `vcfclick
                                  annotations load`).
  --by [population|super_population|all]
                                  Grouping. Falls back to one group 'all' when
                                  no panel is loaded for the ingestion.
                                  [default: population]
  --include-indels                Also use biallelic indels (default:
                                  biallelic SNVs only).
  --pass-only / --all-filters     Keep only sites whose FILTER is PASS or
                                  missing.  [default: pass-only]
  --min-call-rate FLOAT RANGE     Minimum call rate a site needs in EVERY
                                  group.  [default: 0.9; 0<=x<=1]
  --maf FLOAT RANGE               Minimum cohort-wide minor-allele frequency
                                  (0 keeps monomorphic sites, which θ per site
                                  needs).  [default: 0.0; 0<=x<=0.5]
  --ancestral [aa|aa-high|ref|none]
                                  Polarisation: INFO/AA at any confidence
                                  (aa), high-confidence only (aa-high), REF as
                                  ancestral (ref), or folded statistics only
                                  (none). Default: aa when any site carries
                                  INFO/AA, else none.
  --include-sex-chroms            Add chrX and chrY. Ploidy per sample comes
                                  from its sex: males are haploid on non-PAR X
                                  and on Y, PAR is diploid, females are left
                                  out of Y. Samples of unknown sex are left
                                  out of X and Y.
  --sex-source [auto|pedigree|inferred]
                                  Where --include-sex-chroms takes sex from:
                                  the pedigree (`db ped`), the chrX
                                  heterozygosity `db qc` uses, or auto
                                  (pedigree first, inference for the rest).
                                  [default: auto]
  --build [auto|GRCh37|GRCh38]    Genome build for the X and Y PAR (--include-
                                  sex-chroms). auto uses GRCh38 when a chrX
                                  position exceeds the GRCh37 chrX length.
                                  [default: auto]
  --allow-untracked               Compute even when the ingestion has no
                                  missing-call tracking (ingested before it
                                  existed, or with --no-record-missing).
                                  Output then says missing_data_tracked:
                                  false.
  --format [table|tsv|json]       [default: tsv]
  --window INTEGER RANGE          Window size (bp).  [x>=1; required]
  --step INTEGER RANGE            Window step (bp; default = window).  [x>=1]
  --fst                           Add pairwise Hudson F_ST columns.
  --help                          Show this message and exit.
```

</details>


### db popgen pca

Principal components of the genotype matrix with the `plink2 --pca` model: standardised biallelic autosomal SNVs, a sample x sample relationship matrix, unit-norm eigenvectors with the largest score per PC positive. Method, scaling and the plink2 comparison are in [POPGEN.md](POPGEN.md#pca).

<details><summary>options</summary>

```
Usage: vcfclick db popgen pca [OPTIONS] NAME

  Principal components (plink2 --pca model) of the SNV genotype matrix.

Options:
  --ingest-id TEXT             Ingestion to analyse (required when NAME has
                               several).
  --n-pcs INTEGER RANGE        Number of components (at most samples - 1).
                               [default: 10; 1<=x<=100]
  --max-sites INTEGER RANGE    Thin to at most this many SNVs (evenly spread)
                               to bound memory.  [default: 200000;
                               1<=x<=16000000]
  --min-maf FLOAT RANGE        Keep sites whose cohort minor-allele frequency
                               is at least this. 0.05: rare variants add noise
                               to the leading PCs.  [default: 0.05;
                               0.0<=x<=0.5]
  --pass-only / --all-filters  Keep only sites whose FILTER is PASS or
                               missing.  [default: pass-only]
  --samples TEXT               Use only these samples: comma-separated ids,
                               repeatable; @FILE reads one id per line. Allele
                               frequencies are then those of the selected
                               samples; sites are still chosen over the whole
                               cohort.
  --family TEXT                Use only the samples of this pedigree family id
                               (repeatable; union with --samples).
  --sites-out FILE             Write the sites used (chrom, pos, ref, alt;
                               tab-separated) here.
  --format [table|tsv|json]    [default: table]
  --help                       Show this message and exit.
```

</details>

## Family / trio analysis

Pedigree-aware inheritance analysis. See [Trio](TRIO.md).

### db ped

Load family relationships from a PED/FAM file, or declare a family with
flags: several families, grandparents, half siblings and duos are supported.
A PED file replaces the stored pedigree. The flags describe a few people of one
family, and a call that would delete individuals it does not name fails until
you add `--merge`, which rewrites only the people the flags name and leaves
everybody else as stored (with a PED file, `--merge` replaces the families the
file lists and says who it removed). Flag-declared parents are stored with
unknown phenotype. See
[TRIO.md](TRIO.md#families-generations-and-probands).

```bash
vcfclick db ped trio fam.ped
vcfclick db ped trio --proband HG002 --father HG003 --mother HG004
vcfclick db ped fams --family famB --merge --proband K1 --proband K2 \
    --father FB --mother MB --parents FB=GF,GM
```

<details><summary>options</summary>

```
Usage: vcfclick db ped [OPTIONS] NAME [PED_PATH]

  Load family relationships into NAME, from a PED/FAM file or as a family
  given by sample ids (--proband, repeatable for siblings, with --father and
  --mother; --parents adds grandparents and half siblings).

  The individual ids must match sample ids already ingested under the target
  ingest_id, and all members share that one ingest_id. A PED file replaces the
  stored pedigree for that ingest_id. Flags describe some people of one
  family; add --merge to change just them and keep everybody else as stored.
  Everything is checked before anything is deleted.

Options:
  --ingest-id TEXT                Ingest_id the pedigree's samples belong to.
                                  Inferred when the database has exactly one
                                  ingestion.
  --proband TEXT                  Without a PED file: an affected child's
                                  sample id. Repeat it for siblings who share
                                  the same parents.
  --father TEXT                   Without a PED file: the proband's father
                                  (sample id; 0 when only the mother is
                                  known).
  --mother TEXT                   Without a PED file: the proband's mother
                                  (sample id; 0 when only the father is
                                  known).
  --family TEXT                   Without a PED file: the family id of every
                                  listed sample. [default: fam1]
  --parents CHILD=FATHER,MOTHER   Without a PED file: the parents of another
                                  member, to declare grandparents or half
                                  siblings (e.g. F=PGF,PGM). Repeatable;
                                  either side may be 0.
  --merge                         Keep what this call does not name. With
                                  flags: rewrite only the people the flags
                                  name, and only what the flags say about
                                  them, and leave everybody else as stored.
                                  With a PED file: replace the families it
                                  lists as wholes (members it omits are
                                  removed, and listed) and keep the other
                                  families. Without it a PED file replaces the
                                  whole pedigree, and a flag call that would
                                  delete individuals it does not name fails.
  --affected TEXT                 Without a PED file: mark a listed sample
                                  affected. Repeatable.
  --unaffected TEXT               Without a PED file: mark a listed sample
                                  unaffected. Repeatable.
  --unknown TEXT                  Without a PED file: mark a listed sample's
                                  phenotype unknown. Repeatable. Probands
                                  default to affected, everyone else to
                                  unknown.
  --sex ID=male|female|unknown    Without a PED file: a listed sample's sex.
                                  Repeatable. A father is male and a mother
                                  female unless this says otherwise.
  --proband-sex [male|female|unknown]
                                  Without a PED file: the proband's sex (a
                                  single --proband only; use --sex for each
                                  sibling, or a PED file).  [default: unknown]
  --help                          Show this message and exit.
```

</details>

### db families

List the families in a database's pedigree: members by generation, the probands `db trio` analyses, every trio or duo with its siblings, and problems in the pedigree. Read-only; exits 0 even when it finds problems. See [TRIO.md](TRIO.md#probands-and-db-families).

```bash
vcfclick db families trio
vcfclick db families trio --format json
```

<details><summary>options</summary>

```
Usage: vcfclick db families [OPTIONS] NAME

  List the families in NAME's pedigree: members by generation, the probands
  `db trio` analyses, each trio or duo with its siblings, and problems in the
  pedigree. Read-only; exits 0 even when it finds problems.

Options:
  --ingest-id TEXT      Ingest_id whose pedigree to list. Inferred when the
                        database has exactly one ingestion.
  --format [text|json]  json: {ingest_id, families: [{family_id, members,
                        probands, trios}], problems}.  [default: text]
  --help                Show this message and exit.
```

</details>

### db trio

Candidate variants under Mendelian models (de-novo/recessive/dominant/comp-het) and the sex-aware X-linked model. See [TRIO.md](TRIO.md).

`--category xlinked` lists the X-linked candidates (hemizygous sons, het and hom-alt daughters, X de novo, female compound het on non-PAR chrX); `--build auto|GRCh37|GRCh38` decides where non-PAR X is; `--min-male-x-dp`, `--max-af-x`, `--min-hemi-ab` and `--max-parent-alt-reads` are its gates. The X guard (on by default, `--no-x-guard` off) drops a het father and a het male proband on non-PAR X from the four classic models. On the phase path a daughter's non-PAR X compound-het genes carry the per-pair phase verdicts, and a PAR pair is judged under `comphet` ([PHASE.md](PHASE.md#chromosome-x)). See [TRIO.md](TRIO.md#chromosome-x).

`--category mosaic` lists low allele-balance de novo candidates (a proband het with `--mosaic-min-ab` ≤ AB < `--min-ab`, parents 0/0 with no alt read); expect false positives. It is opt-in: `--category all` runs it only with `--mosaic`, which also adds `ab`, `p_het`, `siblings` and `warnings` to the de novo candidates. Its gates are `--mosaic-min-ab`, `--mosaic-max-ab`, `--mosaic-min-dp`, `--mosaic-min-alt`, `--mosaic-min-gq`, `--mosaic-parent-max-alt`, `--mosaic-parent-min-dp` and `--mosaic-parent-evidence ad|any`; the built-in preset `mosaic-screen` runs it alone. `--mosaic-chrx` (off by default) also reads chrX: PAR and a female proband's non-PAR X as the autosomes, a male proband's non-PAR X as a hemizygous call with AB from `--mosaic-min-ab` up to `--mosaic-male-max-ab` (0.8) and the mother's 0/0 as the only parent evidence; non-PAR X of a proband of unknown sex is skipped and counted. See [TRIO.md](TRIO.md#mosaic-de-novo).

```bash
vcfclick db trio trio --proband HG002 --category denovo
vcfclick db trio fams                      # the probands of every family
vcfclick db trio fams --family famB        # one family
vcfclick db trio fams --all-trios          # every child with both parents
```

Without `--proband`, `db trio` analyses the **probands**: children with both
parents declared who are not marked unaffected and who either have no children
of their own or are affected (`db families` lists them). `--all-trios` is the
older rule, every child with both parents declared. `--format json` adds
`trio.family_id`, `trio.kind` and `trio.siblings` to each document, and a
`families` list to the `trios` document; see
[TRIO.md](TRIO.md#running-db-trio-over-a-family).

`--preset NAME` applies a [filter preset](PRESETS.md): the built-in starting points `broad-first-pass`, `strict-denovo`, `rare-recessive`, `rare-dominant` and `mosaic-screen`, or your own. A flag typed next to it wins. A run with a preset says, on stdout, which of its gates cannot bind in this data (a `strict-denovo` run refuses instead). `--category` takes a comma list (`recessive,comphet`). `--strict-missing`, `--pass-only`, `--parent-alt-screen`, `--consequence`, `--min-impact` and `--require-bound-gates` are opt-in gates; with none of them and no preset the output is what it always was. See [PRESETS.md](PRESETS.md).

`--funnel` adds, per model, the candidates left after each gate in the order
the gates are applied, and the count of each model the category left out;
`--near-miss N` lists up to N variants per model and gate that fail that gate
alone, with the observed and required value. Both are diagnostics, never
presettable; see
[PRESETS.md](PRESETS.md#diagnostics-funnel-near-misses-and-preset-diff).

`--denovo-posterior` adds `denovo_posterior` to each de novo candidate, the
probability that the child's genotype needs a new mutation given the PL of the
child and both parents (trio model; see
[TRIO.md](TRIO.md#de-novo-posterior)). `--min-denovo-posterior P` (0 to 1)
keeps the candidates that reach `P` and turns the field on. A candidate with no
PL has `denovo_posterior: null`, passes the gate unjudged, and the run warns.

`--lineage` labels each dominant candidate and each compound-het allele with
the grandparent it came through, when the pedigree declares sequenced
grandparents: `confirmed`, `ambiguous`, `arose_in_parent_candidate`,
`inconsistent` or `unknown`. A grandparent 0/0 counts as proof only with GQ
>= `--lineage-min-gq` (30) and DP >= `--lineage-min-dp` (20) and no alt read.
A Mendelian-error check of the proband's trio and of each parent's own trio
turns the labels of a `suspect` link to `unknown`; in a duo every label is
`unknown` (`other_parent_absent`). The labels are candidates
for review, never de novo (PS2/PM6) or in-trans (PM3) evidence; see
[TRIO.md](TRIO.md#grandparent-lineage).

`--parentage check` tests each declared parent against the proband with the
KING-robust kinship and IBS0 of `db relatedness` (same markers: autosomal
A/C/G/T SNVs, PASS, cohort MAF >= 0.01). Each parent is `ok` (IBS0
below 0.005, kinship above 0.0884 and at most 0.354, markers from 10 or
more autosomes), `fail` (anything else) or `not_evaluable` (too few
markers, too few shared heterozygous sites, no genotypes, or the `ok` rule
met over fewer than 10 autosomes, where a full sibling can read as a
parent; `parent_rule` keeps the rule's verdict). The JSON gains a top-level
`parentage` object and the text a `parentage:` header line.
`--parentage require` exits with an error unless every parent is `ok`. See
[TRIO.md](TRIO.md#parentage).

`--hpo HP:0001250,HP:0001263` (comma list, repeats or `@file`) scores each
candidate by how well its gene matches the proband's terms: `phenotype_score`
(0..1) and `phenotype_terms` (the matched term ids) on every JSON candidate
and compound-het gene, `phenotype=` on every text line, and each model ordered
by score, highest first. `--hpo-min-score 0.3` drops what scores below it. The
JSON gains a top-level `phenotype` object (`terms`, `unknown_terms`,
`hpo_release`, `min_score`). Needs [`annotations load-hpo`](#annotations-load-hpo);
without `--hpo` the output is unchanged. `--hpo-method resnik` (default `ic`)
also credits a gene annotated to a parent of a term, from the graph loaded by
[`annotations load-hpo-ontology`](#annotations-load-hpo-ontology); the `phenotype`
object then gains `method` and `hp_obo_release`. `--hpo-method disease` scores
each gene by the log10 likelihood ratio of its best disease (LIRICAL-style, from
the disease phenotypes; needs [`annotations build-disease-ic`](#annotations-build-disease-ic)),
adds `best_disease`, `matched_terms` and `unmatched_terms` to every candidate, and
takes `--hpo-weight HP:x=W` and `--hpo-exclude HP:x`; see
[PHENOTYPE.md](PHENOTYPE.md#5-disease-method-hpo-method-disease). With
[`annotations load-hgnc`](#annotations-load-hgnc) loaded, a gene HPO and GENCODE
spell differently (previous symbol, alias, Entrez id) takes its HPO score. See
[PHENOTYPE.md](PHENOTYPE.md#2-phenotype-scores-in-db-trio).

```bash
vcfclick db trio fam1 --proband C1 --hpo HP:0001250,HP:0001263 --hpo-min-score 0.3
vcfclick db trio fam1 --proband C1 --hpo @proband_terms.txt --format json
```

`--genes`, `--gene-file`, `--region`, `--region-file` and their `--exclude-*`
twins limit a run to a gene panel or regions, for every model: gene symbols in
any case (`C9orf72`), Ensembl ids and, after
[`annotations load-hgnc`](#annotations-load-hgnc), previous symbols, HGNC and
Entrez ids. A short list that loses a gene is an error
(`--allow-unresolved-genes` runs anyway). See
[TRIO.md](TRIO.md#genes-and-regions).

```bash
vcfclick db trio fam1 --proband C1 --genes C9orf72,C19orf12,ENSG00000111678
vcfclick db trio fam1 --proband C1 --gene-file id_panel.txt --gene-flank 500
vcfclick db trio fam1 --proband C1 --region chr7:117100000-117400000
vcfclick db trio fam1 --proband C1 --exclude-region chr6:28510120-33480577
```

`--format json` reports, for every model, `blocked` and `blocked_reason`
(`null`, or `needs_keep_reference` / `needs_genes`), and under `gates` the
`af_gate` outcome (`applied`, `cohort_derived_suspected`,
`skipped_cohort_derived`, `unavailable`). When the VCF's `INFO/AF` is the
cohort's own frequency, the `--max-af` gate is skipped with a note on stderr
unless `--max-af` is given; see
[TRIO.md](TRIO.md#cohort-derived-infoaf). The JSON is additive-only; the
[compatibility policy](TRIO.md#compatibility-policy) is the contract the
desktop apps rely on.

<details><summary>options</summary>

```
Usage: vcfclick db trio [OPTIONS] NAME

  Report candidate variants under Mendelian inheritance models for a trio,
  with genotype quality gates and an AF rarity filter. Without --proband,
  every proband in the pedigree is analysed in turn (--family limits that to
  one family, --all-trios widens it to every child).

Options:
  --proband TEXT                  Sample id of the affected child. Omitted:
                                  every proband in the pedigree, one report
                                  each. A proband is a child with both parents
                                  declared who is not marked unaffected and
                                  who either has no children of their own or
                                  is affected (`db families` lists them).
  --family TEXT                   Analyse every proband of this family (see
                                  `db families`). Not with --proband.
  --all-trios                     Without --proband: analyse every child with
                                  both parents declared, including children
                                  marked unaffected and parents who have
                                  children of their own (the rule before
                                  probands were defined).
  --category [denovo|recessive|dominant|comphet|xlinked|mosaic|all]
                                  Inheritance model: a name, a comma list
                                  (recessive,comphet) or 'all'. 'all' prints
                                  per-model candidate counts (db trio: mosaic
                                  only with --mosaic). (db segregate reads
                                  non-PAR chrX only in xlinked; its other
                                  models skip sex contigs.)  [default: all]
  --min-gq INTEGER                Minimum genotype quality (GQ) of the proband
                                  and both parents (db segregate: of every
                                  member of the sibship). A call with no GQ
                                  passes unless --strict-missing.  [default:
                                  20]
  --min-dp INTEGER                Minimum read depth (DP) of the proband and
                                  both parents (db segregate: of every member
                                  of the sibship). A call with no DP passes
                                  unless --strict-missing.  [default: 10]
  --max-af FLOAT                  Keep variants with population info_AF <=
                                  this (rarity filter). If INFO/AF turns out
                                  to be this cohort's own frequency (GATK-
                                  style family VCFs), the filter is skipped
                                  with a note unless this option is given
                                  explicitly.  [default: 0.01]
  --min-ab FLOAT                  Lowest allele balance (alt reads / all
                                  reads) a proband het call may have (db
                                  segregate: any child).  [default: 0.25]
  --max-ab FLOAT                  Highest allele balance a proband het call
                                  may have (db segregate: any child).
                                  [default: 0.75]
  --gnomad-max-af FLOAT           Additionally drop candidates whose gnomAD
                                  popmax AF exceeds this (needs `vcfclick
                                  annotations load-gnomad`). Variants absent
                                  from the loaded gnomAD slice are kept as
                                  rare.
  --strict-missing / --no-strict-missing
                                  A missing GQ, DP or (for a het call) AD on
                                  the proband or a parent counts as a fail,
                                  not a pass, for each of those gates that is
                                  asked for. A gate whose field is absent from
                                  more than 10% of the rows the selected
                                  models read at their candidate sites cannot
                                  be enforced and is an error (--no-require-
                                  bound-gates runs anyway, with that gate
                                  tolerant for the run).
  --pass-only / --no-pass-only    Keep only variants whose VCF FILTER is PASS
                                  or unset.
  --parent-alt-screen / --no-parent-alt-screen
                                  De novo only: a parent's stored 0/0 is
                                  trusted only when its alt reads stay under
                                  --max-parent-alt-frac (a parent 0/0 with >=
                                  2 alt reads and a high alt fraction is not
                                  proof of absence). Shows the parents' read
                                  counts on de novo candidates.
  --max-parent-alt-frac FLOAT     With --parent-alt-screen: the parent alt-
                                  read fraction at and above which a stored
                                  0/0 is not trusted. (db segregate always
                                  applies it, to the stored 0/0 of a parent or
                                  an unaffected child in the de novo model.)
                                  [default: 0.05]
  --require-bound-gates / --no-require-bound-gates
                                  Error, instead of a warning, when a
                                  requested gate cannot bind in this data (the
                                  field is missing on too many rows), a
                                  selected model cannot run on this database,
                                  or no population-frequency filter is in
                                  effect. --strict-missing implies it for the
                                  GQ, DP and AD gates; --no-require-bound-
                                  gates overrides both for this run.
  --consequence SO_TERM[,SO_TERM...]
                                  Keep a site with at least one consequence
                                  entry for its ALT carrying one of these SO
                                  terms (comma list). Reads the `consequences`
                                  table that VEP CSQ, SnpEff ANN and bcftools
                                  csq BCSQ fill at ingest.
  --min-impact [HIGH|MODERATE|LOW|MODIFIER]
                                  Keep a site with at least one consequence
                                  entry for its ALT at this impact or higher.
  --min-denovo-posterior FLOAT    De novo only: keep a candidate whose
                                  posterior P(de novo | PL of child, father,
                                  mother) reaches this (trio model, 1e-8
                                  mutation rate, AF prior from INFO/AF or the
                                  cohort, floor 1e-6). A candidate without a
                                  PL is kept with denovo_posterior null, and
                                  the run warns. Adds denovo_posterior to each
                                  de novo candidate.
  --min-male-x-dp INTEGER         xlinked: minimum DP of a hemizygous call (a
                                  male proband, and the father of a daughter;
                                  db segregate: the father and every son) on
                                  non-PAR chrX. Default: half of --min-dp,
                                  rounded down (one X copy gives half the
                                  reads).
  --max-af-x FLOAT                xlinked: rarity cap on non-PAR chrX; the
                                  model uses the lower of this and --max-af. A
                                  hemizygous male is affected at the allele
                                  frequency q, not q squared, so X needs a
                                  stricter ceiling.  [default: 0.001]
  --min-hemi-ab FLOAT             xlinked: lowest alt fraction (alt reads /
                                  all reads) of a male proband's hemizygous
                                  ALT call (db segregate: an affected son's).
                                  A call without allele depths passes.
                                  [default: 0.75]
  --max-parent-alt-reads INTEGER  xlinked de novo: most alt reads a parent's
                                  stored 0/0 may carry (a missing allele depth
                                  passes).  [default: 1]
  --mosaic / --no-mosaic          Run the mosaic model (low allele-balance de
                                  novo calls) with --category all, and add
                                  allele-balance evidence (ab, p_het,
                                  siblings, warnings) to the de novo
                                  candidates. --category mosaic implies it.
  --mosaic-min-ab FLOAT           mosaic: lowest allele balance of the
                                  proband's het call (inclusive).  [default:
                                  0.05]
  --mosaic-max-ab FLOAT           mosaic: allele balance ceiling (exclusive).
                                  Default: --min-ab, so a het call is in de
                                  novo or in mosaic, never both; a value above
                                  --min-ab is capped there.
  --mosaic-min-dp INTEGER         mosaic: lowest proband depth, ref + alt
                                  allele depths.  [default: 30]
  --mosaic-min-alt INTEGER        mosaic: fewest alt reads in the proband.
                                  [default: 5]
  --mosaic-min-gq INTEGER         mosaic: lowest proband GQ (a call without GQ
                                  passes). The parents use --min-gq. A
                                  candidate with GQ or PL(0/0) under 10
                                  carries low_gq.  [default: 0]
  --mosaic-parent-max-alt INTEGER
                                  mosaic: most alt reads in each parent's 0/0.
                                  [default: 0]
  --mosaic-parent-min-dp INTEGER  mosaic: lowest depth of each parent's 0/0
                                  (allele depths; DP for a 0/0 without them
                                  under --mosaic-parent-evidence any).
                                  [default: 20]
  --mosaic-parent-evidence [ad|any]
                                  mosaic: ad: both parents' 0/0 carry allele
                                  depths. any: also a 0/0 without them (a gVCF
                                  reference block), tagged
                                  parent_alt_unchecked.  [default: ad]
  --genes SYMBOL[,SYMBOL...]      Only variants inside these genes: symbols
                                  (any case), Ensembl gene ids (ENSG...) and,
                                  after `vcfclick annotations load-hgnc`,
                                  previous symbols, HGNC ids (HGNC:1234) and
                                  Entrez ids. Comma list, repeatable. A gene
                                  is its whole span (introns and UTRs);
                                  promoters need --gene-flank. Needs `vcfclick
                                  annotations load`. --gene-file FILE reads
                                  one per line (# comments); typed with
                                  --genes, the two are joined.
  --gene-file FILE                Read --genes values from a file (see
                                  --genes).
  --exclude-genes SYMBOL[,SYMBOL...]
                                  Leave out variants inside these genes (same
                                  tokens as --genes). --exclude-gene-file FILE
                                  reads one per line.
  --exclude-gene-file FILE        Read --exclude-genes values from a file (see
                                  --exclude-genes).
  --gene-flank INTEGER            Widen every gene of --genes and --exclude-
                                  genes by this many base pairs on each side
                                  (promoters, upstream elements).  [default:
                                  0]
  --region REGION                 Only variants inside this region, chrN:FROM-
                                  TO, 1-based and inclusive (repeatable). With
                                  --genes, a variant in either is kept.
                                  --region-file BED reads 0-based half-open
                                  BED intervals.
  --region-file BED               Read --region values from a file (see
                                  --region).
  --exclude-region REGION         Leave out variants inside this region,
                                  chrN:FROM-TO (repeatable).
  --phase [auto|read-backed|off]  Compound het with the proband's phase
                                  (genotypes.alt_hap, see `db ingest
                                  --phasing`). auto: transmission, read-backed
                                  and (if ingested) statistical phase, used
                                  when the proband has phase data or a phase
                                  option is given; read-backed: statistical
                                  phase ignored; off: the transmission-only
                                  model.  [default: auto]
  --min-phase-pq INTEGER          Split a phase block at every call whose PQ
                                  is below this: two variants compare only
                                  when no weaker link lies between them. Off
                                  by default (PQ semantics differ by phaser).
  --comphet-unphased / --no-comphet-unphased
                                  Also list compound-het genes whose best pair
                                  is only `possible` (phase and transmission
                                  both unresolved).
  --max-gene-variants INTEGER     Per gene, the variants (best evidence first)
                                  whose pairs are judged and listed, and the
                                  most pairs listed; `pairs_truncated` says
                                  when it binds.  [default: 50]
  --stat-min-ac INTEGER           Statistical (population) phase may make a
                                  pair `probable` only when both variants have
                                  at least this cohort alt-allele count. Off
                                  by default: statistical phase of rare
                                  variants is near a coin flip, so it stays
                                  `possible`.
  --close-bp INTEGER              Pairs closer than this many bases are
                                  flagged `close_pair`, and statistical phase
                                  is not used for them.  [default: 50]
  --phaser-pedigree-aware / --no-phaser-pedigree-aware
                                  Declare that the statistical phaser used the
                                  pedigree: a statistically phased pair may be
                                  `probable`, and agreement with transmission
                                  is not reported as independent evidence.
  --lineage / --no-lineage        Label each dominant candidate and compound-
                                  het allele with the grandparent it came
                                  through, when the pedigree declares
                                  sequenced grandparents: confirmed,
                                  ambiguous, arose_in_parent_candidate,
                                  inconsistent or unknown. A candidate label
                                  only, never de novo or in-trans evidence.
                                  Needs stored 0/0 rows (--keep-reference).
  --lineage-min-gq INTEGER        --lineage: lowest GQ of a grandparent's
                                  stored 0/0 that proves it does not carry the
                                  allele (a missing GQ fails).  [default: 30]
  --lineage-min-dp INTEGER        --lineage: lowest DP of a grandparent's
                                  stored 0/0 that proves it does not carry the
                                  allele (a missing DP fails).  [default: 20]
  --allow-unresolved-genes        Run even when tokens of --genes / --exclude-
                                  genes resolve to no gene (by default a list
                                  of 20 or fewer may miss none, a longer one
                                  at most 5%); they are left out of the scope
                                  and reported.
  --build [auto|GRCh37|GRCh38|CHM13]
                                  Assembly of chrX, for its non-PAR region
                                  (xlinked and the X guard). auto: GRCh38 when
                                  a chrX position exceeds the GRCh37 chrX
                                  length (155,270,560), else unknown: the two
                                  bands where GRCh37 and GRCh38 disagree are
                                  left out and counted. CHM13 (T2T-CHM13v2.0)
                                  is never detected: pass --build CHM13.
                                  [default: auto]
  --x-guard / --no-x-guard        On sure non-PAR chrX, drop a het father, and
                                  a het male proband, from denovo, recessive,
                                  dominant and comphet: a male has one X, so
                                  those calls are artefacts. --no-x-guard
                                  restores the unguarded models.  [default:
                                  x-guard]
  --format [text|json]            json: every model's count and candidates
                                  (with gene, gnomAD, ClinVar and consequence
                                  when loaded) in one document; without
                                  --proband, a `trios` list with one document
                                  per proband, and the `families` they are in.
                                  [default: text]
  --limit INTEGER                 json: at most this many candidates per
                                  model.  [default: 1000]
  --hpo TEXT                      The proband's HPO terms (HP:0001250): comma
                                  lists, repeated, or @FILE with one term per
                                  line. Each candidate gains phenotype_score
                                  (0..1) and phenotype_terms for its gene, and
                                  each model is ordered by score. Needs
                                  `annotations load-hpo`; terms with no genes
                                  are reported and ignored.
  --hpo-min-score FLOAT RANGE     With --hpo: drop candidates (compound-het
                                  genes) scoring below this.  [0.0<=x<=1.0]
  --denovo-posterior              Add denovo_posterior to each de novo
                                  candidate: P(de novo | the PL of the child
                                  and both parents), a trio model with a 1e-8
                                  mutation rate and the site's allele
                                  frequency as prior (INFO/AF, else the
                                  cohort's, floor 1e-6). null where a PL is
                                  missing, with a warning. --min-denovo-
                                  posterior turns it on too.
  --hpo-method [ic|resnik|disease]
                                  With --hpo: ic counts a gene's exact term
                                  matches; resnik also credits a gene
                                  annotated to a parent of a term (best-match
                                  Resnik average, needs `annotations load-hpo-
                                  ontology`); disease scores the log10
                                  likelihood ratio of the gene's best disease
                                  (LIRICAL-style; needs `annotations build-
                                  disease-ic`) and adds best_disease,
                                  matched_terms and unmatched_terms.
                                  [default: ic]
  --hpo-weight TEXT               With --hpo-method disease: HP:nnnnnnn=W
                                  (repeatable) multiplies that term's log10 LR
                                  and best-match weight by W; W=0 leaves it
                                  out.
  --hpo-exclude TEXT              With --hpo-method disease: a term the
                                  proband was shown NOT to have (repeatable,
                                  comma lists, @FILE); diseases annotated to
                                  it are penalised.
  --parentage [check|require]     Check each declared parent with KING-robust
                                  kinship and IBS0 over the trio's autosomal
                                  SNVs (PASS, cohort MAF >= 0.01): ok, fail or
                                  not_evaluable per parent, in the `parentage`
                                  object of the JSON and a header line.
                                  require: refuse the run unless every parent
                                  is ok.
  --funnel                        Add a `funnel`: per model, the candidates
                                  left after each gate in the order the gates
                                  are applied, and the count of each model the
                                  run left out (`models_not_run`). Diagnostic;
                                  extra queries.
  --near-miss N                   Add `near_miss`: up to N variants per model
                                  and gate that fail that gate alone, with the
                                  observed and the required value (denovo,
                                  recessive, dominant). Diagnostic; extra
                                  queries.  [1<=x<=1000]
  --preset NAME|PATH              Apply a filter preset (`vcfclick preset
                                  list`): its values are the defaults, and a
                                  flag typed here wins. NAME@FINGERPRINT fails
                                  the run if the preset's content changed; a
                                  value with a path separator or ending .json
                                  is a file.
  --preset-fingerprint HEX12      Fail unless the preset's fingerprint is this
                                  (also for a preset given as a path).
  --preset-ignore KEY             Switch one preset key off for this run
                                  (repeatable).
  --preset-skip-unavailable       Apply the preset keys this vcfclick knows
                                  and skip the rest (they are NOT applied, and
                                  the output says so); the default is an
                                  error.
  --help                          Show this message and exit.
```

</details>

### db segregate

Sibling segregation: for a sibship (children with the same declared father and
mother) the variants the affected children carry and the unaffected children
do not contradict, per model (`denovo`, `recessive`, `dominant`, `comphet`,
`xlinked`), with every member's state at the site and a status. Read-only. See
[TRIO.md](TRIO.md#sibling-segregation).

```bash
vcfclick db segregate fam1                             # every sibship, a count per model
vcfclick db segregate fam1 --family famA --category dominant
vcfclick db segregate fam1 --father FA --mother MO --format json
vcfclick db segregate fam1 --absent called             # sparse ingest: infer reference
vcfclick db segregate fam1 --max-unaffected-carriers 1 # reduced penetrance, labelled
vcfclick db segregate fam1 --mz-pair S1,S2             # monozygotic twins
```

A sibship needs two or more children, both parents declared and in the data,
and at least one affected child (`db ped` sets phenotypes; `--unaffected` and
`--unknown` are flags there). Without `--family`, `--father` or `--mother`
every eligible sibship is analysed and `--format json` prints
`{"families": [...]}`; with a selector exactly one sibship must match and the
output is one document (half siblings are separate sibships; an ambiguous
selector lists them as `FATHER x MOTHER: children`).

Each member gets one of nine states: `hom_ref`, `het`, `hom_alt`,
`absent_called` (no row at a site whose calls are all accounted for),
`no_call`, `low_quality`, `absent_unknown`, `ref_partial_site` (a stored 0/0
at a site where some sample has a partial call) and `ref_alt_reads` (de novo
only: a stored 0/0 whose alt reads say otherwise). A candidate is
`consistent` when every constrained child is positively resolved on stored,
gated evidence; `consistent_inferred` when `--absent called` supplied a
reference; `compatible` when nothing contradicts it but a child is unresolved
(listed with `--allow-unresolved`, always counted); `reduced_penetrance` when
`--max-unaffected-carriers N` tolerated an unaffected carrier (never
consistent). `consistent` is not evidence of segregation: it carries
`n_informative_meioses` and `p_random`, the chance a random Mendelian
transmission gives the same pattern (one affected and one unaffected child
pass a dominant site 25 percent of the time).

The gates are `db trio`'s (`--min-gq`, `--min-dp`, `--min-ab`, `--max-ab`,
`--max-af` with the same cohort-derived-AF skip, `--gnomad-max-af`,
`--strict-missing`, `--pass-only`, `--require-bound-gates`, scope flags and
`--preset`), applied to every member: allele balance to every child's het,
`--min-homalt-ab` to an affected child's hom-alt, `--max-parent-alt-frac` to
the stored 0/0 of a parent or an unaffected child in the de novo model.
`xlinked` adds `--min-male-x-dp`, `--max-af-x` and `--min-hemi-ab`, with
`db trio`'s meaning, and reads `--build`. The other sex contigs, PAR chrX and
mitochondrial sites are skipped and counted (`counts.skipped_sites`). The effective-gate report and the preset
echo are computed for the sibship's first affected child with the parents.

<details><summary>options</summary>

```
Usage: vcfclick db segregate [OPTIONS] NAME

  Report, per inheritance model, the variants the affected children of a
  sibship carry and the unaffected children do not contradict, with every
  member's state and a status (consistent, consistent_inferred, compatible,
  reduced_penetrance).

Options:
  --family TEXT                   Only the sibship(s) of this family_id.
                                  Without --family, --father or --mother,
                                  every eligible sibship is analysed (json: a
                                  `families` list).
  --father TEXT                   The sibship whose declared father is this
                                  sample (with --family or --mother to pick
                                  one half-sibship).
  --mother TEXT                   The sibship whose declared mother is this
                                  sample.
  --category [denovo|recessive|dominant|comphet|xlinked|all]
                                  Inheritance model: a name, a comma list
                                  (recessive,comphet) or 'all'. 'all' prints
                                  per-model candidate counts (db trio: mosaic
                                  only with --mosaic). (db segregate reads
                                  non-PAR chrX only in xlinked; its other
                                  models skip sex contigs.)  [default: all]
  --min-gq INTEGER                Minimum genotype quality (GQ) of the proband
                                  and both parents (db segregate: of every
                                  member of the sibship). A call with no GQ
                                  passes unless --strict-missing.  [default:
                                  20]
  --min-dp INTEGER                Minimum read depth (DP) of the proband and
                                  both parents (db segregate: of every member
                                  of the sibship). A call with no DP passes
                                  unless --strict-missing.  [default: 10]
  --max-af FLOAT                  Keep variants with population info_AF <=
                                  this (rarity filter). If INFO/AF turns out
                                  to be this cohort's own frequency (GATK-
                                  style family VCFs), the filter is skipped
                                  with a note unless this option is given
                                  explicitly.  [default: 0.01]
  --min-ab FLOAT                  Lowest allele balance (alt reads / all
                                  reads) a proband het call may have (db
                                  segregate: any child).  [default: 0.25]
  --max-ab FLOAT                  Highest allele balance a proband het call
                                  may have (db segregate: any child).
                                  [default: 0.75]
  --gnomad-max-af FLOAT           Additionally drop candidates whose gnomAD
                                  popmax AF exceeds this (needs `vcfclick
                                  annotations load-gnomad`). Variants absent
                                  from the loaded gnomAD slice are kept as
                                  rare.
  --strict-missing / --no-strict-missing
                                  A missing GQ, DP or (for a het call) AD on
                                  the proband or a parent counts as a fail,
                                  not a pass, for each of those gates that is
                                  asked for. A gate whose field is absent from
                                  more than 10% of the rows the selected
                                  models read at their candidate sites cannot
                                  be enforced and is an error (--no-require-
                                  bound-gates runs anyway, with that gate
                                  tolerant for the run).
  --pass-only / --no-pass-only    Keep only variants whose VCF FILTER is PASS
                                  or unset.
  --max-parent-alt-frac FLOAT     With --parent-alt-screen: the parent alt-
                                  read fraction at and above which a stored
                                  0/0 is not trusted. (db segregate always
                                  applies it, to the stored 0/0 of a parent or
                                  an unaffected child in the de novo model.)
                                  [default: 0.05]
  --require-bound-gates / --no-require-bound-gates
                                  Error, instead of a warning, when a
                                  requested gate cannot bind in this data (the
                                  field is missing on too many rows), a
                                  selected model cannot run on this database,
                                  or no population-frequency filter is in
                                  effect. --strict-missing implies it for the
                                  GQ, DP and AD gates; --no-require-bound-
                                  gates overrides both for this run.
  --min-male-x-dp INTEGER         xlinked: minimum DP of a hemizygous call (a
                                  male proband, and the father of a daughter;
                                  db segregate: the father and every son) on
                                  non-PAR chrX. Default: half of --min-dp,
                                  rounded down (one X copy gives half the
                                  reads).
  --max-af-x FLOAT                xlinked: rarity cap on non-PAR chrX; the
                                  model uses the lower of this and --max-af. A
                                  hemizygous male is affected at the allele
                                  frequency q, not q squared, so X needs a
                                  stricter ceiling.  [default: 0.001]
  --min-hemi-ab FLOAT             xlinked: lowest alt fraction (alt reads /
                                  all reads) of a male proband's hemizygous
                                  ALT call (db segregate: an affected son's).
                                  A call without allele depths passes.
                                  [default: 0.75]
  --genes SYMBOL[,SYMBOL...]      Only variants inside these genes: symbols
                                  (any case), Ensembl gene ids (ENSG...) and,
                                  after `vcfclick annotations load-hgnc`,
                                  previous symbols, HGNC ids (HGNC:1234) and
                                  Entrez ids. Comma list, repeatable. A gene
                                  is its whole span (introns and UTRs);
                                  promoters need --gene-flank. Needs `vcfclick
                                  annotations load`. --gene-file FILE reads
                                  one per line (# comments); typed with
                                  --genes, the two are joined.
  --gene-file FILE                Read --genes values from a file (see
                                  --genes).
  --exclude-genes SYMBOL[,SYMBOL...]
                                  Leave out variants inside these genes (same
                                  tokens as --genes). --exclude-gene-file FILE
                                  reads one per line.
  --exclude-gene-file FILE        Read --exclude-genes values from a file (see
                                  --exclude-genes).
  --gene-flank INTEGER            Widen every gene of --genes and --exclude-
                                  genes by this many base pairs on each side
                                  (promoters, upstream elements).  [default:
                                  0]
  --region REGION                 Only variants inside this region, chrN:FROM-
                                  TO, 1-based and inclusive (repeatable). With
                                  --genes, a variant in either is kept.
                                  --region-file BED reads 0-based half-open
                                  BED intervals.
  --region-file BED               Read --region values from a file (see
                                  --region).
  --exclude-region REGION         Leave out variants inside this region,
                                  chrN:FROM-TO (repeatable).
  --min-homalt-ab FLOAT           Lowest alt fraction (alt reads / all reads)
                                  of an AFFECTED child's hom-alt call: an
                                  affected 1/1 with 20 ref and 20 alt reads is
                                  not a clean hom-alt. A call without allele
                                  depths passes.  [default: 0.85]
  --partial-calls [strict|ignore]
                                  strict: at a site where some sample has a
                                  partial call ('0/.', './1') a stored 0/0 is
                                  not proof of reference, so a candidate that
                                  rests on one is only compatible. ignore:
                                  trust the stored 0/0, as db trio does.
                                  [default: strict]
  --parent-phenotype [ignore|use]
                                  use: a dominant candidate whose carrier
                                  parent is declared unaffected becomes
                                  reduced_penetrance. Default ignore, because
                                  a pedigree built from flags declares no
                                  parent phenotype.  [default: ignore]
  --allow-unresolved / --no-allow-unresolved
                                  Also list compatible candidates: nothing
                                  contradicts the model, but a child could not
                                  be resolved (no-call, low quality, no row)
                                  or a partial call blocks a reference proof.
                                  Counts always include them.
  --allow-unresolved-genes        Run even when tokens of --genes / --exclude-
                                  genes resolve to no gene (by default a list
                                  of 20 or fewer may miss none, a longer one
                                  at most 5%); they are left out of the scope
                                  and reported.
  --build [auto|GRCh37|GRCh38|CHM13]
                                  Assembly of the database, for --genes /
                                  --region and for where non-PAR chrX starts
                                  in the xlinked model (auto: from chrX
                                  positions when the data prove it).
                                  [default: auto]
  --absent [strict|called]        strict: only a stored 0/0 proves a parent or
                                  an unaffected child does not carry the
                                  allele. called: a member with no row at a
                                  site whose calls are all accounted for
                                  (n_called + missing = n_samples) counts as
                                  reference; the candidate is then
                                  consistent_inferred, never consistent. De
                                  novo still needs stored parental 0/0 rows.
                                  [default: strict]
  --max-unaffected-carriers INTEGER
                                  Reduced penetrance (non-standard): tolerate
                                  up to N unaffected children that contradict
                                  the model (carry the variant; hom-alt for
                                  recessive). Such candidates are status
                                  reduced_penetrance, never consistent. 0 <= N
                                  <= unaffected children - 1. Ignored for
                                  comphet.  [default: 0]
  --mz-pair A,B                   Two children who are monozygotic twins or
                                  duplicate samples (repeatable): they count
                                  as one informative meiosis and one affected
                                  group. Both must share a phenotype. Not
                                  detected automatically.
  --format [text|json]            json: one document per sibship (`families`
                                  list unless a selector names one sibship).
                                  [default: text]
  --limit INTEGER                 json: at most this many candidates per
                                  model.  [default: 1000]
  --preset NAME|PATH              Apply a filter preset (`vcfclick preset
                                  list`): its values are the defaults, and a
                                  flag typed here wins. NAME@FINGERPRINT fails
                                  the run if the preset's content changed; a
                                  value with a path separator or ending .json
                                  is a file.
  --preset-fingerprint HEX12      Fail unless the preset's fingerprint is this
                                  (also for a preset given as a path).
  --preset-ignore KEY             Switch one preset key off for this run
                                  (repeatable).
  --preset-skip-unavailable       Apply the preset keys this vcfclick knows
                                  and skip the rest (they are NOT applied, and
                                  the output says so); the default is an
                                  error.
  --help                          Show this message and exit.
```

</details>

### db evidence

The evidence a variant classification reads, per candidate of a proband: one
item per code (inheritance model, call quality per member, de novo posterior,
parentage, segregation, consequence and HGVS, cohort AF, gnomAD and coverage,
ClinVar, gene-disease mode, dosage, constraint, phenotype, the primary in
silico predictor's calibrated band), each `met`,
`not_met` or `not_evaluable` with its source table, release and licence.
Without `--acmg` no ACMG criterion is decided. With `--acmg` it adds ACMG
criterion records (BA1, BS1, PM2, BS2, PP3, BP4, the family criteria PS2,
PM6, PM3, PP1 and BS4, PVS1 with its decision path, the protein criteria
PS1, PM5, PM4, BP3, PM1, PP2 and BP1 (`--fasta` for the PVS1 nodes that
read the reference and for PS1 and PM5, which translate both amino acid
changes from it); PP5 and BP6 behind `--acmg-allow-pp5-bp6`), with the
ClinGen VCEP specification of the variant's gene when `annotations
load-cspec` loaded them (`--acmg-generic` ignores them), the
Tavtigian point sum and class and the ACMG
2015 table as a cross-check, under a research-preview banner. Read-only.
When a spec's PVS1 strength rules were not read because they are not on
the store's MANE Select model (stored before the transcript check, or
another GENCODE version), PVS1 keeps the tree's strength, the record
carries `inputs.cspec_pvs1_skipped`, and the run adds one note (stderr)
and `acmg.cspec_pvs1_skipped` counts
([ACMG.md](ACMG.md#clingen-vcep-specifications-cspec)).
See [EVIDENCE.md](EVIDENCE.md) and [ACMG.md](ACMG.md).

```bash
vcfclick db evidence fam1 --proband CHILD
vcfclick db evidence fam1 --proband CHILD --format json
vcfclick db evidence fam1 --proband CHILD --variant chr1:1000:A:G
vcfclick db evidence fam1 --proband CHILD --hpo HP:0001250
vcfclick db evidence fam1 --proband CHILD --predictor revel
vcfclick db evidence fam1 --proband CHILD --acmg
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-gene-file genes.tsv --format json
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-phenotype-fit consistent --acmg-segregation-file seg.tsv
vcfclick db evidence fam1 --proband CHILD --acmg --fasta GRCh38.fa.gz
vcfclick db evidence fam1 --proband CHILD --acmg --fasta GRCh38.fa.gz --acmg-pvs1-exclude-expert-panel
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-predictor revel
vcfclick db evidence fam1 --proband CHILD --acmg --evidence-file evidence.tsv --acmg-phenotype-fit consistent --acmg-phenotype-assessment clinic-1
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-generic
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-splice-location-only --acmg-lb-two-supporting
vcfclick db evidence fam1 --proband CHILD --acmg --hpo HP:0001250 --acmg-ps4-case-store
vcfclick db evidence fam1 --proband CHILD --acmg --hpo HP:0001250,HP:0001263 --acmg-pp4-phenotype
```

`--acmg-ps4-case-store` (opt-in) gives PS4 a count of the other cases
saved under `$VCFCLICK_HOME/cases` whose proband carries the variant
([ACMG.md](ACMG.md#ps4-from-the-case-store)); without it the output is
unchanged.

`--acmg-splice-location-only` and `--acmg-lb-two-supporting` are opt-in
departures from Walker 2023 and Tavtigian 2020
([ACMG.md](ACMG.md#opt-in-departures)); without them the output is
unchanged.

`--acmg-pp4-phenotype` computes PP4_Supporting from the `--hpo` terms with
the disease similarity `db rank` scores: the gene's best disease tops every
gene above a floor, no other gene scores within the margin, and the
inheritance fits the disease's mode ([ACMG.md](ACMG.md#pp4-from-the-phenotype)).
An evidence-file PP4 row wins over it. Off, the output is unchanged.

The candidates are those `db trio --proband CHILD` lists with the default
gates, with `--denovo-posterior` and `--parentage check` on; the command takes
no gate option and no preset. `--variant` reports one variant, candidate or
not. The table ends with the attribution lines of the sources read (HPO,
Orphanet, MONDO, GenCC, ClinGen, gnomAD, ClinVar, GENCODE); JSON carries them
in `attribution`.

The `db trio` phase options (`--phase`, `--min-phase-pq`,
`--comphet-unphased`, `--max-gene-variants`, `--stat-min-ac`, `--close-bp`,
`--phaser-pedigree-aware`) decide the compound-het phase path, as on `db
trio` and `db rank`. On that path PM3 reads the pair verdicts `db trio
--phase` prints: trans by read-backed phase counts as confirmed in trans
([ACMG.md](ACMG.md#pm3-and-phase)). `--phase off`, or a store without phase
data, gives the transmission-only document.

`--evidence-file` reads user-asserted PS3, BS3, PS4 and PP4 evidence, one
row per observation with its PMIDs, assessor and date; a row without a PMID
stops the command with its line number. A `strength` column asserts a
criterion at a strength, and PM3, PS2, PM6, PP1, BS4, BP2 and BP5 where the
run leaves them `not_evaluable`. A file variant that matches no
variant of the run is listed in `acmg.unmatched_evidence` and warned on
stderr ([ACMG.md](ACMG.md#user-asserted-evidence-ps3-bs3-ps4-pp4)).

<details>
<summary>All options</summary>

```text
Usage: vcfclick db evidence [OPTIONS] NAME

  Evidence items for every `db trio` candidate of a proband (or one
  --variant): inheritance model, call quality per member, de novo posterior,
  parentage, segregation, consequence and HGVS, gnomAD and coverage, ClinVar,
  gene-disease mode, dosage, constraint, phenotype and the primary in silico
  predictor's calibrated band, each met, not_met or not_evaluable with its
  source, release and licence. Without --acmg no ACMG criterion is decided;
  --acmg adds the criterion records, the Tavtigian points and class under a
  research-preview banner. The trio run uses the default gates; compound het
  and PM3 read the proband's phase as `db trio --phase` does.

Options:
  --proband TEXT                  Sample id of the affected child.  [required]
  --variant CHROM:POS:REF:ALT     One variant only (chr1:1000:A:G). It need
                                  not be a `db trio` candidate; it must be in
                                  the database.
  --hpo TEXT                      The proband's HPO terms, as `db trio --hpo`
                                  takes them, for the PHENOTYPE item. Without
                                  them PHENOTYPE is not_evaluable.
  --hpo-method [ic|resnik]        As `db trio --hpo-method`.  [default: ic]
  --build [auto|GRCh37|GRCh38|CHM13]
                                  Assembly of chrX, as `db trio --build`.
                                  [default: auto]
  --limit INTEGER                 At most this many candidates per `db trio`
                                  model.  [default: 1000]
  --predictor [alphamissense|revel|bayesdel|cadd]
                                  The primary in silico predictor of the
                                  INSILICO items. Its score comes from
                                  `annotations load-predictor`, else from the
                                  cohort's INFO or CSQ / ANN fields
                                  (docs/PREDICTORS.md).  [default:
                                  alphamissense]
  --acmg                          Add ACMG criteria records (BA1, BS1, PM2,
                                  BS2, PP3, BP4, PP5, BP6, PS2, PM6, PM3, PP1,
                                  BS4, PVS1, BP7, PS1, PM5, PM4, BP3, PM1,
                                  PP2, BP1, PS3, BS3, PS4, PP4), the Tavtigian
                                  point sum and class, and the ACMG 2015 table
                                  as a cross-check (docs/ACMG.md). Research
                                  preview, not clinical.
  --acmg-predictor [alphamissense|revel|bayesdel|cadd]
                                  The one primary predictor of PP3 and BP4
                                  (default alphamissense): Pejaver 2022 /
                                  Bergquist 2025 bands, missense only. It sets
                                  --predictor; a different --predictor is
                                  refused. SpliceAI is read beside it for the
                                  splice criteria (Walker 2023). With --acmg.
  --acmg-gene-file FILE           Tab-separated per-gene ACMG parameters:
                                  gene, bs1_af (a CSpec or maximum credible
                                  AF), Whiffin inputs, ba1_af,
                                  bs2_early_onset, lof_mechanism,
                                  reduced_penetrance (docs/ACMG.md). With
                                  --acmg.
  --acmg-allow-pp5-bp6            Evaluate PP5 and BP6 from ClinVar. Off by
                                  default: ClinGen SVI recommends against them
                                  (Biesecker 2018). With --acmg.
  --acmg-phenotype-fit [highly_specific|consistent|consistent_heterogeneous|not_consistent]
                                  How the proband's phenotype fits the gene,
                                  for PS2/PM6 (ClinGen SVI de novo v1.1 Table
                                  1). Without it PS2 and PM6 are
                                  not_evaluable. With --acmg.
  --acmg-segregation-file FILE    Tab-separated external segregation counts
                                  for PP1/BS4: variant, families,
                                  informative_meioses, affected_noncarriers,
                                  source (docs/ACMG.md). With --acmg.
  --fasta FILE                    Indexed reference FASTA (.fai; .gzi when
                                  bgzipped) for PVS1 (the new stop codon of a
                                  frameshift or a skipped exon, the in-frame
                                  Met of a start-lost variant, stop gains
                                  without a consequence entry) and for PS1 and
                                  PM5 (both amino acid changes are translated
                                  from it). Without it those PVS1 nodes, PS1
                                  and PM5 are not_evaluable. With --acmg.
  --acmg-pvs1-exclude-expert-panel
                                  Leave ClinVar records reviewed by an expert
                                  panel or a practice guideline out of PVS1's
                                  ClinVar counts (the >= 2 LoF variants of the
                                  mechanism, the critical-region proxy, the
                                  IC2 upstream check). For a benchmark against
                                  ClinGen curations, which those records are.
                                  With --acmg.
  --acmg-generic                  Apply the generic ACMG/AMP rules only:
                                  ignore the ClinGen VCEP specifications
                                  (CSpec) of `annotations load-cspec`. Without
                                  it a variant in a gene with one
                                  specification gets that panel's thresholds,
                                  strengths and switched-off criteria
                                  (docs/ACMG.md). With --acmg.
  --acmg-splice-location-only     Opt-in: without a SpliceAI score, apply
                                  BP7_Supporting from the BP7 location alone
                                  (synonymous away from exon edges, or
                                  intronic at or beyond +7/-21), and
                                  BP4_Supporting for such a variant that is
                                  not missense and changes no protein. A
                                  SpliceAI score decides when there is one. A
                                  departure from Walker 2023 (docs/ACMG.md).
                                  With --acmg.
  --acmg-lb-two-supporting        Opt-in: Likely benign needs a sum of -2 or
                                  less (two Supporting benign criteria,
                                  Richards 2015); a lone -1 is VUS. A
                                  departure from Tavtigian 2020
                                  (docs/ACMG.md). With --acmg.
  --acmg-pp4-phenotype            Opt-in: compute PP4_Supporting from the
                                  --hpo terms with the disease similarity `db
                                  rank` scores: the gene's disease tops every
                                  gene, passes the floor, no other gene scores
                                  near it (single aetiology) and the
                                  inheritance fits the disease's mode
                                  (docs/ACMG.md). An evidence-file PP4 row
                                  wins over it. With --acmg.
  --evidence-file FILE            Tab-separated user-asserted evidence for
                                  PS3, BS3, PS4 and PP4: variant, criterion,
                                  pmids, assessor, date, and odds_path
                                  (PS3/BS3), odds_ratio + ci_lower or probands
                                  + controls_with_variant (PS4),
                                  phenotype_assessment (PP4); an optional
                                  strength column asserts a strength, and
                                  asserts PM3, PS2, PM6, PP1, BS4, BP2 and BP5
                                  where no run reads them. A row without a
                                  PMID is refused (docs/ACMG.md). With --acmg.
  --acmg-phenotype-assessment ID  Id of the phenotype assessment behind
                                  --acmg-phenotype-fit. A PP4 row naming the
                                  same id is not applied when PS2 or PM6 used
                                  the fit; without it every PP4 row counts as
                                  the same assessment. With --acmg.
  --acmg-ps4-case-store           Opt-in: count, for PS4, the other cases
                                  saved under $VCFCLICK_HOME/cases whose
                                  affected, unrelated proband carries the
                                  variant (genotype fitting the mode of
                                  inheritance, HPO terms overlapping --hpo).
                                  Scored only by a CSpec proband-count rule of
                                  the gene, else not_evaluable with the count;
                                  an --evidence-file PS4 row applies instead
                                  (docs/ACMG.md). With --acmg.
  --format [json|table]           [default: table]
  --phase [auto|read-backed|off]  Compound het with the proband's phase
                                  (genotypes.alt_hap, see `db ingest
                                  --phasing`). auto: transmission, read-backed
                                  and (if ingested) statistical phase, used
                                  when the proband has phase data or a phase
                                  option is given; read-backed: statistical
                                  phase ignored; off: the transmission-only
                                  model.
  --min-phase-pq INTEGER          Split a phase block at every call whose PQ
                                  is below this: two variants compare only
                                  when no weaker link lies between them. Off
                                  by default (PQ semantics differ by phaser).
  --comphet-unphased / --no-comphet-unphased
                                  Also list compound-het genes whose best pair
                                  is only `possible` (phase and transmission
                                  both unresolved).
  --max-gene-variants INTEGER     Per gene, the variants (best evidence first)
                                  whose pairs are judged and listed, and the
                                  most pairs listed; `pairs_truncated` says
                                  when it binds.
  --stat-min-ac INTEGER           Statistical (population) phase may make a
                                  pair `probable` only when both variants have
                                  at least this cohort alt-allele count. Off
                                  by default: statistical phase of rare
                                  variants is near a coin flip, so it stays
                                  `possible`.
  --close-bp INTEGER              Pairs closer than this many bases are
                                  flagged `close_pair`, and statistical phase
                                  is not used for them.
  --phaser-pedigree-aware / --no-phaser-pedigree-aware
                                  Declare that the statistical phaser used the
                                  pedigree: a statistically phased pair may be
                                  `probable`, and agreement with transmission
                                  is not reported as independent evidence.
  --help                          Show this message and exit.
```

</details>

### db compare

Compare 2 to 32 labelled samples of one ingestion: which variants the
affected share, which differ, and who carries what, one column per sample.
No proband and no parent logic. Read-only. See [COMPARE.md](COMPARE.md).

```bash
vcfclick db compare fam7 --affected C1,C2,C3 --unaffected AU --compare GM
vcfclick db compare fam7 --affected C1,C2,C3,P9 --unaffected AU \
    --group fam7=C1,C2,C3,AU --calling joint --view all
vcfclick db compare fam7 --family fam7 --view patterns --carrier-set C1,C2
vcfclick db compare fam7 --affected C1,C2 --explain chr7:117559590:G:A
vcfclick db compare fam7 --affected C1,C2 --write-compare-file fam7
vcfclick db compare fam7 --compare-file fam7 --format json
vcfclick db compare fam7 --affected C1,C2,C3,P9 --group fam7=C1,C2,C3 \
    --group p9=P9 --level gene --max-af 0.001 --view genes
vcfclick db compare fam7 --preset compare-comphet-gene --affected C1,C2 --view genes
vcfclick db compare fam7 --affected C1,C2 --view flagged
vcfclick db compare fam7 --affected C1,C2 --explain-gene CFTR
vcfclick db compare fam7 --compare-file fam7 --tag chr7:117559590:G:A=candidate
vcfclick db compare fam7 --compare-file fam7 --since fam7 --format html > fam7.html
vcfclick db compare fam7 --affected C1,C2,C3,P9 --group fam7=C1,C2,C3 \
    --group p9=P9 --max-af 0.001 --view phenotype --hpo HP:0001250,HP:0001263
```

Classes: `shared`, `excluded_by_unaffected`, `near_shared`, `private`,
`partial`, `other`; a shared row is `consistent`, `consistent_inferred` or
`compatible`. Reference is read from absence only for `--calling joint` (or
`--absent called`). Filter options come from the preset registry, so
`--preset NAME` works. `--level gene` (models any, recessive, comphet) adds
the `genes` view and is blocked (`needs_rarity_filter`) when no rarity
filter ran; `--view flagged` lists ClinVar P/LP variants an affected sample
carries with the stages that drop them (`needs_clinvar` without ClinVar).
`--since` lists new, dropped and changed rows against a compare file's
saved run; `--tag` keeps a shortlist in the compare file; `--format html`
is one printable page. `--view phenotype` ranks every listed class by the
HPO match of its gene (`--hpo`, `--hpo-file`, else the affected samples'
`hpo_terms` in the compare file; `--hpo-min` cuts), ranks a single het in
a recessive-only gene after the compatible matches, and is blocked with
`needs_hpo` or `needs_hpo_terms` when the data or the terms are missing.

<details><summary>options</summary>

```
Usage: vcfclick db compare [OPTIONS] NAME

  Compare 2 to 32 labelled samples: which variants the affected share, which
  differ, and who carries what (one column per sample).

Options:
  --ingest-id TEXT                The ingestion (needed when the database has
                                  several).
  --affected S[,S...]             Affected samples (repeatable, comma-
                                  friendly). At least one.
  --unaffected S[,S...]           Unaffected samples: a carrier excludes a
                                  variant (inside its group when it has one,
                                  everywhere otherwise).
  --compare S[,S...]              Compare-only samples: shown as a column,
                                  never in a rule.
  --family TEXT                   Seed the labels from this pedigree family
                                  (affected, unaffected, unknown phenotype ->
                                  compare); a label flag wins per sample.
  --group NAME=S1,S2              Put affected and unaffected samples into a
                                  named group (repeatable; at most 8).
                                  Affected samples in no group form `main`.
  --calling [joint|merged|unknown]
                                  How the cohort was called. Reference is read
                                  from absence only for joint (a declaration
                                  about the data, never in a preset).
                                  [default: unknown]
  --absent [auto|strict|called]   strict: only a stored 0/0 proves a non-
                                  carrier. called: a sample with no row at a
                                  site whose calls are all accounted for reads
                                  as reference (consistent_inferred). auto:
                                  called only for --calling joint, no stored
                                  0/0 for the unaffected and compare samples,
                                  and complete accounting at 99%% of sampled
                                  sites; strict otherwise.  [default: auto]
  --min-gq INTEGER                Minimum genotype quality (GQ) of the proband
                                  and both parents (db segregate: of every
                                  member of the sibship). A call with no GQ
                                  passes unless --strict-missing.  [default:
                                  20]
  --min-dp INTEGER                Minimum read depth (DP) of the proband and
                                  both parents (db segregate: of every member
                                  of the sibship). A call with no DP passes
                                  unless --strict-missing.  [default: 10]
  --max-af FLOAT                  Keep variants with population info_AF <=
                                  this (rarity filter). If INFO/AF turns out
                                  to be this cohort's own frequency (GATK-
                                  style family VCFs), the filter is skipped
                                  with a note unless this option is given
                                  explicitly.  [default: 0.01]
  --min-ab FLOAT                  Lowest allele balance (alt reads / all
                                  reads) a proband het call may have (db
                                  segregate: any child).  [default: 0.25]
  --max-ab FLOAT                  Highest allele balance a proband het call
                                  may have (db segregate: any child).
                                  [default: 0.75]
  --gnomad-max-af FLOAT           Additionally drop candidates whose gnomAD
                                  popmax AF exceeds this (needs `vcfclick
                                  annotations load-gnomad`). Variants absent
                                  from the loaded gnomAD slice are kept as
                                  rare.
  --strict-missing / --no-strict-missing
                                  A missing GQ, DP or (for a het call) AD on
                                  the proband or a parent counts as a fail,
                                  not a pass, for each of those gates that is
                                  asked for. A gate whose field is absent from
                                  more than 10% of the rows the selected
                                  models read at their candidate sites cannot
                                  be enforced and is an error (--no-require-
                                  bound-gates runs anyway, with that gate
                                  tolerant for the run).
  --pass-only / --no-pass-only    Keep only variants whose VCF FILTER is PASS
                                  or unset.
  --max-parent-alt-frac FLOAT     With --parent-alt-screen: the parent alt-
                                  read fraction at and above which a stored
                                  0/0 is not trusted. (db segregate always
                                  applies it, to the stored 0/0 of a parent or
                                  an unaffected child in the de novo model.)
                                  [default: 0.05]
  --require-bound-gates / --no-require-bound-gates
                                  Error, instead of a warning, when a
                                  requested gate cannot bind in this data (the
                                  field is missing on too many rows), a
                                  selected model cannot run on this database,
                                  or no population-frequency filter is in
                                  effect. --strict-missing implies it for the
                                  GQ, DP and AD gates; --no-require-bound-
                                  gates overrides both for this run.
  --genes SYMBOL[,SYMBOL...]      Only variants inside these genes: symbols
                                  (any case), Ensembl gene ids (ENSG...) and,
                                  after `vcfclick annotations load-hgnc`,
                                  previous symbols, HGNC ids (HGNC:1234) and
                                  Entrez ids. Comma list, repeatable. A gene
                                  is its whole span (introns and UTRs);
                                  promoters need --gene-flank. Needs `vcfclick
                                  annotations load`. --gene-file FILE reads
                                  one per line (# comments); typed with
                                  --genes, the two are joined.
  --gene-file FILE                Read --genes values from a file (see
                                  --genes).
  --exclude-genes SYMBOL[,SYMBOL...]
                                  Leave out variants inside these genes (same
                                  tokens as --genes). --exclude-gene-file FILE
                                  reads one per line.
  --exclude-gene-file FILE        Read --exclude-genes values from a file (see
                                  --exclude-genes).
  --gene-flank INTEGER            Widen every gene of --genes and --exclude-
                                  genes by this many base pairs on each side
                                  (promoters, upstream elements).  [default:
                                  0]
  --region REGION                 Only variants inside this region, chrN:FROM-
                                  TO, 1-based and inclusive (repeatable). With
                                  --genes, a variant in either is kept.
                                  --region-file BED reads 0-based half-open
                                  BED intervals.
  --region-file BED               Read --region values from a file (see
                                  --region).
  --exclude-region REGION         Leave out variants inside this region,
                                  chrN:FROM-TO (repeatable).
  --min-homalt-ab FLOAT           Lowest alt fraction (alt reads / all reads)
                                  of an AFFECTED child's hom-alt call: an
                                  affected 1/1 with 20 ref and 20 alt reads is
                                  not a clean hom-alt. A call without allele
                                  depths passes.  [default: 0.85]
  --partial-calls [strict|ignore]
                                  strict: at a site where some sample has a
                                  partial call ('0/.', './1') a stored 0/0 is
                                  not proof of reference, so a candidate that
                                  rests on one is only compatible. ignore:
                                  trust the stored 0/0, as db trio does.
                                  [default: strict]
  --model [any|recessive|comphet]
                                  any: affected samples carry the variant (het
                                  or hom-alt) and unaffected ones do not; a
                                  hom-alt affected is listed and flagged.
                                  recessive: every required affected sample is
                                  hom-alt and no unaffected one is (het
                                  carriers allowed); autosomes only. comphet
                                  (--level gene only): the required affected
                                  samples of a group carry the same pair of
                                  rare hets in a gene; autosomes only.
                                  [default: any]
  --min-affected TEXT             How many affected samples of each group must
                                  carry the variant: 'all' or N (a group
                                  smaller than N needs all of its own).
                                  [default: all]
  --min-groups TEXT               How many groups must pass the rule for
                                  `shared`: N or 'all' (default 1).
  --group-by [none|family]        family: each pedigree family_id is a group
                                  (samples with no pedigree row go to `main`);
                                  explicit --group wins per sample.  [default:
                                  none]
  --max-other-alleles INTEGER     Drop sites where the cohort carries more
                                  than N alt alleles outside the labelled
                                  samples (variants.ac_called less the
                                  labelled alt alleles; a site without
                                  ac_called passes).
  --panel-mode [filter|flag]      filter: a gene list or region scope removes
                                  rows outside it. flag: rows outside are kept
                                  with in_scope false (counts cover both).
                                  [default: filter]
  --level [variant|gene]          variant: the rule holds for one variant.
                                  gene: it holds for a gene, each sample with
                                  its own variants in it (needs a rarity
                                  filter and the gene annotations); adds the
                                  `genes` view.  [default: variant]
  --rescue-min-stars INTEGER      --view flagged lists a ClinVar pathogenic or
                                  likely pathogenic variant (not conflicting)
                                  with at least this many review stars that an
                                  affected sample carries, whatever gate
                                  dropped it.  [default: 2]
  --min-status [consistent|consistent_inferred|compatible]
                                  List only shared rows at this status or
                                  better: consistent (stored proof),
                                  consistent_inferred (reference inferred from
                                  absence), compatible (an unresolved sample;
                                  the default lists all).  [default:
                                  compatible]
  --allow-unresolved-genes        Run even when tokens of --genes / --exclude-
                                  genes resolve to no gene; they are left out
                                  of the scope and reported.
  --build [auto|GRCh37|GRCh38|CHM13]
                                  Assembly of the database, for --genes /
                                  --region and the chrX sex check.  [default:
                                  auto]
  --view [summary|shared|different|patterns|genes|flagged|phenotype|all]
                                  summary: counts and the ten best-ranked
                                  shared rows. shared, different, patterns:
                                  that view's rows. genes: the gene-level hits
                                  (as --level gene). flagged: ClinVar P/LP an
                                  affected sample carries, whatever gate
                                  dropped it. phenotype: every listed class
                                  ranked by the HPO match of its gene (--hpo).
                                  all: every view (genes only with --level
                                  gene, phenotype only with terms).  [default:
                                  summary]
  --hpo HP:NNNNNNN                HPO terms for --view phenotype (repeatable,
                                  comma lists, @FILE). Without it the affected
                                  samples' hpo_terms of the compare file are
                                  used. Needs `annotations load-hpo`.
  --hpo-file FILE                 HPO terms read from a file, one per line
                                  (`#` starts a comment); added to --hpo.
  --hpo-min, --hpo-min-score FLOAT RANGE
                                  With --view phenotype: drop rows whose gene
                                  scores below this (0..1).  [0.0<=x<=1.0]
  --class [shared|excluded_by_unaffected|near_shared|private|partial|other]
                                  List only these classes (repeatable);
                                  `other` is counted, not listed.
  --carrier-set S,S               With --view patterns: list the rows carried
                                  by exactly these samples.
  --explain CHROM:POS:REF:ALT     Each sample's evidence at this locus and
                                  every stage that drops it (repeatable;
                                  ignores --view and --limit).
  --explain-gene SYMBOL           --explain for every variant of this gene a
                                  labelled sample has a stored ALT call at
                                  (repeatable; needs the gene annotations).
  --sort [rank|position]          rank: class, status, groups passing,
                                  affected hom-alt dosage, INFO/AF, position.
                                  [default: rank]
  --limit INTEGER                 Rows per view.  [default: 500]
  --max-sql-rows INTEGER          Cap on rows leaving SQL for a Python-side
                                  filter (gnomAD, a large gene list); above it
                                  the run stops and says how to narrow it.
                                  [default: 200000]
  --qc / --no-qc                  Callability QC of the labelled samples.
  --identity / --no-identity      Kinship and chrX sex of the labelled samples
                                  against the pedigree.
  --compare-file NAME|PATH        Read labels, groups and filter options from
                                  a compare file (a NAME lives under
                                  VCFCLICK_HOME/compare/<db>/). A typed flag
                                  or a preset wins.
  --write-compare-file NAME|PATH  Write this run's labels, groups and resolved
                                  options to a compare file (it holds sample
                                  ids: do not commit it).
  --since NAME|PATH               What changed since an earlier run: a compare
                                  file's saved run (written by --write-
                                  compare-file) or a `--format json` document.
                                  Adds `since` (new, dropped and changed rows
                                  per view).
  --tag CHROM:POS:REF:ALT=TAG     Shortlist a variant (repeatable): candidate,
                                  vus, excluded, reviewed, needs_sanger, or
                                  none to remove it. Written to the compare
                                  file (--write-compare-file, else --compare-
                                  file).
  --untag CHROM:POS:REF:ALT       Remove a variant from the compare file's
                                  shortlist (repeatable).
  --note TEXT                     A note kept with each --tag of this run.
  --format [text|json|tsv|bed|html]
                                  html: one self-contained printable page
                                  (with the compare file's shortlist).
                                  [default: text]
  --preset NAME|PATH              Apply a filter preset (`vcfclick preset
                                  list`): its values are the defaults, and a
                                  flag typed here wins. NAME@FINGERPRINT fails
                                  the run if the preset's content changed; a
                                  value with a path separator or ending .json
                                  is a file.
  --preset-fingerprint HEX12      Fail unless the preset's fingerprint is this
                                  (also for a preset given as a path).
  --preset-ignore KEY             Switch one preset key off for this run
                                  (repeatable).
  --preset-skip-unavailable       Apply the preset keys this vcfclick knows
                                  and skip the rest (they are NOT applied, and
                                  the output says so); the default is an
                                  error.
  --help                          Show this message and exit.
```

</details>

### db rank

One ranked list of a proband's candidate variants. A trio or duo (PED
loaded) runs every `db trio` model (the X model's female compound hets as
`xlinked_comphet`); a proband with no declared parent runs
the singleton models (`het`, `hom`, `comphet_unphased`). Each entry is one
(gene, MANE transcript, model); a compound-het pair is one entry. The score
adds seven components with fitted weights: phenotype likelihood ratio
(disease-level, as `db trio --hpo-method disease`), mode-of-inheritance fit,
variant prior (consequence, gnomAD faf95, AlphaMissense), segregation,
parentage, call quality and ACMG points. Ranks 1-10 are `most_likely`, 11-50
`candidates`. On the phase path an `xlinked_comphet` pair reads its phase verdict under the rule of a `comphet` pair, and a female singleton's non-PAR X pairs are judged ([RANK.md](RANK.md#phase)). Read-only. See [RANK.md](RANK.md).

```bash
vcfclick db rank fam1 --proband CHILD --hpo HP:0001250,HP:0001263
vcfclick db rank solo --proband S1 --hpo @terms.txt --format tsv
vcfclick db rank solo --proband S1 --hpo @terms.txt --mode discovery
vcfclick db rank fam1 --proband CHILD --hpo HP:0001250 --hpo-exclude HP:0000518
vcfclick db rank fam1 --proband CHILD --hpo HP:0001250 --preset broad-first-pass --fasta GRCh38.fa.gz
```

`--mode focused` (default) lists genes with a ClinGen or GenCC validity of
Moderate or better, or an HPO annotation or Orphanet link; `--mode
discovery` lists every gene and marks one with no known disease
`unknown_disease_gene`. The default gates are `broad-first-pass` (GQ 15,
DP 8, allele balance 0.20-0.80, INFO/AF and gnomAD popmax 0.01), the gates
the weights were fit under; `--preset` replaces them (category and scope
keys are not applied). `--weights FILE` replaces the
shipped `rank_weights_v1.json`. JSON carries a research-preview banner, the
attribution lines (HPO, AlphaMissense CC BY 4.0, Orphanet, MONDO) and an
evidence graph per candidate; the TSV prints them as `#` lines. The MCP
tool `rank_candidates` and the web route `POST /api/rank` return the same
JSON.

Compound het reads the proband's phase (`db ingest --phasing`) as `db trio
--phase` does, with the same options; a key not typed takes the preset's
value, else the default. A trio's pair the verdict calls cis is never
ranked as a pair, a pair only phase resolves is, and a conflict keeps its
flag; a singleton's pair in trans at confirmed or probable is model
`comphet_phased`, a cis pair is dropped. On the phase path the JSON adds a
`phase` block and a `phase` object (relation, confidence, basis, flags) on
every pair entry, and the TSV a last `phase` column. Each variant of a
listed pair entry also carries `pm3`, its PM3 record read from the same
verdicts ([ACMG.md](ACMG.md#pm3-and-phase)); `pm3` is outside the score.
`--phase off`, or a proband with no phase data and no phase option, prints
what `db rank` printed before phase. See [RANK.md](RANK.md#phase).

```bash
vcfclick db rank fam1 --proband CHILD --hpo HP:0001250 --phase read-backed
vcfclick db rank solo --proband S1 --hpo HP:0001250 --phase off
```

<details>
<summary>All options</summary>

```
--proband TEXT              Sample id of the affected proband.  [required]
--hpo TEXT                  HPO terms: comma lists, repeated, or @FILE.
                            Unknown terms are listed and ignored.
--hpo-weight TEXT           HP:nnnnnnn=W multiplies that term's log10 LR by W.
--hpo-exclude TEXT          A term the proband does not have.
--mode [focused|discovery]  [default: focused]
--preset NAME|PATH          The `db trio` gates of this preset.
                            [default: broad-first-pass]
--weights FILE              A weights file. Default: rank_weights_v1.json.
--fasta FILE                Indexed FASTA for the ACMG feature (PVS1, PS1, PM5).
--format [json|tsv]         [default: json]
--limit INTEGER RANGE       [default: 50; x>=1]
--phase [auto|read-backed|off]
                            Compound het with the proband's phase. Default:
                            the preset's value, else auto.
--min-phase-pq INTEGER      Split a phase block at a PQ below this.
--comphet-unphased / --no-comphet-unphased
                            Also rank a trio pair in trans at `possible`
                            (trio only).
--max-gene-variants INTEGER Per gene, the variants whose pairs are judged
                            (trio only).
--stat-min-ac INTEGER       Statistical phase may be `probable` at this AC.
--close-bp INTEGER          Flag pairs closer than this (`close_pair`).
--phaser-pedigree-aware / --no-phaser-pedigree-aware
                            The statistical phaser used the pedigree.
```

</details>

### db case

A saved case for one proband: `create` runs `db rank` and collects the
evidence and ACMG criteria of every ranked variant (the rank reads the
proband's phase at the default `--phase auto`, see [RANK.md](RANK.md#phase); PM3 scores
the pairs that rank judged, a singleton's included, see
[ACMG.md](ACMG.md#pm3-and-phase)), and stores them with
the HPO terms, preset fingerprint and annotation releases under
`$VCFCLICK_HOME/cases/<db>/<case>/`. `tag` appends to a hash-chained
classification log (tag, class, criterion overrides that recompute points
and class, note, curator). `finalize` makes the case read-only. `report`
prints template text (md, html, json). `reanalyze` reruns the latest run
on the current store and lists new top-10 entries, moves of more than 5
places, top-10 candidates no longer listed, ACMG changes and ClinVar
assertion changes, each traced to the
source releases that differ; `--internal-frequency` adds the database's
own allele frequency to BA1 and BS1 at 1,000 or more individuals.
`--evidence-file` gives a run the case's own asserted evidence (the `db
evidence` format); the run stores the rows, `report` lists them as
asserted and `reanalyze` reuses them or compares a new file.
`--acmg-pp4-phenotype` computes PP4 from the HPO terms.
`--acmg-ps4-case-store` gives PS4 the count of the other stored cases
whose proband carries the variant (opt-in, [ACMG.md](ACMG.md#ps4-from-the-case-store)).
`report --summary` adds a short summary from a local model (an
OpenAI-compatible endpoint on this machine, Ollama by default); a
verifier keeps only sentences whose cited fact IDs, PMIDs, numbers,
genes, variants and ACMG criteria check out against the facts they cite,
and the prompt, response, model digest and verifier result are stored
beside the report (mode 0600). It refuses under a configured clinical root. See
[CASE.md](CASE.md).

```bash
vcfclick db case create fam1 c1 --proband CHILD --hpo HP:0001250
vcfclick db case show fam1 c1 --format json
vcfclick db case list fam1
vcfclick db case tag fam1 c1 chr1:1000:A:G --tag reported --class LP --criterion PM2=not_met --curator ana
vcfclick db case report fam1 c1 --format html -o c1.html
vcfclick db case report fam1 c1 -o c1.md --summary --model qwen2.5:7b-instruct
vcfclick db case reanalyze fam1 c1 --store new.duckdb --format json
vcfclick db case create fam1 c2 --proband CHILD --hpo HP:0001250 --evidence-file evidence.tsv --acmg-pp4-phenotype
vcfclick db case reanalyze fam1 c2 --evidence-file evidence-v2.tsv
vcfclick db case finalize fam1 c1 --curator ana
```

<details>
<summary>All options</summary>

```
create DB CASE --proband ID [--hpo TERMS|@FILE] [--hpo-weight HP:n=W]
       [--hpo-exclude TERMS] [--mode focused|discovery] [--preset NAME|PATH]
       [--fasta FILE] [--limit N (50)] [--internal-frequency]
       [--acmg-ps4-case-store]
       [--evidence-file FILE] [--acmg-pp4-phenotype]
show DB CASE [--format text|json]
list DB [--format tsv|json]
tag DB CASE VARIANT --tag candidate|reported|secondary_finding|excluded
       [--criterion CODE=met|not_met|STRENGTH ...] [--class P|LP|VUS|LB|B]
       [--note TEXT] --curator NAME
finalize DB CASE --curator NAME
report DB CASE [--format md|html|json] [-o FILE] [--save] [--case-digests]
       [--summary [--endpoint URL] [--model NAME] [--allow-remote-endpoint]]
reanalyze DB CASE [--store PATH] [--format text|json] [--save]
       [--internal-frequency/--no-internal-frequency] [--fasta FILE]
       [--acmg-ps4-case-store/--no-acmg-ps4-case-store]
       [--evidence-file FILE] [--acmg-pp4-phenotype/--no-acmg-pp4-phenotype]
```

</details>

### db phase

What phase each sample carries (`genotypes.alt_hap`, recorded at ingest by `--phasing`): het calls, phased hets, read-backed and statistical alt_hap, phased hets left unattributed, and the read-backed blocks (count, median and longest span). Per trio child of the pedigree, block-parity concordance with Mendelian transmission (a QC of the phaser). Read-only; takes no `--preset`. See [PHASE.md](PHASE.md).

```bash
vcfclick db phase fam1
vcfclick db phase fam1 --sample P1 --region chr7:117000000-117400000 --format json
```

<details><summary>options</summary>

```
Usage: vcfclick db phase [OPTIONS] NAME

  Report the phase each sample carries (genotypes.alt_hap), its blocks, and
  per trio child how well the phase agrees with transmission. Read-only.

Options:
  --ingest-id TEXT       The ingestion (default: the sole one).
  --sample TEXT          Only these samples (repeatable); a trio is checked
                         when its child is listed.
  --region chrN:FROM-TO  Only calls inside this 1-based inclusive region.
  --format [text|json]   [default: text]
  --help                 Show this message and exit.
```

</details>

### db qc

Per-sample QC: het/hom, Ti/Tv, call rate, chrX-het sex check. See [QC.md](QC.md).

```bash
vcfclick db qc trio
vcfclick db qc trio --x-nonpar     # chrX het fraction on non-PAR X only
```

<details><summary>options</summary>

```
Usage: vcfclick db qc [OPTIONS] NAME

  Per-sample QC: het/hom ratio, Ti/Tv, call rate, and a chrX-het sex check.

Options:
  --format [table|json]         [default: table]
  --x-nonpar                    Take the chrX het fraction on sure non-PAR X
                                only (the region `db trio` infers sex on), so
                                both commands report the same sex.
  --build [auto|GRCh37|GRCh38|CHM13]
                                With --x-nonpar: the assembly whose PAR is
                                left out. auto: GRCh38 when a chrX position
                                exceeds the GRCh37 chrX length, else only
                                the region that is non-PAR on both builds.
                                CHM13 (T2T-CHM13v2.0) is never detected:
                                pass --build CHM13.  [default: auto]
  --help                        Show this message and exit.
```

</details>

### db relatedness

Pairwise kinship between the samples of an ingestion (KING-robust): finds duplicates, parent/child and sibling pairs, and checks a loaded pedigree against the genotypes. Needs genome-wide data: on a single gene or small region it warns instead of classifying, because unrelated people sharing a haplotype would look related. `--samples` and `--family` score only some samples; see [QC.md](QC.md#relatedness).

```bash
vcfclick db relatedness cohort
vcfclick db relatedness trio --all --format json
vcfclick db relatedness cohort --samples HG00096,HG00097 --family 1463
vcfclick db relatedness cohort --samples @ids.txt
```

<details><summary>options</summary>

```
Usage: vcfclick db relatedness [OPTIONS] NAME

  Pairwise kinship (KING-robust): duplicates, relatives, pedigree errors.

Options:
  --ingest-id TEXT             Only this ingestion (default: each ingestion
                               separately).
  --min-kinship FLOAT          Report pairs at or above this kinship (third
                               degree by default).  [default: 0.0442]
  --all                        Report every pair, including unrelated ones.
  --max-sites INTEGER RANGE    Thin to at most this many SNVs (evenly spread)
                               to bound memory.  [default: 200000;
                               1<=x<=16000000]
  --pass-only / --all-filters  Count only sites whose FILTER is PASS or
                               missing (--all-filters counts every site).
                               [default: pass-only]
  --min-maf FLOAT RANGE        Count only sites whose cohort minor-allele
                               frequency is at least this (0 counts every
                               site, monomorphic ones included). At most 0.05:
                               the IBS0 cut that tells parent-child from
                               siblings assumes most sites are kept, and at
                               0.2 a true parent-child pair reads as siblings.
                               [default: 0.01; 0.0<=x<=0.05]
  --samples TEXT               Score only these samples: comma-separated ids,
                               repeatable; @FILE reads one id per line (blank
                               lines skipped; # after a space or at line start
                               begins a comment). Sites are still chosen over
                               the whole cohort, so a pair's numbers equal a
                               full run's.
  --family TEXT                Score only the samples of this pedigree family
                               id (repeatable; combines with --samples as a
                               union).
  --force                      Classify pairs even when the data covers too
                               small a region.
  --format [table|json]        [default: table]
  --help                       Show this message and exit.
```

</details>

## Filter presets

Named, versioned, shareable sets of `db trio` filters. A preset is a small JSON
file of filter values, with no sample, family, path or database in it. See
[Presets](PRESETS.md) for the guide: precedence, the effective-gate report,
the file format and sharing.

### preset list

List the built-in presets (starting points, not validated), your own in
`$VCFCLICK_HOME/presets`, and any in the directories on `VCFCLICK_PRESET_PATH`.
Always exits 0; a file that cannot be read is listed with its problem.

```bash
vcfclick preset list
vcfclick preset list --source user --format json
```

<details><summary>options</summary>

```
Usage: vcfclick preset list [OPTIONS]

  List presets. Always exits 0: a file that cannot be read is listed with its
  problem, never hidden.

Options:
  --source [builtin|user|shared|all]
                                  Which presets: the built-ins, your own, the
                                  shared directories (VCFCLICK_PRESET_PATH),
                                  or all.  [default: all]
  --command [trio|segregate|case]
                                  Only presets meant for this command (a hint
                                  the author set).
  --format [text|json]            [default: text]
  --help                          Show this message and exit.
```

</details>

### preset show

Show one preset: its filters, what it covers and does not cover, its revision
history with fingerprints, and who approved it.

```bash
vcfclick preset show strict-denovo
vcfclick preset show id-panel --resolve --format json
```

<details><summary>options</summary>

```
Usage: vcfclick preset show [OPTIONS] NAME|PATH

  Show one preset: its values, what it covers and does not, its revision
  history and fingerprint.

Options:
  --command [trio|segregate|case]
                                  Mark the keys this command does not take.
  --resolve                       Show the flag each key maps to.
  --format [text|json]            [default: text]
  --help                          Show this message and exit.
```

</details>

### preset save

Save a preset from filter flags, from another preset, from a saved
`db trio --format json` result, or from JSON.

```bash
vcfclick preset save id-panel --from-preset rare-recessive --max-af 0.003 \
    --description "ID recessive first pass"
vcfclick preset save redo --from-result result.json
```

<details><summary>options</summary>

```
Usage: vcfclick preset save [OPTIONS] NAME

  Save a preset under NAME in your presets directory.

  The filter flags are the ones `db trio` takes: only those you type are saved
  (a value you leave out is inherited from the defaults when the preset is
  used). Built-in names are taken; so is an existing name unless --force.

Options:
  --from-preset BASE              Start from this preset's filters (copied;
                                  there is no inheritance).
  --from-result RESULT.json       Rebuild the filters from a saved `db trio
                                  --format json` result that used a preset:
                                  the values that came from the preset or a
                                  flag.
  --from-json FILE|-              Read {"filters": {...}, "title": ...,
                                  "description": ...} from a file or stdin.
  --title TEXT                    A short title.
  --description TEXT              What the preset is for.
  --force                         Replace a preset of that name.
  --category [denovo|recessive|dominant|comphet|xlinked|mosaic|all]
                                  Inheritance model: a name, a comma list
                                  (recessive,comphet) or 'all'. 'all' prints
                                  per-model candidate counts.
  --min-gq INTEGER                Minimum genotype quality (GQ) of the proband
                                  and both parents. A call with no GQ passes
                                  unless --strict-missing.
  --min-dp INTEGER                Minimum read depth (DP) of the proband and
                                  both parents. A call with no DP passes
                                  unless --strict-missing.
  --max-af FLOAT                  Keep variants with population info_AF <=
                                  this (rarity filter). If INFO/AF turns out
                                  to be this cohort's own frequency (GATK-
                                  style family VCFs), the filter is skipped
                                  with a note unless this option is given
                                  explicitly.
  --min-ab FLOAT                  Lowest allele balance (alt reads / all
                                  reads) a proband het call may have.
  --max-ab FLOAT                  Highest allele balance a proband het call
                                  may have.
  --gnomad-max-af FLOAT           Additionally drop candidates whose gnomAD
                                  popmax AF exceeds this (needs `vcfclick
                                  annotations load-gnomad`). Variants absent
                                  from the loaded gnomAD slice are kept as
                                  rare.
  --strict-missing / --no-strict-missing
                                  A missing GQ, DP or (for a het call) AD on
                                  the proband or a parent counts as a fail,
                                  not a pass, for each of those gates that is
                                  asked for. A gate whose field is absent from
                                  more than 10% of the rows the selected
                                  models read at their candidate sites cannot
                                  be enforced and is an error (--no-require-
                                  bound-gates runs anyway, with that gate
                                  tolerant for the run).
  --pass-only / --no-pass-only    Keep only variants whose VCF FILTER is PASS
                                  or unset.
  --parent-alt-screen / --no-parent-alt-screen
                                  De novo only: a parent's stored 0/0 is
                                  trusted only when its alt reads stay under
                                  --max-parent-alt-frac (a parent 0/0 with >=
                                  2 alt reads and a high alt fraction is not
                                  proof of absence). Shows the parents' read
                                  counts on de novo candidates.
  --max-parent-alt-frac FLOAT     With --parent-alt-screen: the parent alt-
                                  read fraction at and above which a stored
                                  0/0 is not trusted.
  --require-bound-gates / --no-require-bound-gates
                                  Error, instead of a warning, when a
                                  requested gate cannot bind in this data (the
                                  field is missing on too many rows), a
                                  selected model cannot run on this database,
                                  or no population-frequency filter is in
                                  effect. --strict-missing implies it for the
                                  GQ, DP and AD gates; --no-require-bound-
                                  gates overrides both for this run.
  --min-male-x-dp INTEGER         xlinked: minimum DP of a hemizygous call (a
                                  male proband, and the father of a daughter)
                                  on non-PAR chrX. Default: half of --min-dp,
                                  rounded down (one X copy gives half the
                                  reads).
  --max-af-x FLOAT                xlinked: rarity cap on non-PAR chrX; the
                                  model uses the lower of this and --max-af. A
                                  hemizygous male is affected at the allele
                                  frequency q, not q squared, so X needs a
                                  stricter ceiling.
  --min-hemi-ab FLOAT             xlinked: lowest alt fraction (alt reads /
                                  all reads) of a male proband's hemizygous
                                  ALT call. A call without allele depths
                                  passes.
  --max-parent-alt-reads INTEGER  xlinked de novo: most alt reads a parent's
                                  stored 0/0 may carry (a missing allele depth
                                  passes).
  --mosaic / --no-mosaic          Run the mosaic model (low allele-balance de
                                  novo calls) with --category all, and add
                                  allele-balance evidence (ab, p_het,
                                  siblings, warnings) to the de novo
                                  candidates. --category mosaic implies it.
  --mosaic-min-ab FLOAT           mosaic: lowest allele balance of the
                                  proband's het call (inclusive).
  --mosaic-max-ab FLOAT           mosaic: allele balance ceiling (exclusive).
                                  Default: --min-ab, so a het call is in de
                                  novo or in mosaic, never both; a value above
                                  --min-ab is capped there.
  --mosaic-min-dp INTEGER         mosaic: lowest proband depth, ref + alt
                                  allele depths.
  --mosaic-min-alt INTEGER        mosaic: fewest alt reads in the proband.
  --mosaic-min-gq INTEGER         mosaic: lowest proband GQ (a call without GQ
                                  passes). The parents use --min-gq. A
                                  candidate with GQ or PL(0/0) under 10
                                  carries low_gq.
  --mosaic-parent-max-alt INTEGER
                                  mosaic: most alt reads in each parent's 0/0.
  --mosaic-parent-min-dp INTEGER  mosaic: lowest depth of each parent's 0/0
                                  (allele depths; DP for a 0/0 without them
                                  under --mosaic-parent-evidence any).
  --mosaic-parent-evidence [ad|any]
                                  mosaic: ad: both parents' 0/0 carry allele
                                  depths. any: also a 0/0 without them (a gVCF
                                  reference block), tagged
                                  parent_alt_unchecked.
  --genes SYMBOL[,SYMBOL...]      Only variants inside these genes: symbols
                                  (any case), Ensembl gene ids (ENSG...) and,
                                  after `vcfclick annotations load-hgnc`,
                                  previous symbols, HGNC ids (HGNC:1234) and
                                  Entrez ids. Comma list, repeatable. A gene
                                  is its whole span (introns and UTRs);
                                  promoters need --gene-flank. Needs `vcfclick
                                  annotations load`. --gene-file FILE reads
                                  one per line (# comments); typed with
                                  --genes, the two are joined.
  --gene-file FILE                Read --genes values from a file (see
                                  --genes).
  --genes-label TEXT              A label for the gene list, such as the panel
                                  and its version (`PanelApp ID v4.2`).
                                  Descriptive only.
  --exclude-genes SYMBOL[,SYMBOL...]
                                  Leave out variants inside these genes (same
                                  tokens as --genes). --exclude-gene-file FILE
                                  reads one per line.
  --exclude-gene-file FILE        Read --exclude-genes values from a file (see
                                  --exclude-genes).
  --gene-flank INTEGER            Widen every gene of --genes and --exclude-
                                  genes by this many base pairs on each side
                                  (promoters, upstream elements).
  --region REGION                 Only variants inside this region, chrN:FROM-
                                  TO, 1-based and inclusive (repeatable). With
                                  --genes, a variant in either is kept.
                                  --region-file BED reads 0-based half-open
                                  BED intervals.
  --region-file BED               Read --region values from a file (see
                                  --region).
  --exclude-region REGION         Leave out variants inside this region,
                                  chrN:FROM-TO (repeatable).
  --regions-build [GRCh37|GRCh38|CHM13]
                                  The assembly the regions are written in
                                  (GRCh37, GRCh38 or CHM13), checked against
                                  the database's build when it is known.
  --help                          Show this message and exit.
```

</details>

### preset set / unset / edit / rename / rm

Change a preset of yours. `preset delete` is another name for `preset rm`. Built-in and shared presets are read-only, and a
preset with `meta.locked` refuses these without `--force`.

`set` reads a number as JSON (`min_gq=25`, `max_af=0.002`) and a text, gene,
region or model value as the bare text (`genes=TP53,BRCA1`,
`genes_label=Panel`, `category=recessive,comphet`). A value that starts with
`[` or `"` is read as JSON (`genes=["TP53"]`), and JSON that does not parse is
an error naming the key.

```bash
vcfclick preset set id-panel max_af=0.002 strict_missing=true
vcfclick preset unset id-panel gnomad_max_af
vcfclick preset edit id-panel
vcfclick preset rename id-panel id-panel-v2
vcfclick preset rm id-panel-v2 --yes
```

<details><summary>options</summary>

```
Usage: vcfclick preset set [OPTIONS] NAME KEY=VALUE...

  Set filter values in a preset of yours: `preset set id-panel max_af=0.003`.

Options:
  --force  Change a locked preset.
  --help   Show this message and exit.
```

</details>

<details><summary>options</summary>

```
Usage: vcfclick preset unset [OPTIONS] NAME KEYS...

  Remove filter keys from a preset of yours (they fall back to defaults).

Options:
  --force  Change a locked preset.
  --help   Show this message and exit.
```

</details>

<details><summary>options</summary>

```
Usage: vcfclick preset edit [OPTIONS] NAME

  Open a preset of yours in $EDITOR; it is validated before it is saved.

Options:
  --force  Edit a locked preset.
  --help   Show this message and exit.
```

</details>

<details><summary>options</summary>

```
Usage: vcfclick preset rename [OPTIONS] OLD NEW

  Rename a preset of yours.

Options:
  --force  Rename a locked preset.
  --help   Show this message and exit.
```

</details>

<details><summary>options</summary>

```
Usage: vcfclick preset rm [OPTIONS] NAME

  Delete a preset of yours. `rm` and `delete` are the same command.

Options:
  --yes    Do not ask.
  --force  Delete a locked preset.
  --help   Show this message and exit.
```

</details>

### preset export / import

Hand presets to a colleague. Export leaves out patient-specific keys unless
asked; import is all or nothing and records only the source file's name.

```bash
vcfclick preset export id-panel -o id-panel.vcfclick-preset.json
vcfclick preset import id-panel.vcfclick-preset.json --as colleague-panel
```

<details><summary>options</summary>

```
Usage: vcfclick preset export [OPTIONS] NAMES...

  Write presets to a file to hand to a colleague.

Options:
  -o, --output FILE|DIR  Where to write: a file, or a directory (one file per
                         preset). Without it the preset is printed.
  --bundle               Put several presets in one file.
  --with-patient-data    Keep patient-specific keys (such as HPO terms); they
                         are left out of an export by default.
  --help                 Show this message and exit.
```

</details>

<details><summary>options</summary>

```
Usage: vcfclick preset import [OPTIONS] FILES...

  Import presets from files or bundles. All or nothing.

Options:
  --as NAME             Store it under this name.
  --force               Replace a preset of the same name.
  --allow-unknown-keys  Store a preset with filter keys this vcfclick does not
                        know. Using it is then an error unless --preset-skip-
                        unavailable.
  --help                Show this message and exit.
```

</details>

### preset validate

Check a preset file; exits 1 on an error.

```bash
vcfclick preset validate id-panel.vcfclick-preset.json --command trio
```

<details><summary>options</summary>

```
Usage: vcfclick preset validate [OPTIONS] FILE

  Check a preset file. Exits 1 when it has an error.

Options:
  --command [trio|segregate|case]
                                  Also report the keys this command does not
                                  take.
  --format [text|json]            [default: text]
  --help                          Show this message and exit.
```

</details>

### preset diff

Run two presets on one database, each as `db trio --preset` would, and list
per model the candidates only one of them keeps, with the gates of the other
preset that remove each. See
[PRESETS.md](PRESETS.md#diagnostics-funnel-near-misses-and-preset-diff).

```bash
vcfclick preset diff broad-first-pass strict-denovo fam1 --proband CHILD
vcfclick preset diff rare-recessive my-panel fam1 --family FAM1 --format json
```

<details><summary>options</summary>

```
Usage: vcfclick preset diff [OPTIONS] A B DBNAME

  Run presets A and B on one database, as `db trio --preset` runs each, and
  list per model the candidates only one of them keeps, each with the gate(s)
  of the other preset that removed it.

Options:
  --proband TEXT            Sample id of the affected child.
  --family TEXT             Every proband of this family (see `db families`).
                            Not with --proband.
  --no-require-bound-gates  Passed to both runs: a preset that insists every
                            gate binds runs anyway on data that lacks a field
                            (see `db trio`).
  --format [text|json]      [default: text]
  --help                    Show this message and exit.
```

</details>

### preset path

Print where presets are looked up: your directory, then each shared one.

```bash
vcfclick preset path
```

<details><summary>options</summary>

```
Usage: vcfclick preset path [OPTIONS]

  Print where presets are looked up: your directory, then each shared one
  (VCFCLICK_PRESET_PATH).

Options:
  --help  Show this message and exit.
```

</details>

## Benchmarking

Concordance benchmarking (hap.py-style) + analytics. See [Benchmarking](BENCHMARK.md).

### benchmark

Benchmark a query VCF against a truth VCF; recall/precision/F1. See [BENCHMARK.md](BENCHMARK.md).

```bash
vcfclick benchmark --truth t.vcf.gz --query q.vcf.gz --ref g.fa --regions c.bed -o report/
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark [OPTIONS]

  Benchmark a query VCF against a truth VCF (normalized genotype concordance).

Options:
  --truth FILE                    Truth (gold-standard) VCF.  [required]
  --query FILE                    Query (call set under test) VCF.  [required]
  --ref FILE                      Reference FASTA (indexed .fai).  [required]
  --regions FILE                  Confident-region BED. Omit to treat every
                                  call as confident.
  -o, --output DIRECTORY          Output directory for reports.  [required]
  --engine [normalized|haplotype|exact]
                                  Reconciliation engine. 'haplotype' adds
                                  local-haplotype rescue; 'exact' is a
                                  diagnostic that skips reference left-
                                  alignment.  [default: normalized]
  --report-formats TEXT           Comma-separated subset of
                                  csv,json,parquet,html (or 'all').  [default:
                                  all]
  --on-ref-mismatch [error|skip]  Behaviour when a REF allele disagrees with
                                  the reference.  [default: error]
  --conf-containment [start|full]
                                  Confident-region membership: variant start,
                                  or whole ref span.  [default: start]
  --decompose-mnp / --no-decompose-mnp
                                  Atomize MNPs into per-position SNPs (loses
                                  phase; off by default).  [default: no-
                                  decompose-mnp]
  --strict                        Promote warnings (e.g. missing --regions) to
                                  hard errors.
  --pass-only / --all             Show only the PASS (or only the ALL) filter
                                  view in the headline.
  --stratify TEXT                 Comma-separated concordance stratification
                                  axes (gnomad,clinvar,gene) joined against
                                  the annotation store; writes
                                  stratified_<axis>.csv.
  --roc                           Write roc.tsv — a query-quality threshold
                                  sweep (recall/precision trade-off per
                                  variant type).
  --strat-region NAME=REGIONS.bed
                                  Stratify concordance by a genome-region set
                                  (e.g. lowcomplex=lc.bed); repeatable. Writes
                                  stratified_regions.csv.
  --audit                         Write fn_annotated.csv / fp_annotated.csv —
                                  each FN/FP joined to its gene, ClinVar
                                  significance, and gnomAD AF.
  --help                          Show this message and exit.
```

</details>

### benchmark-cohort

Benchmark many callers against one truth; per-caller + blind spots. See [BENCHMARK.md](BENCHMARK.md).

```bash
vcfclick benchmark-cohort --truth t.vcf.gz --ref g.fa --caller gatk=g.vcf.gz -o cohort/
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-cohort [OPTIONS]

  Benchmark several callers against one truth; report per-caller concordance
  and each caller's relative blind spots (variants others catch).

Options:
  --truth FILE                    Truth VCF.  [required]
  --ref FILE                      Reference FASTA.  [required]
  --regions FILE                  Confident-region BED.
  --caller NAME=QUERY.vcf         A named query call set; repeat for each
                                  caller.  [required]
  -o, --output DIRECTORY          [required]
  --engine [normalized|haplotype|exact]
                                  [default: haplotype]
  --on-ref-mismatch [error|skip]
  --history FILE                  Append per-caller metrics to this history
                                  CSV.
  --label TEXT                    Label for the history row (e.g. a pipeline
                                  version).  [default: run]
  --help                          Show this message and exit.
```

</details>

### benchmark-rank

How high `db trio` broad-first-pass with `--hpo` scoring ranks the causal gene of Phenopacket Store cases spiked into 1000 Genomes backgrounds. Six subcommands; see [BENCHMARK.md](BENCHMARK.md#rank-benchmark).

#### benchmark-rank pool

Pick the background pool: unrelated 1000 Genomes founders, equal per superpopulation and sex.

```bash
vcfclick benchmark-rank pool 20130606_g1k_3202_samples_ped_population.txt -o pool.tsv
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-rank pool [OPTIONS] PED

  Pick the background pool from the 1000 Genomes 3,202-sample PED
  (20130606_g1k_3202_samples_ped_population.txt): unrelated founders, an equal
  number per superpopulation and sex. Writes OUT (id, sex, superpopulation)
  and OUT with suffix .ids (one id per line, for the fetch script).

Options:
  -o, --out PATH             [required]
  --per-group INTEGER RANGE  Samples per superpopulation and sex (5 x 2
                             groups).  [default: 6; x>=2]
  --help                     Show this message and exit.
```

</details>

#### benchmark-rank exome-bed

Exome regions from a GFF3's CDS, padded and merged.

```bash
vcfclick benchmark-rank exome-bed gencode.v45.annotation.gff3.gz -o exome.bed
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-rank exome-bed [OPTIONS] GFF

  Exome regions: the GFF3's CDS on chr1..22 and chrX, padded and merged.

Options:
  -o, --out PATH       [required]
  --pad INTEGER RANGE  [default: 20; x>=0]
  --gap INTEGER RANGE  Merge intervals closer than this (2000 for the coarse
                       fetch regions).  [default: 0; x>=0]
  --help               Show this message and exit.
```

</details>

#### benchmark-rank cases

Select Phenopacket Store cases (GRCh38 SNV/indel), split them by gene, and with --fasta/--gff check REF and add BCSQ.

```bash
vcfclick benchmark-rank cases all_phenopackets.zip -o cases.jsonl \
    --fasta GRCh38.fa.gz --gff gencode.v45.annotation.gff3.gz
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-rank cases [OPTIONS] SOURCE

  Select the cases of a Phenopacket Store release (the release zip or an
  unpacked directory): GRCh38 SNV/indel, a supported genotype, an observed HPO
  term. With --fasta and --gff the variants are checked against the reference,
  left-aligned and annotated with bcftools csq. Writes OUT (JSON lines) and
  OUT.report.json (counts per drop reason, split and mode of inheritance).

Options:
  -o, --out PATH  [required]
  --fasta FILE    GRCh38 FASTA (indexed).
  --gff FILE      GENCODE GFF3 for bcftools csq.
  --help          Show this message and exit.
```

</details>

#### benchmark-rank background-csq

Add bcftools csq consequences (INFO/BCSQ) to the background once.

```bash
vcfclick benchmark-rank background-csq background.vcf.gz -o background.csq.vcf.gz \
    --fasta GRCh38.fa.gz --gff gencode.v45.annotation.gff3.gz
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-rank background-csq [OPTIONS] VCF

  Add INFO/BCSQ (bcftools csq, GT kept) to the background once.

Options:
  -o, --out PATH  [required]
  --fasta FILE    [required]
  --gff FILE      [required]
  --help          Show this message and exit.
```

</details>

#### benchmark-rank run

Spike, ingest, rank and summarise; resumable. See [BENCHMARK.md](BENCHMARK.md#rank-benchmark).

```bash
vcfclick benchmark-rank run --cases cases.jsonl --pool pool.tsv \
    --background background.csq.vcf.gz --gff gencode.v45.annotation.gff3.gz \
    --hpo-genes phenotype_to_genes.txt --hp-obo hp.obo --split train --minutes 60 -o dev/
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-rank run [OPTIONS]

  Spike, ingest, rank and summarise. The backend is VCFCLICK_BACKEND; the
  batches live in OUT/home, the annotation store is OUT/annotations.duckdb.
  Appends to OUT/results.jsonl (a rerun resumes) and writes OUT/summary.json.

Options:
  --cases FILE                    [required]
  --pool FILE                     [required]
  --background FILE               bgzipped, indexed.  [required]
  --gff FILE                      Gene table (annotations load).  [required]
  --hpo-genes FILE                phenotype_to_genes.txt  [required]
  --hp-obo FILE                   hp.obo (resnik).  [required]
  --hgnc FILE                     Optional HGNC aliases TSV.
  -o, --out PATH                  [required]
  --split [train|held_out|all]    train is the dev split.  [default: train]
  --limit INTEGER RANGE           At most this many cases, in frozen hash
                                  order. held_out is capped at 500 whatever is
                                  given.  [x>=1]
  --batch-size INTEGER RANGE      [default: 25; x>=1]
  --methods TEXT                  [default: ic,resnik]
  --modes TEXT                    [default: singleton,trio]
  --minutes FLOAT RANGE           Start no batch after this many minutes.
                                  [x>=0]
  --background-max-af FLOAT RANGE
                                  Skip background records with INFO/AF above
                                  this (the preset's ceiling is 0.01).
                                  [default: 0.05; 0<=x<=1]
  --af-source [popmax|all]        INFO/AF written for a background record: the
                                  highest 1000 Genomes superpopulation AF
                                  (like a gnomAD grpmax gate) or the
                                  3,202-sample AF.  [default: popmax]
  --keep-db                       Keep each batch database.
  --exomiser-jar FILE             Optional: also rank each trio with this
                                  Exomiser CLI jar (not installed by
                                  vcfclick).
  --exomiser-java TEXT            [default: java]
  --exomiser-arg TEXT             Extra argument for Exomiser (repeatable),
                                  e.g. --spring.config.location=application.pr
                                  operties.
  --help                          Show this message and exit.
```

</details>

#### benchmark-rank summary

Top-1/5/10 by mode, method and MOI, and the background gate, from a results file.

```bash
vcfclick benchmark-rank summary dev/results.jsonl
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-rank summary [OPTIONS] RESULTS

  Summarise a results.jsonl: top-1/5/10 by mode, method and MOI, and the
  background gate.

Options:
  --format [text|json]
  --help                Show this message and exit.
```

</details>

#### benchmark-rank hpo-only

HPO-only gene ranking: the causal gene among every gene with a gene_disease
row, from the case's terms alone, for the gene-level `ic` / `resnik` baseline
and the disease-level `bma` / `lr`. Leave-publication-out by default. Case
terms go through the HPO term check first (`--no-map-terms` turns it off);
`summary.json` records `map_terms` and the `term_check` counts. See
[BENCHMARK.md](BENCHMARK.md#hpo-only-ranking).

```bash
vcfclick benchmark-rank hpo-only --cases cases.jsonl \
    --store m10/annotations.duckdb --split held_out -o out/held_out
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-rank hpo-only [OPTIONS]

  Rank each case's causal gene among every gene with a gene_disease row from
  its HPO terms only: gene-level ic and resnik (the M4 baseline) and the
  disease-level bma and lr of `--hpo-method disease`. Pessimistic ties. Writes
  OUT/results.jsonl and OUT/summary.json (with the store's source releases).
  See docs/BENCHMARK.md#hpo-only-ranking.

Options:
  --cases FILE                  [required]
  --store FILE                  Annotation store with hp.obo, gene_disease and
                                disease_terms loaded.  [required]
  --split [train|held_out|all]  train is the dev split; held_out runs in full
                                (no 500-case cap).  [default: train]
  --leave-out / --no-leave-out  Leave out the case disease's disease_terms
                                rows that cite the case PMID or OMIM, and
                                recompute IC, background and gene annotations.
                                [default: leave-out]
  --map-terms / --no-map-terms  Map each case term with the HPO term check
                                (alt_id and obsolete ids to the live id; terms
                                obsolete with no replacement, unknown or
                                outside Phenotypic abnormality dropped), as
                                `db trio --hpo` does.  [default: map-terms]
  -o, --out PATH                [required]
  --help                        Show this message and exit.
```

</details>

#### benchmark-rank collect / features / fit / score

The `db rank` benchmark (M11), in three steps; see
[BENCHMARK.md](BENCHMARK.md#db-rank-m11). `collect` spikes a gene-stratified
sample of a split into backgrounds batch by batch, calls `features` once per
batch (one chDB process) to dump every proband's `db rank` units in
singleton and trio mode, and removes the batch database; a rerun resumes.
`fit` fits the weights on train only (open-only, each component left out,
and with `--restricted-store` a REVEL fit that is never shipped). `score`
ranks the causal gene with the baseline and every weight set under the same
leave-out, candidates and pessimistic ties, and logs each run in
FEATURES/scored.jsonl (a second run of the same weights on a split warns).
`fit` and `score` take `--gene-disease-leave-out emptied|strict|none`
(default `emptied`): which gene_disease rows the leave-out takes from
`moi_fit`, `disease_gene` and the focused mask. Both record the sha256 of
each source file and of the case-id list.

```bash
vcfclick benchmark-rank collect --cases cases.jsonl --pool pool.tsv \
  --background background.csq.vcf.gz --store store.duckdb --fasta GRCh38.fa.gz \
  --split train --n 1500 -o m11/train
vcfclick benchmark-rank fit --cases cases.jsonl --store store.duckdb \
  --features m11/train -o m11/weights
vcfclick benchmark-rank score --cases cases.jsonl --store store.duckdb \
  --features m11/held_out --weights m11/weights --split held_out -o m11/score
```

### benchmark-acmg

Score ACMG criteria against ClinGen Evidence Repository curations and ClinVar
3- and 4-star records, and write synthetic pedigrees for the family criteria.
See [BENCHMARK.md](BENCHMARK.md#acmg-criteria-benchmark-acmg).
`run` and `score` print each `warnings` entry of the predictions document
to stderr and keep them in `report.json` (`vcfclick-acmg` adds one when
CSpec PVS1 strength rules were skipped; see
[ACMG.md](ACMG.md#clingen-vcep-specifications-cspec)).

```bash
vcfclick benchmark-acmg truth --erepo erepo.tsv --clinvar clinvar.vcf.gz --fasta GRCh38.fa.gz -o truth/
vcfclick benchmark-acmg run --truth truth/ --classifier echo-erepo --csq-gff gencode.gff3.gz --fasta GRCh38.fa.gz -o out/
vcfclick benchmark-acmg score --truth truth/ --predictions p.json -o out/
vcfclick benchmark-acmg families -o fam/
vcfclick benchmark-acmg score-families --families fam/ --predictions fp.json
vcfclick benchmark-acmg predict-families --families fam/ -o fp.json
vcfclick benchmark-acmg pvs1-cases case.json --json
```

<details><summary>truth options</summary>

```
Usage: vcfclick benchmark-acmg truth [OPTIONS]

  Build the truth set: truth.json, truth.vcf.gz and split.tsv.

Options:
  --erepo FILE            ClinGen Evidence Repository tab-separated export
                          (user-fetched).  [required]
  --clinvar FILE          ClinVar GRCh38 VCF (clinvar.vcf.gz).  [required]
  --fasta FILE            GRCh38 FASTA with a .fai index, for bcftools norm.
                          [required]
  --accessed TEXT         Date the ERepo export was downloaded (YYYY-MM-DD),
                          recorded with the CC0 attribution. Default: today.
  -o, --output DIRECTORY  [required]
  --help                  Show this message and exit.
```

</details>

<details><summary>run options</summary>

```
Usage: vcfclick benchmark-acmg run [OPTIONS]

  Ingest the truth VCF, run a classifier, score its predictions.

Options:
  --truth DIRECTORY          Truth directory from `benchmark-acmg truth`.
                             [required]
  --classifier TEXT          Built-in classifier (vcfclick-acmg, echo-erepo,
                             all-vus) or module:function.
  --classifier-cmd TEXT      Command that writes predictions JSON to {out};
                             {records}, {vcf} and {db} are replaced with the
                             input paths and the database name. {vcf} holds
                             only the split's variants.
  --split [dev|heldout|all]  [default: dev]
  --csq-gff FILE             GFF3 for the consequence step. With --fasta, the
                             truth VCF is ingested with `db ingest --csq-gff
                             --fasta` before the classifier runs.
  --fasta FILE               Reference FASTA for the consequence step (with
                             --csq-gff); vcfclick-acmg also reads it for PVS1
                             (indexed: .fai, and .gzi when bgzipped).
  --db TEXT                  Database for the ingest (default
                             acmg-<truth_version>-<split>). Reused when it
                             already holds this truth version and split;
                             refused when it holds another.
  --case-evidence-oracle     ORACLE arm (vcfclick-acmg only): give each ERepo
                             record its curated PP4, PM3, PS4, PS3, PP1, PS2,
                             PM6, BS4, BS3, BP2 and BP5 as user evidence at
                             the curated strength. Reads the truth labels: an
                             upper bound of the engine, never a result.
  -o, --output DIRECTORY     [required]
  --help                     Show this message and exit.
```

</details>

<details><summary>score options</summary>

```
Usage: vcfclick benchmark-acmg score [OPTIONS]

  Score a predictions file against the truth set.

Options:
  --truth DIRECTORY          Truth directory from `benchmark-acmg truth`.
                             [required]
  --predictions FILE         Predictions JSON (or JSON Lines).  [required]
  --split [dev|heldout|all]  [default: dev]
  -o, --output DIRECTORY     [required]
  --help                     Show this message and exit.
```

</details>

<details><summary>families options</summary>

```
Usage: vcfclick benchmark-acmg families [OPTIONS]

  Write synthetic pedigrees for PS2, PM6, PM3, PP1 and BS4.

Options:
  --per-class INTEGER RANGE  Families per criterion where it is met, and as
                             many where it is not.  [default: 50; 1<=x<=10000]
  --seed INTEGER             Random seed (default 20261214).
  -o, --output DIRECTORY     [required]
  --help                     Show this message and exit.
```

</details>

<details><summary>score-families options</summary>

```
Usage: vcfclick benchmark-acmg score-families [OPTIONS]

  Score family-criterion predictions against the synthetic pedigrees.

Options:
  --families PATH     Directory from `benchmark-acmg families` (or its
                      families.json).  [required]
  --predictions FILE  Family predictions JSON: {"predictions": [{"family_id",
                      "criteria"}]}.  [required]
  -o, --output FILE
  --help              Show this message and exit.
```

</details>

<details><summary>predict-families options</summary>

```
Usage: vcfclick benchmark-acmg predict-families [OPTIONS]

  Run `db evidence --acmg` on every synthetic family (a fresh database in its
  own process) and score PS2, PM6, PM3, PP1 and BS4.

Options:
  --families PATH                 Directory from `benchmark-acmg families` (or
                                  its families.json).  [required]
  --workers INTEGER RANGE         Families run at once, each in its own
                                  process.  [default: 4; 1<=x<=64]
  --phenotype-fit [highly_specific|consistent|consistent_heterogeneous|not_consistent]
                                  Passed to `db evidence --acmg-phenotype-fit`
                                  for PS2/PM6.  [default: highly_specific]
  -o, --output FILE               Predictions JSON; its score is written
                                  beside it (.score.json).  [required]
  --help                          Show this message and exit.
```

</details>

<details><summary>pvs1-cases options</summary>

```
Usage: vcfclick benchmark-acmg pvs1-cases [OPTIONS] CASES...

  Run PVS1 cases (GFF3 + FASTA + variant + gene facts, as JSON; or a manifest
  with `cases`) through the engine and print each case's leaf, met state and
  strength (benchmark/pvs1_oracle.py). Each case gets a fresh annotation
  store; the configured one is not touched.

Options:
  --json  One JSON object per case.
  --help  Show this message and exit.
```

</details>

### benchmark-emedgene

`db rank` against an Emedgene export on the same solved cases (same VCF, same HPO terms): top-1/5/10/20 and the median rank for both tools, variant and gene level, the paired top-10 table with an exact McNemar p, by singleton / duo / trio. Stdout and the report carry totals only; case ids, genes and variants go only to `--per-case`. No network call. See [BENCHMARK.md](BENCHMARK.md#head-to-head-with-emedgene).

#### benchmark-emedgene inspect

Print an export's column names and data row count (never a row), and check a column map against it.

```bash
vcfclick benchmark-emedgene inspect exports/C001.csv --column-map map.toml
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-emedgene inspect [OPTIONS] EXPORT

  Print the export's column names and its data row count, never a row, so a
  column map can be written. When a header cell looks like a data value, falls
  outside the column-name shape or repeats a value of its column (the header
  row is likely a data row), no name is printed.

Options:
  --column-map FILE           Check this map against the export (its delimiter
                              and header_row apply).
  --header-row INTEGER RANGE  1-based line of the column names (default: the
                              map's, else 1).  [x>=1]
  --help                      Show this message and exit.
```

</details>

#### benchmark-emedgene run

Rank every manifest case with `db rank` and read its export; write the byte-stable JSON report and print a summary. Refuses to write inside a git checkout (symlinks resolved) without `--force`. A case whose export has more than 5% unparsed ranks or variants fails with a reason; stdout prints the unparsed counts and warns on a rank against the row order or no export variant among the `db rank` candidates. The temporary scratch home's path goes to stderr; it is removed on exit, Ctrl-C, SIGTERM and SIGHUP. GRCh37 cases, exports and truths are lifted to GRCh38 with `--chain` and `--fasta` ([BENCHMARK.md](BENCHMARK.md#grch37-hg19-cases)); a case with more than 10% of its VCF records or export rows not lifted, or a truth whose VCF record is rejected, is scored for neither tool (`vcf_unlifted_share`, `export_unlifted_share`, `truth_unlifted`).

```bash
vcfclick benchmark-emedgene run --manifest cases.tsv --column-map map.toml \
    -o ~/bench/emedgene-benchmark.json --per-case ~/bench/emedgene-per-case.tsv
```

<details><summary>options</summary>

```
Usage: vcfclick benchmark-emedgene run [OPTIONS]

  Rank every case with `db rank` (one preset for all) and read its Emedgene
  export; report top-1/5/10/20 and the median rank for both tools, variant and
  gene level, the paired top-10 table with an exact McNemar p, Wilson 95%
  intervals, by singleton / duo / trio. Writes the byte-stable JSON report
  (totals only) and prints a summary.

Options:
  --manifest FILE             Cases, TSV or JSON.  [required]
  --column-map FILE           The export column map (TOML). A manifest row's
                              column_map overrides it.
  -o, --out FILE              The JSON report (totals only).  [default:
                              emedgene-benchmark.json]
  --per-case FILE             Also write one TSV row per case (case id, truth,
                              ranks, matched gene and variant, errors). Holds
                              case data: keep it with the cases.
  --force                     Write a report or --per-case file inside a git
                              checkout.
  --preset NAME|PATH          The `db rank` preset for every case (default:
                              the db rank default, broad-first-pass).
  --mode [focused|discovery]  The `db rank` mode.  [default: focused]
  --rank-limit INTEGER RANGE  `db rank --limit`: a truth below it is a miss.
                              [default: 500; x>=20]
  --fasta FILE                Indexed GRCh38 FASTA: left-align indels on every
                              side before matching (trim only without it);
                              also `db rank --fasta`.
  --chain FILE                UCSC chain file GRCh37 to GRCh38
                              (hg19ToHg38.over.chain.gz): lift GRCh37 exports,
                              truths and VCF cases to GRCh38 (needs --fasta).
                              docs/LIFTOVER.md.
  --store FILE                The annotation store (default:
                              $VCFCLICK_ANNOTATIONS_DB, else the package
                              store).
  --home DIRECTORY            VCFCLICK_HOME of the manifest's databases (a
                              row's home overrides it; default:
                              $VCFCLICK_HOME).
  --scratch DIRECTORY         Ingest VCF cases here and keep it (default: a
                              temporary home, removed).
  --ingest-arg TEXT           Extra `db ingest` argument for VCF cases
                              (repeatable), e.g. --ingest-arg=--csq-gff
                              --ingest-arg=gencode.gff3.gz.
  --timeout INTEGER RANGE     Seconds per vcfclick subprocess.  [default:
                              3600; x>=10]
  --help                      Show this message and exit.
```

</details>

## Annotations

The shared DuckDB reference store (genes, ClinVar, gnomAD). See [MCP and annotations](MCP.md).

### annotations load

Populate gene coordinates from a GENCODE GFF3.

```bash
vcfclick annotations load
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load [OPTIONS]

  Populate the gene-coordinates table from a GENCODE GFF3.

  Required once after `pip install vcfclick` for the MCP server's
  `position_for_gene` tool to resolve symbols → coordinates. Re-run when
  GENCODE releases a new annotation version (yearly-ish).

Options:
  --gff FILE       Local GENCODE GFF3 (.gff3 or .gff3.gz). Downloads v45 from
                   EBI if omitted.
  --keep-existing  Don't truncate refseq_genes before loading (default:
                   replace).
  --help           Show this message and exit.
```

</details>

### annotations load-clinvar

Populate the ClinVar significance table. Each allele also gets review stars,
a conflict flag, the molecular consequence and, for an SNV inside a MANE
Select CDS, a codon key; `--summary variant_summary.txt.gz` adds the
submitter count and last-evaluated date. See
[SOURCES.md](SOURCES.md#clinvar).

```bash
vcfclick annotations load-clinvar
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-clinvar [OPTIONS]

  Populate the ClinVar significance table from the NCBI ClinVar VCF.

  Required for the MCP server's `clinvar_lookup` tool to return real
  significance calls. The NCBI VCF refreshes weekly; re-run monthly (or before
  any clinically-adjacent demo) to stay current. Bare numeric contigs are
  normalised to `chr`-prefixed during load so lookups against sample data
  (which uses chr-style) compose.

  Each row also gets review stars (from CLNREVSTAT), a conflict flag, the
  molecular consequence (INFO/MC) and, for an SNV in a MANE Select CDS after
  `annotations load-transcripts`, a codon key. `--summary` adds the submitter
  count and last-evaluated date. See docs/SOURCES.md.

Options:
  --vcf FILE       Local ClinVar VCF (.vcf.gz). Downloads the current NCBI
                   weekly release if omitted.
  --keep-existing  Don't truncate clinvar_variants before loading (default:
                   replace).
  --summary FILE   ClinVar variant_summary.txt(.gz) from the NCBI
                   tab_delimited directory: fills n_submitters and
                   last_evaluated, which the VCF lacks.
  --help           Show this message and exit.
```

</details>

### annotations load-transcripts

Populate the transcript / exon / CDS tables from the same GENCODE GFF3, enabling
CDS-only filtering, MANE Select lookup, and splice-site distance. See [MCP.md](MCP.md).

```bash
vcfclick annotations load-transcripts
```

### annotations load-gnomad

Load gnomAD allele frequencies and counts from a sites VCF, exomes or
genomes. Only allowlisted INFO keys are read; an allele in both datasets
keeps one row: a PASS row beats a row that fails a gnomAD filter, then the
higher AF wins. See [SOURCES.md](SOURCES.md#gnomad).

```bash
vcfclick annotations load-gnomad gnomad.vcf.gz
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-gnomad [OPTIONS] VCF

  Load gnomAD allele frequencies from a gnomAD sites VCF.

  gnomAD is too large to bundle, so pass a VCF you supply — a region slice, an
  af-only file, or a per-chromosome sites VCF. A small region can be pulled
  with tabix-over-HTTPS from the public gnomAD bucket; see docs/MCP.md. Powers
  the `gnomad_lookup` MCP tool and the `db trio --gnomad-max-af` rarity
  filter.

  Stores AF, the group-max AF, AC, AN, nhomalt, the group-max filtering AF (v4
  fafmax_faf95_max) and FILTER, read through an allowlist of INFO keys;
  SpliceAI, CADD, REVEL and Pangolin scores are never read. Multi-allelic
  records are split. Load the exomes and the genomes one after the other: an
  allele in both keeps one row, a PASS row over a row that fails a gnomAD
  filter, then the higher AF.

Options:
  --replace                   Truncate gnomad_af before loading (default:
                              append, so several per-chromosome slices can be
                              loaded incrementally).
  --dataset [exomes|genomes]  Which gnomAD dataset the VCF is (default: read
                              from the file name, gnomad.exomes... or
                              gnomad.genomes...).
  --help                      Show this message and exit.
```

</details>

### annotations load-coverage

Load a gnomAD coverage summary TSV into `gnomad_coverage`, in fixed bins
(100 bases by default). `median_depth` is the lowest per-base median in the
bin. See [SOURCES.md](SOURCES.md#gnomad-coverage).

```bash
vcfclick annotations load-coverage --file gnomad.exomes.v4.0.coverage.summary.tsv.bgz
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-coverage [OPTIONS]

  Load site coverage from a gnomAD coverage summary into fixed bins.

  Each bin of --bin-size bases keeps the lowest per-base median depth
  (median_depth), the mean of the per-base means, the lowest share of samples
  over 20x, and how many bases the file lists in it. The minimum makes "median
  depth at least 20" hold only when every listed base in the bin reaches it.
  Nothing is downloaded; see docs/SOURCES.md.

Options:
  --file FILE                 A gnomAD coverage summary TSV (.tsv or
                              .tsv.bgz), e.g.
                              gnomad.exomes.v4.0.coverage.summary.tsv.bgz.
                              [required]
  --dataset [exomes|genomes]  Which dataset the file covers (default: read
                              from the file name).
  --bin-size INTEGER RANGE    Bases per stored bin.  [default: 100;
                              1<=x<=1000000]
  --replace                   Clear the dataset's stored bins first (default:
                              append, replacing bins with the same start).
  --help                      Show this message and exit.
```

</details>

### annotations load-hgnc

Optional: previous symbols, aliases, HGNC ids and Entrez ids, so a gene list
written with retired symbols resolves (`db trio --genes`). Pass the HGNC
complete-set TSV you downloaded from genenames.org; nothing is fetched. Without
it, current symbols (any case) and Ensembl ids resolve.

```bash
vcfclick annotations load-hgnc hgnc_complete_set.txt
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-hgnc [OPTIONS] TSV

  Load HGNC previous symbols, aliases, HGNC ids and Entrez ids.

  Optional. Pass the HGNC complete-set TSV (hgnc_complete_set.txt from
  genenames.org; nothing is downloaded). Without it, a `db trio --genes` list
  resolves current symbols (any case) and Ensembl gene ids only; with it, a
  retired symbol, an alias, `HGNC:1234` or an Entrez id resolves to the
  current symbol. Needs `vcfclick annotations load` for the coordinates.

Options:
  --keep-existing  Don't truncate gene_aliases before loading (default:
                   replace).
  --help           Show this message and exit.
```

</details>

### annotations load-hpo

Optional: the HPO phenotype-to-gene table behind `annotations hpo-genes`. Pass
`phenotype_to_genes.txt` from a Human Phenotype Ontology release; nothing is
fetched. A file with another header is refused. See [PHENOTYPE.md](PHENOTYPE.md).

```bash
vcfclick annotations load-hpo phenotype_to_genes.txt
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-hpo [OPTIONS] FILE

  Load the HPO phenotype-to-gene table for `annotations hpo-genes`.

  Pass phenotype_to_genes.txt from a Human Phenotype Ontology release
  (github.com/obophenotype/human-phenotype-ontology/releases; nothing is
  downloaded). Its header must be hpo_id, hpo_name, ncbi_gene_id, gene_symbol,
  disease_id. The release is read from a vYYYY-MM-DD in the file name, else
  the load date is recorded.

Options:
  --keep-existing  Don't truncate hpo_gene_terms before loading (default:
                   replace).
  --help           Show this message and exit.
```

</details>

### annotations load-hpo-ontology

Optional: the HPO term graph behind `--hpo-method resnik`. Pass `hp.obo` from
the same Human Phenotype Ontology release as `phenotype_to_genes.txt`; nothing
is fetched, and `hp.json` is not read. Obsolete terms are skipped; a load
replaces the graph. The alt_id and obsolete ids (with replaced_by and
consider) go to `hpo_term_map` for [`annotations hpo-check`](#annotations-hpo-check);
reload hp.obo into a store made before that table existed. See
[PHENOTYPE.md](PHENOTYPE.md#ontology-aware-score---hpo-method-resnik).

```bash
vcfclick annotations load-hpo-ontology hp.obo
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-hpo-ontology [OPTIONS] FILE

  Load the HPO term graph for `--hpo-method resnik`.

  Pass hp.obo from a Human Phenotype Ontology release
  (github.com/obophenotype/human-phenotype-ontology/releases; nothing is
  downloaded; hp.json is not read). The is_a edges of the non-obsolete terms
  replace any graph loaded before. The alt_id, obsolete, replaced_by and
  consider ids go to hpo_term_map, read by the term check of hpo-check, db
  trio --hpo and hpo-diseases. The release is the file's data-version.

Options:
  --help  Show this message and exit.
```

</details>

### annotations load-gene-disease

Optional: gene-disease assertions (`gene_disease`) and disease phenotypes
(`disease_terms`) from one source per run. A load replaces that source's rows
only, so the four sources sit side by side, told apart by the `source` column.

| `--source` | Files | Fills | Obtained |
|---|---|---|---|
| `hpoa` | `phenotype.hpoa` and `genes_to_disease.txt` from one HPO release | `disease_terms` (every aspect but I), `gene_disease` | `--file` twice; nothing is downloaded (HPO licence) |
| `gencc` | GenCC submissions export (TSV) | `gene_disease`, one row per submission | downloaded, or `--file` |
| `clingen` | ClinGen gene-disease validity CSV | `gene_disease`, one row per curation | downloaded, or `--file` |
| `orphanet` | Orphadata Science `en_product6.xml` (genes), `en_product4.xml` (HPO frequencies) | `gene_disease`, `disease_terms` | downloaded, or `--file` once or twice (each file replaces its own table's rows) |

`moi` is one of `AD`, `AR`, `XL`, `XLD`, `XLR`, `MT`, `SD`, `other` (Y-linked,
digenic, polygenic, ...) and `unknown`; `moi_raw` keeps the source's words. For
`hpoa` the modes come from the disease's inheritance (aspect I) rows, with
qualifiers such as incomplete penetrance or sporadic left out and `XL` dropped
next to `XLR` or `XLD`; a disease with two modes (AD and AR) gives one row per
mode. Only OMIM diseases carry modes in `phenotype.hpoa`; its ORPHA rows are
`unknown`, as are all Orphanet rows (product 6 has no mode). `validity` is a
ClinGen class (`Definitive`, `Strong`, `Moderate`, `Limited`, `Disputed`,
`Refuted`, `No Known Disease Relationship`) or GenCC's `Supportive`, which has
no ClinGen counterpart; it is NULL for `hpoa` and `orphanet`. An Orphadata file
whose embedded licence is not CC-BY-4.0 is refused, so an Orphadata Products
file never loads.

`--exclude-omim-derived` drops every row whose disease id is an `OMIM:` id: the
OMIM-sourced rows of the HPO files, and with them every `hpoa` mode of
inheritance. GenCC, ClinGen and Orphanet rows carry MONDO or ORPHA ids, so it
drops none of theirs. The run prints the records read, each count dropped with
its reason, and the rows stored. See [SOURCES.md](SOURCES.md#gene-disease-sources).

```bash
vcfclick annotations load-gene-disease --source hpoa \
    --file phenotype.hpoa --file genes_to_disease.txt --exclude-omim-derived
vcfclick annotations load-gene-disease --source gencc
vcfclick annotations load-gene-disease --source clingen
vcfclick annotations load-gene-disease --source orphanet
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-gene-disease [OPTIONS]

  Load gene-disease assertions and disease phenotypes from one source.

  Fills gene_disease (gene, disease id, mode of inheritance, validity) and,
  for hpoa and orphanet, disease_terms (disease, HPO term, frequency, onset,
  NOT). A load replaces the rows of its own source only. The mode of
  inheritance is one of AD, AR, XL, XLD, XLR, MT, SD, other, unknown; validity
  is a ClinGen class (or GenCC's Supportive). See docs/SOURCES.md for each
  source's licence.

Options:
  --source [hpoa|gencc|clingen|orphanet]
                                  hpoa: HPO phenotype.hpoa +
                                  genes_to_disease.txt (--file, both); gencc:
                                  GenCC submissions TSV; clingen: ClinGen
                                  gene-validity CSV; orphanet: Orphadata
                                  Science en_product6.xml (genes) and
                                  en_product4.xml (HPO frequencies).
                                  [required]
  --file FILE                     A local copy of a source file; repeat for
                                  hpoa and orphanet. Without it gencc, clingen
                                  and orphanet are downloaded (CC0, CC0, CC BY
                                  4.0); hpoa requires it (HPO licence).
  --exclude-omim-derived          Drop every row whose disease id is an OMIM:
                                  id (the OMIM-sourced rows of the HPO files).
  --help                          Show this message and exit.
```

</details>

### annotations load-mondo-xref

Optional: the MONDO SSSOM mappings (`disease_xref`), one row per MONDO id,
predicate (`skos:exactMatch`, `skos:broadMatch`) and other id (OMIM, ORPHA,
DOID, UMLS, ...), with the mapping justification. The file's `Orphanet:` ids
are stored as `ORPHA:`, as `phenotype.hpoa` and Orphadata spell them, so the
table joins `gene_disease` and `disease_terms`. Downloads the current
`mondo.sssom.tsv` (CC BY 4.0) unless `--file` is given; a load replaces the
mappings.

```bash
vcfclick annotations load-mondo-xref
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-mondo-xref [OPTIONS]

  Load the MONDO disease id mappings (SSSOM) into disease_xref.

  One row per (MONDO id, predicate, other id): OMIM, ORPHA, DOID, UMLS and
  more, with the mapping justification. Replaces any mappings loaded before.
  MONDO is CC BY 4.0.

Options:
  --file FILE  Local mondo.sssom.tsv. Downloads the current MONDO release if
               omitted.
  --help       Show this message and exit.
```

</details>

### annotations load-dosage

Optional: the ClinGen dosage sensitivity gene list (`gene_dosage`), one row
per curated gene with its haploinsufficiency (HI) and triplosensitivity (TS)
score. Scores keep ClinGen's numbers: 0 no evidence, 1 little, 2 some,
3 sufficient evidence for dosage pathogenicity, 30 gene associated with an
autosomal recessive phenotype, 40 dosage sensitivity unlikely. `Not yet
evaluated` is NULL. ClinGen data are CC0, so without `--file` the GRCh38 list
is downloaded from the ClinGen FTP site (cached for 7 days). See
[SOURCES.md](SOURCES.md#clingen-dosage-sensitivity).

```bash
vcfclick annotations load-dosage
vcfclick annotations load-dosage --file ClinGen_gene_curation_list_GRCh38.tsv
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-dosage [OPTIONS]

  Load the ClinGen dosage sensitivity gene list into gene_dosage.

  One row per curated gene: haploinsufficiency (HI) and triplosensitivity (TS)
  scores as ClinGen numbers them (0 no evidence, 1 little, 2 some, 3
  sufficient evidence, 30 autosomal recessive phenotype, 40 dosage sensitivity
  unlikely; NULL not yet evaluated), with the disease ids and PMIDs. ClinGen
  data are CC0. Replaces any list loaded before. See docs/SOURCES.md.

Options:
  --file FILE  Local ClinGen_gene_curation_list_GRCh38.tsv. Downloads the
               current list from the ClinGen FTP site if omitted.
  --help       Show this message and exit.
```

</details>

### annotations load-constraint

Optional: gnomAD gene constraint (`gene_constraint`): LOEUF, pLI, missense Z
and the observed/expected pLoF ratio, one row per Ensembl gene from its MANE
Select transcript, else its canonical transcript. Pass the constraint metrics
TSV from the gnomAD downloads page; nothing is fetched, because the gnomAD
terms name no licence for constraint data. v4.1.2 is the default release
(it adds chrX and chrY); the older v4.1 file (autosomes only) also loads. See
[SOURCES.md](SOURCES.md#gnomad-gene-constraint).

```bash
vcfclick annotations load-constraint --file gnomad.v4.1.2.constraint_metrics.tsv.bgz
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-constraint [OPTIONS]

  Load gene constraint (LOEUF, pLI, missense Z) into gene_constraint.

  One row per Ensembl gene, from its MANE Select transcript, else its
  canonical transcript; RefSeq rows are skipped. The file is read from a local
  path because the gnomAD terms name no licence for constraint data
  (docs/SOURCES.md). Replaces any table loaded before.

Options:
  --file FILE  The gene constraint metrics TSV from the gnomAD downloads page
               (gnomad.v4.1.2.constraint_metrics.tsv.bgz, the default release;
               the v4.1 .tsv also loads). Not downloaded.  [required]
  --help       Show this message and exit.
```

</details>

### annotations load-predictor

Optional: in silico predictor scores (`predictor_scores`), one column per
source. AlphaMissense (CC BY 4.0) is downloaded from Zenodo when `--file` is
omitted and refused unless its sha256 is the pinned one. REVEL, BayesDel,
CADD and SpliceAI are non-commercial: pass your own file; a notice prints at
load. `--genes` / `--regions` load target genes only (tabix regions when the
file is indexed). A file that names GRCh37 / hg19 is refused unless
`--assume-grch38`. See [PREDICTORS.md](PREDICTORS.md).

```bash
vcfclick annotations load-predictor --source alphamissense
vcfclick annotations load-predictor --source revel --file revel-v1.3_all_chromosomes.zip --genes BRCA1,TP53
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-predictor [OPTIONS]

  Load in silico predictor scores into predictor_scores.

  One column per source (alphamissense, revel, bayesdel_noaf, cadd_phred,
  spliceai_max); a load fills its own column and leaves the others. Where a
  file scores an allele twice, the highest score is kept. With a tabix index
  next to the file, --regions / --genes read only those regions.

  AlphaMissense predictions are CC BY 4.0. Without --file the file is
  downloaded and refused unless its sha256 is the pinned Zenodo release; a
  --file with another hash loads and the hash is recorded. REVEL, BayesDel,
  CADD and SpliceAI are free for non-commercial use only: they are read from
  your own copy and recorded with redistribution 'no'. The store is GRCh38: a
  file whose name or header names GRCh37 / hg19, or a REVEL file with no
  grch38_pos column, is refused unless --assume-grch38 is given. See
  docs/PREDICTORS.md.

Options:
  --source [alphamissense|revel|bayesdel|cadd|spliceai]
                                  The predictor the file holds.  [required]
  --file FILE                     The score file (gzip, bgzip, zip or plain).
                                  Required for every source but alphamissense,
                                  which is downloaded from Zenodo when
                                  omitted.
  --regions FILE                  BED file: keep only the rows inside these
                                  intervals.
  --genes TEXT                    Gene symbols (comma-separated or repeated):
                                  keep only the rows inside these genes, from
                                  the GENCODE coordinates of `annotations
                                  load`.
  --append                        Keep this source's scores loaded before
                                  (default: replace them). Other sources'
                                  columns are never touched.
  --release TEXT                  The release to record when the file name and
                                  header name none.
  --assume-grch38                 Load a file whose name or header names
                                  GRCh37 / hg19 (or a REVEL file with no
                                  grch38_pos column), which is refused by
                                  default: its positions are taken as GRCh38.
  --help                          Show this message and exit.
```

</details>

### annotations load-repeats

Optional: the repeat mask of PM4 and BP3 (`repeat_regions`). An in-frame
indel inside a loaded repeat is not PM4 and may be BP3; without a mask
both are `not_evaluable` for an in-frame indel. Reads your own UCSC
`simpleRepeat.txt.gz` (every row), UCSC `rmsk.txt.gz` (the `Simple_repeat`,
`Low_complexity` and `Satellite` rows only) or a BED. A file is read as
`rmsk` only when its column 10 is a strand, so a BED12 with numeric contig
names stays a BED. UCSC data are for
research use, so nothing is downloaded and the source is recorded with
redistribution `no`. See [ACMG.md](ACMG.md#protein-criteria).

```bash
vcfclick annotations load-repeats --file simpleRepeat.txt.gz
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-repeats [OPTIONS]

  Load the repeat mask of PM4 and BP3 into repeat_regions.

  An in-frame indel inside a loaded repeat is not PM4 and may be BP3.
  RepeatMasker rows are kept for the tandem classes only (Simple_repeat,
  Low_complexity, Satellite). Recorded with redistribution 'no'. Replaces any
  mask loaded before. See docs/ACMG.md and docs/SOURCES.md.

Options:
  --file FILE  Your own UCSC simpleRepeat.txt(.gz) or rmsk.txt(.gz) table
               dump, or a BED (chrom, start, end[, name]). Not downloaded:
               UCSC data are for research use.  [required]
  --help       Show this message and exit.
```

</details>

### annotations load-domains

Optional: your BED of hotspots or critical, well-established functional
domains (`protein_domains`), GRCh38 genomic coordinates. A missense variant
inside a region meets PM1 (Moderate); a repeat inside a region is no BP3.
PM1 reads no domain database: without this BED or a CSpec hotspot it is
`not_evaluable`. See [ACMG.md](ACMG.md#protein-criteria).

```bash
vcfclick annotations load-domains --file domains.bed
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-domains [OPTIONS]

  Load your domain BED into protein_domains for PM1.

  A missense variant inside a loaded region meets PM1 (Moderate). The BED is
  your assertion that each region is a hotspot or a critical domain without
  benign variation (Richards 2015). Replaces any BED loaded before.

Options:
  --file FILE  A BED of critical, well-established functional domains or
               hotspots (chrom, start, end[, name]), GRCh38, genomic
               coordinates.  [required]
  --help       Show this message and exit.
```

</details>

### annotations load-cspec

Optional: the ClinGen VCEP specifications of the CSpec registry
(cspec.genome.network) into `cspec_specs` and `cspec_rules`: which criteria
each expert panel uses and at which strengths, from the registry's fields,
and the hand-read thresholds of `annotations/cspec_curated.json` (AF
cut-offs, predictor bands, SpliceAI cut-offs, PM1 residues, PP2 / BP1,
PVS1 strengths by tree leaf, exon or codon),
each checked against the text it was read from. `db evidence --acmg` then
applies the specification of a variant's gene; `--acmg-generic` ignores
them. A snapshot whose text no longer matches a curated entry is refused
and the store is left as it was; `--allow-stale` loads it, those entries
as `auto` (not applied). With transcripts loaded it prints how many PVS1
strength rules are on a MANE Select model of the store (the rules name
GENCODE v45 models, version included) and warns on stderr with the ids
of the others, which apply nothing. CC0 1.0, attribution requested. See
[ACMG.md](ACMG.md#clingen-vcep-specifications-cspec).

```bash
vcfclick annotations load-cspec
vcfclick annotations load-cspec --save cspec-2026-12-17
vcfclick annotations load-cspec --dir cspec-2026-12-17
```

<details><summary>options</summary>

```
Usage: vcfclick annotations load-cspec [OPTIONS]

  Load ClinGen VCEP specifications (CSpec) into cspec_specs and cspec_rules.

  Every Released specification of the CSpec registry (cspec.genome.network) is
  loaded: which criteria each panel uses and at which strengths, from the
  registry's own fields, and the hand-read thresholds of the shipped curation
  file (AF cut-offs, predictor bands, PM1 residues, PP2 / BP1), each checked
  against the text it was read from. `db evidence --acmg` then applies a
  gene's specification; --acmg-generic ignores them. CC0 1.0, attribution
  requested. Replaces the specifications loaded before. See docs/ACMG.md.

Options:
  --dir DIRECTORY   A saved CSpec snapshot: api_svis.json and svi/GNxxx.json
                    (as --save writes). Without it the registry is fetched.
  --save DIRECTORY  Where to keep the fetched snapshot (default: a temporary
                    directory, removed after the load). Not with --dir.
  --curated FILE    A curation file to use instead of the one shipped
                    (annotations/cspec_curated.json).
  --allow-stale     Load even when curated thresholds no longer match their
                    specification's text; they are kept as 'auto' and not
                    applied. Without it such a load is refused and the store
                    is unchanged.
  --help            Show this message and exit.
```

</details>

### annotations hpo-genes

Gene symbols annotated to HPO terms, one per line, ranked by phenotype score
(see [PHENOTYPE.md](PHENOTYPE.md#how-the-score-is-computed)), then by how many
of the requested terms each gene carries. The output is a `db trio --gene-file`.
Needs `annotations load-hpo`. See [PHENOTYPE.md](PHENOTYPE.md).

```bash
vcfclick annotations hpo-genes HP:0001250,HP:0001263 --min-terms 2 > hpo_genes.txt
vcfclick db trio fam1 --proband PROBAND --gene-file hpo_genes.txt
```

<details><summary>options</summary>

```
Usage: vcfclick annotations hpo-genes [OPTIONS] TERMS...

  Genes annotated to HPO terms, one symbol per line.

  TERMS are HP ids (HP:0001250): comma lists, repeated arguments, or @FILE
  with one term per line. A term includes its descendants' genes. Genes are
  ordered by score (the information content of the terms they carry over that
  of all the known terms, 0..1), then by how many of the terms they carry,
  then symbol, so the output is ready for `db trio --gene-file`. Needs
  `vcfclick annotations load-hpo`. HPO spells genes as NCBI does; a symbol
  GENCODE retired resolves after `annotations load-hgnc`.

Options:
  --min-terms INTEGER RANGE  Keep genes annotated to at least this many of the
                             requested terms.  [default: 1; x>=1]
  --format [list|tsv|json]   list: one gene symbol per line; tsv: gene_symbol,
                             n_terms, terms, score; json: a list of objects
                             with those keys.  [default: list]
  --ignore-unknown           Skip terms the loaded HPO file has no genes for
                             (default: error).
  --method [ic|resnik]       Score: ic (exact term matches) or resnik (best-
                             match Resnik average; also lists genes annotated
                             to a parent of a term; needs `annotations load-
                             hpo-ontology`).  [default: ic]
  --help                     Show this message and exit.
```

</details>

### annotations hpo-check

Check a patient's HPO terms against the loaded hp.obo: each term's status
(current, alt_id, replaced, obsolete, unknown, not_phenotype, invalid,
unchecked), the id it is scored as, its name and a summary. `db trio --hpo`,
`hpo-diseases` and `benchmark-rank hpo-only` map terms the same way. Warnings
on stderr. Exit 0 for any terms; non-zero only when the annotation store
cannot be opened. See
[PHENOTYPE.md](PHENOTYPE.md#6-checking-the-terms-annotations-hpo-check).

```bash
vcfclick annotations hpo-check @proband_terms.txt
vcfclick annotations hpo-check "HP:0001250 Seizure, HP:0000480" --format json
```

<details><summary>options</summary>

```
Usage: vcfclick annotations hpo-check [OPTIONS] TERMS...

  Check a patient's HPO terms against the loaded hp.obo before scoring.

  TERMS: ids separated by commas, whitespace or newlines, each optionally
  followed by its name (`HP:0001250 Seizure`), or @FILE with one term per
  line. Each term gets a status: current, alt_id (mapped to the primary id),
  replaced (obsolete, mapped to replaced_by), obsolete (no single replacement;
  the consider ids are listed), unknown, not_phenotype (outside Phenotypic
  abnormality HP:0000118, e.g. a mode of inheritance or an onset), invalid, or
  unchecked (no hp.obo loaded). `db trio --hpo`, `hpo-diseases` and
  `benchmark-rank hpo-only` apply the same mapping. Warnings go to stderr; the
  exit status is 0 whatever the terms are, and non-zero only when the
  annotation store cannot be opened.

  See docs/PHENOTYPE.md#6-checking-the-terms-annotations-hpo-check.

Options:
  --format [tsv|json]  tsv: one row per input term, the summary on stderr;
                       json: the terms and the summary in one document.
                       [default: tsv]
  --help               Show this message and exit.
```

</details>

### annotations build-disease-ic

Compute `disease_ic`, the per-term information content and background
frequency over the diseases of `disease_terms`, after `load-hpo-ontology` and
`load-gene-disease --source hpoa` (or `orphanet`). Rerun after either loader:
the disease method refuses a table built from other inputs. See
[PHENOTYPE.md](PHENOTYPE.md#5-disease-method-hpo-method-disease).

```bash
vcfclick annotations build-disease-ic
```

<details><summary>options</summary>

```
Usage: vcfclick annotations build-disease-ic [OPTIONS]

  Compute disease_ic: for every HPO term, its information content and LIRICAL
  background frequency over the diseases of disease_terms. Needs `load-hpo-
  ontology` and `load-gene-disease --source hpoa` (or orphanet). Rerun after
  either changes; `hpo-diseases` and `db trio --hpo-method disease` refuse a
  stale table.

Options:
  --help  Show this message and exit.
```

</details>

### annotations hpo-diseases

Diseases ranked for a patient's terms by log10 likelihood ratio, with the
Resnik best-match average, matched and unmatched terms and genes. Prints the
HPO attribution line on stderr (and as `attribution` in JSON).

```bash
vcfclick annotations hpo-diseases HP:0001250,HP:0001263 \
    --hpo-exclude HP:0000518 --hpo-weight HP:0001263=2 --format json
```

<details><summary>options</summary>

```
Usage: vcfclick annotations hpo-diseases [OPTIONS] TERMS...

  Diseases ranked by a LIRICAL-style likelihood ratio for the patient's HPO
  terms (TERMS: comma lists, repeated, or @FILE), with the Resnik best-match
  average, the matched and unmatched terms and the disease's genes. Needs
  `annotations build-disease-ic`.

  See docs/PHENOTYPE.md#5-disease-method-hpo-method-disease.

Options:
  --hpo-weight TEXT      HP:nnnnnnn=W (repeatable): multiply that term's log10
                         LR and its best-match weight by W; W=0 leaves the
                         term out.
  --hpo-exclude TEXT     A term the patient was shown NOT to have (repeatable,
                         comma lists, @FILE). A disease annotated to it is
                         penalised.
  --limit INTEGER RANGE  At most this many diseases.  [default: 20; x>=1]
  --format [tsv|json]    [default: tsv]
  --help                 Show this message and exit.
```

</details>

### annotations fetch-literature

Caches PMIDs, titles, years and journals per gene symbol (NCBI PubTator3)
or variant (NCBI LitVar2) in the annotation store. Off by default: nothing
is sent unless this command runs. It prints every identifier before it is
sent, refuses anything that is not a gene symbol, rsID or HGVS string, and
never sends sample ids, case names, HPO terms or genotypes. At most 3
requests per second, with retries on HTTP 429 and 5xx. A cached query is
not sent again unless `--refresh`; `--offline` reports cache hits and
misses without touching the network. Details, including what each option
sends: [LITERATURE.md](LITERATURE.md).

```bash
vcfclick annotations fetch-literature --genes BRCA1,PTEN
vcfclick annotations fetch-literature --variants rs80357906 --variants "BRCA1 c.5266dupC"
vcfclick annotations fetch-literature --from-case fam1 c1 --dry-run
vcfclick annotations fetch-literature --from-case fam1 c1 --case-variants
vcfclick annotations fetch-literature --genes BRCA1 --offline
```

`--case-variants` with `--from-case` adds the case's candidate variants
as `GENE c.` HGVS; without it only gene symbols of a case are sent.
`--variants` always takes a value. When the annotation store has a gene
table, every gene symbol (and HGVS gene) must be in it; without one, an
`@FILE` needs `--allow-unchecked-genes`, since sample and family ids have
a symbol's shape. An HGVS string needs a gene or an accession. Exit code
2: an identifier was refused and nothing was sent. Exit code 1: some
queries failed after their retries; the others were cached.

<details><summary>options</summary>

```
Usage: vcfclick annotations fetch-literature [OPTIONS]

  Cache PMIDs, titles, years and journals per gene or variant.

  Off by default: nothing is sent unless this command runs. Gene symbols go to
  NCBI PubTator3, rsIDs and HGVS strings to NCBI LitVar2 (and the PMIDs
  LitVar2 returns to PubTator3, for their titles). Every identifier is printed
  before it is sent. Gene symbols, and the gene of each HGVS, must be in the
  annotation store's gene tables when those are loaded. No sample id, case
  name, HPO term or genotype is ever sent. At most 3 requests per second; HTTP
  429 and 5xx are retried with backoff. A cached query is not sent again
  unless --refresh. Abstracts are not stored. See docs/LITERATURE.md.

Options:
  --genes SYM[,SYM...]|@FILE      Gene symbols to look up in NCBI PubTator3.
                                  Repeatable.
  --variants RSID|HGVS[,...]|@FILE
                                  rsIDs or HGVS strings (with a gene symbol or
                                  a transcript: `BRCA1 c.68_69del`) to look up
                                  in NCBI LitVar2. Repeatable.
  --from-case DB NAME             Send the gene symbols of the top candidates
                                  of case NAME of database DB (its latest
                                  run).
  --case-variants                 With --from-case, also send the candidates'
                                  variants as `GENE c.` HGVS. Without it no
                                  variant of a case is sent.
  --allow-unchecked-genes         Send identifiers read from an @FILE when the
                                  annotation store has no gene table to check
                                  their gene symbols against (`annotations
                                  load`).
  --max-per-query INTEGER RANGE   PMIDs kept per gene or variant, in the
                                  source's order (PubTator3: relevance;
                                  LitVar2: newest PMID first).  [default: 20;
                                  1<=x<=200]
  --refresh                       Fetch again what the cache already holds.
  --dry-run                       Print what would be sent and what is cached;
                                  send nothing.
  --offline                       Never touch the network: report cache hits
                                  and misses only.
  --help                          Show this message and exit.
```

</details>

### annotations sources

Where each loaded annotation source came from: release, licence (SPDX id),
redistribution flag, sha256 of the file loaded, load time (UTC) and the
vcfclick version that loaded it. Every `annotations load*` command writes one
row for its source and replaces it on a reload. Licences and how to obtain
each source: [SOURCES.md](SOURCES.md).

```bash
vcfclick annotations sources
vcfclick annotations sources --format json
```

The JSON is stable: an object with one key, `sources`, a list ordered by
`source`, each entry with exactly these keys.

```json
{
  "sources": [
    {
      "source": "clinvar",
      "release": "2024-05-01",
      "license_spdx": "LicenseRef-NCBI-public-domain",
      "redistribution": "attribution",
      "file_sha256": "9f2c…",
      "loaded_at": "2026-12-12T10:04:31Z",
      "loader_version": "0.17.0"
    }
  ]
}
```

`release` is `null` when the file names none; `loader_version` is `null` for a
row written before that column existed. A store with no row prints
`{"sources": []}`.

<details><summary>options</summary>

```
Usage: vcfclick annotations sources [OPTIONS]

  Where each loaded annotation source came from, and its licence.

  One row per loader (clinvar, gnomad, gencode_genes, gencode_transcripts,
  hgnc_aliases, hpo, hpo_ontology, clingen_dosage, gnomad_constraint,
  gnomad_coverage) and per gene-disease file (hpoa, hpo_genes_to_disease,
  gencc, clingen_validity, orphanet_genes, orphanet_phenotypes, mondo_sssom)
  and per predictor (alphamissense, revel, bayesdel, cadd, spliceai): release,
  SPDX licence, redistribution (allowed | attribution | no), sha256 of the
  file loaded, load time (UTC) and the vcfclick version that loaded it. A
  source loaded before vcfclick recorded provenance has no row until it is
  loaded again. The literature sources (pubtator3, litvar2) have a row once
  `fetch-literature` ran: release is the fetch date, no sha256. See
  docs/SOURCES.md.

Options:
  --format [text|json]  text: one line per source; json: {"sources": [...]}
                        with every column.  [default: text]
  --help                Show this message and exit.
```

</details>

## Export & sharing

Move databases between machines and backends.

### db export

Write an ingestion back to VCF, whole or sliced by region, BED, gene, samples or a SQL condition. `.vcf.gz` output is BGZF, so `tabix -p vcf` indexes it. Genotypes are stored sparsely: a sample recorded as a no-call at ingest (`missing_genotypes`, on by default) is written `./.`, and a sample with no stored call at all is written `0/0` by default (`--absent-as nocall` for `./.`). An ingestion made with `--no-record-missing` has no recorded no-calls, so every absent sample follows the `--absent-as` rule; samples whose 0/0 calls were stored (`--keep-reference`, `--keep-reference-samples`) keep true no-calls, so a sample with no row is written `./.` and the others follow the rule above (the header names the stored samples). Phase, PL/GL, and the difference between FILTER `PASS` and `.` are not recoverable and the header says so.

```bash
vcfclick db export cohort -o cohort.vcf.gz
vcfclick db export cohort -o brca1.vcf.gz --gene BRCA1 --samples S1,S2 --pass-only
vcfclick db export cohort -o - --where "info_AF < 0.01" --sites-only | bcftools view -H | wc -l
```

<details><summary>options</summary>

```
Usage: vcfclick db export [OPTIONS] NAME

  Export an ingestion to VCF, optionally sliced by region, gene, samples or
  SQL.

Options:
  -o, --out TEXT            Output path: .vcf.gz (BGZF, tabix-indexable),
                            .vcf, or - for stdout.  [required]
  --ingest-id TEXT          Ingestion to export (required when the database
                            has several).
  --samples TEXT            Comma-separated sample IDs to keep.
  --region TEXT             chr1, chr1:1000 or chr1:1000-2000 (repeatable).
  --regions-bed FILE        BED file of regions.
  --gene TEXT               Only variants in this gene (needs `vcfclick
                            annotations load`).
  --flank INTEGER           Extend --gene by this many bp each side.
                            [default: 0]
  --where TEXT              Extra SQL condition on the variants table, e.g.
                            "info_AF < 0.01".
  --pass-only               Only variants whose FILTER is PASS or unset.
  --sites-only              No genotypes: write the first eight columns only.
  --absent-as [ref|nocall]  How to write samples with no stored genotype and
                            no recorded no-call (recorded no-calls are always
                            ./.; ignored for samples whose 0/0 calls were
                            stored (--keep-reference, --keep-reference-
                            samples), where absent always means no-call).
                            [default: ref]
  --help                    Show this message and exit.
```

</details>

### db dump

Export all tables to Parquet files.

```bash
vcfclick db dump trio -o dump/
```

<details><summary>options</summary>

```
Usage: vcfclick db dump [OPTIONS] NAME

  Export all tables from a named database to Parquet files.

Options:
  --out DIRECTORY  Output directory (default: ./<name>-dump/).
  --help           Show this message and exit.
```

</details>

### db ingest-parquet

Ingest a `db dump` Parquet set into a database.

```bash
vcfclick db ingest-parquet trio dump/
```

<details><summary>options</summary>

```
Usage: vcfclick db ingest-parquet [OPTIONS] NAME DUMP_DIR

  Ingest a Parquet dump (produced by `db dump`) into NAME.

Options:
  --cohort TEXT     Cohort label to assign to the imported data.  [default:
                    default]
  --ingest-id TEXT  Stable upload identifier (UUID4 if omitted). Reuse to
                    replace prior data.
  --help            Show this message and exit.
```

</details>

### db push

Bundle a database as a portable tar.gz. The bundle's `info_extra` keeps
only keys (and CSQ subfields) declared open in `ingest/routing.py`.
Predictor keys under non-commercial or unverified licences (REVEL, CADD,
SpliceAI, BayesDel, Pangolin, dbNSFP) and undeclared keys are removed,
and every push prints the list per source and licence. The database
itself is not changed. See [Bundles](BUNDLES.md).

```bash
vcfclick db push trio trio.tar.gz
vcfclick db push trio trio.tar.gz --include-restricted-annotations   # private copy
```

<details><summary>options</summary>

```
Usage: vcfclick db push [OPTIONS] NAME OUT_PATH

  Dump a database and bundle it as a portable tar.gz file.

  The bundle's copy of variants.info_extra keeps only keys declared open; the
  database itself is not changed. Every push prints what was removed or kept,
  per source and licence.

Options:
  --include-restricted-annotations
                                  Keep every info_extra key and CSQ subfield
                                  in the bundle, including predictor scores
                                  under non-commercial or unverified licences
                                  (REVEL, CADD, SpliceAI, BayesDel, Pangolin,
                                  dbNSFP) and keys not declared open. By
                                  default only open keys are kept.
  --help                          Show this message and exit.
```

</details>

### db pull

Restore a database from a tar.gz bundle (file or HTTPS URL).

```bash
vcfclick db pull demo https://.../demo.tar.gz
```

<details><summary>options</summary>

```
Usage: vcfclick db pull [OPTIONS] NAME SOURCE

  Restore a database from a tar.gz bundle (HTTPS URL or local file).

Options:
  --help  Show this message and exit.
```

</details>

## Interactive UIs

Optional extras (`vcfclick[tui]`, `vcfclick[web]`).

### tui

Launch the terminal UI (Locus / Operations / SQL / Ingest panes; chDB and DuckDB). See [TUI.md](TUI.md).

```bash
vcfclick tui --db trio
```

<details><summary>options</summary>

```
Usage: vcfclick tui [OPTIONS]

  Launch the optional terminal UI.

Options:
  --db TEXT  Database to open initially.
  --help     Show this message and exit.
```

</details>

### web

Launch the local browser UI (SQL, NL→SQL, trio, combine). See [WEB.md](WEB.md).

```bash
vcfclick web trio
```

<details><summary>options</summary>

```
Usage: vcfclick web [OPTIONS] NAME

  Launch the optional web UI for database NAME.

Options:
  --port INTEGER  Port to bind.  [default: 8765]
  --host TEXT     Interface to bind. Defaults to localhost; this is a single-
                  user local tool with no authentication — only change this if
                  you understand the exposure.  [default: 127.0.0.1]
  --no-browser    Do not open a browser automatically.
  --curate        Enable opt-in interactive case creation, ACMG criterion
                  tagging, and case finalization from the browser (localhost
                  only; uses a per-session CSRF token).
  --bam-dir PATH  Opt-in directory of indexed `<sample>.bam` / `<sample>.cram`
                  files for read-only IGV-style SVG pileup tracks in the
                  Variant Inspector.
  --help          Show this message and exit.
```

</details>

### db roh / db upd

Detect autosomal Runs of Homozygosity (`F_ROH`, imprinted chromosomes, gene overlaps) and screen a trio proband for chromosome-level uniparental disomy (UPD). Research preview, not clinical.

```bash
vcfclick db roh fam1 --sample PRO --min-variants 20 --min-mb 1.0 --format json
vcfclick db upd fam1 --proband PRO --min-informative 5 --format json
```

### db mito

Screen mitochondrial (`chrM` / `MT`) heteroplasmy from `AD`/`DP`, maternal transmission shift (`expanded`, `contracted`, `concordant`, `de_novo_or_below_lod`), paternal QC flags, canonical rCRS pathogenic loci, and local ClinVar. Research preview, not clinical.

```bash
vcfclick db mito fam1 --proband PRO --min-heteroplasmy 0.05 --min-dp 10 --format json
```

### db pgx

Screen a sample across the curated GRCh38 CPIC Level A pharmacogenomics SNV panel (`CYP2C19`, `CYP2C9`, `DPYD`, `TPMT`, `NUDT15`, `SLCO1B1`, `VKORC1`, `CYP4F2`, `UGT1A1`, `IFNL3`, `G6PD`). Research preview, not clinical.

```bash
vcfclick db pgx fam1 --sample PRO --min-gq 20 --format json
```

### db sv

Screen CNVs and structural variants (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `<CNV>`, `BND`, `INFO/SVTYPE`, and indels `>= 50` bp) with copy number (`FORMAT/CN`), trio inheritance, GENCODE gene overlap, ClinGen HI/TS dosage sensitivity, and ACMG SF v3.2 hits. Research preview, not clinical.

```bash
vcfclick db sv fam1 --proband PRO --sv-type DEL --min-size 50 --format json
```

### db str

Screen repeat-expansion calls from ExpansionHunter / GangSTR / TRGT VCFs (`INFO/REPID`, `INFO/RU`, `FORMAT/REPCN`, `FORMAT/REPCI`) against curated GRCh38 clinical repeat-expansion thresholds (`HTT`, `FMR1`, `C9orf72`, `DMPK`, `CNBP`, `FXN`, `AR`, `ATXN1/2/3/7`, `CACNA1A`, `TBP`, `RFC1`, `PABPN1`, `CSTB`). Research preview, not clinical.

```bash
vcfclick db str fam1 --sample PRO --format json
vcfclick db str fam1 --sample PRO --all-loci
```

### annotations extract-hpo

Offline, NegEx-style negation-aware clinical notes → HPO extractor (`observed` vs `excluded`, plus ready-to-paste `--hpo` / `--hpo-exclude` flags).

```bash
vcfclick annotations extract-hpo "3yo with intractable seizures and GDD; no ataxia." --format flags
vcfclick annotations extract-hpo --file note.txt --format json
```
