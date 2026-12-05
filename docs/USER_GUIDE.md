# User Guide

This page describes the main CLI workflows for local vcfclick databases.

## Database Names And Home Directory

Each database is a named directory under:

```text
~/.vcfclick/dbs/<name>/
```

Set `VCFCLICK_HOME` to isolate projects or avoid your real home
directory during testing:

```bash
VCFCLICK_HOME=/tmp/vcfclick-demo vcfclick db list
```

Database names are managed with:

```bash
vcfclick db create my-cohort
vcfclick db list
vcfclick db info my-cohort
vcfclick db path my-cohort
vcfclick db rm my-cohort
```

## Prepare VCF Input

vcfclick stores one ALT allele per row. Decompose multi-allelic records
before ingest, or pass `--split-multiallelic` to `db ingest` (same
splitting, no left-alignment):

```bash
bcftools norm -m - input.vcf.gz | bgzip > normalised.vcf.gz
tabix -p vcf normalised.vcf.gz
```

A record with no ALT allele (`ALT` is `.`, as `bcftools mpileup` without
`-v` writes) is refused as well: vcfclick stores variant sites only.
Drop such records with `bcftools view -e 'ALT="."' input.vcf.gz -Oz -o
sites.vcf.gz`.

The `.tbi` index is required for parallel ingestion and useful for
range-aware splitting.

Preview field routing:

```bash
vcfclick discover normalised.vcf.gz
```

`discover` reports which INFO/FORMAT fields land in typed columns and
which go into `info_extra` or `format_extra` maps.

## Ingest One VCF

```bash
vcfclick db create my-cohort

vcfclick db ingest my-cohort normalised.vcf.gz \
  --cohort case \
  --ingest-id batch_a
```

Important options:

| Option | Meaning |
|---|---|
| `--cohort` | logical cohort label stored on `samples.cohort` |
| `--ingest-id` | stable upload identifier; reuse it to replace prior data |
| `--workers` | parallel worker count, default `4` |
| `--serial` | force the single-process ingester |

Rows are not merged across ingestions. The same variant in two
different `ingest_id`s remains two variant rows because QC and INFO
origin can differ.

The parallel ingester plans one position range per worker from the
`.tbi` index (or from one counting pass over the file when there is no
index) and lands the same rows as `--serial`. Before it writes to the
database it compares the number of variants the workers staged against
the record count the index carries. When the two differ it stops with
both numbers and writes nothing; the usual cause is an index older than
the VCF, fixed by `tabix -f -p vcf FILE`. A failed parallel ingest
removes its staging directory under the database.

## Ingest Many Per-Sample VCFs

Directory mode:

```bash
vcfclick db ingest-batch my-cohort \
  --from-dir per_sample_vcfs/ \
  --cohort study1
```

Manifest mode:

```bash
vcfclick db ingest-batch my-cohort \
  --manifest samples.tsv \
  --cohort fallback
```

Manifest columns:

| Column | Required | Meaning |
|---|---:|---|
| `vcf_path` | yes | path to the VCF |
| `sample_id` | no | sample override |
| `ingest_id` | no | upload identifier override |
| `cohort` | no | cohort override |

## Combine Call Sets

To merge several VCFs *before* ingest, vcfclick has two tools that solve
different problems:

```bash
# Disjoint samples → one joint multi-sample VCF (wraps bcftools merge).
# Use for assembling a trio/cohort from separate per-sample VCFs.
vcfclick merge proband.vcf.gz father.vcf.gz mother.vcf.gz -o trio.vcf.gz

# Call sets that may SHARE samples (two callers, or pre/post a filter) →
# union with set= provenance and priority resolution. The GATK3
# CombineVariants that GATK4 removed.
vcfclick combine gatk.vcf.gz deepvariant.vcf.gz -o consensus.vcf.gz \
    --min-callsets 2
```

`combine` annotates each record with `set=` (which inputs it came from,
`Intersection` when all), resolves a shared sample by input priority,
and can keep only consensus sites with `--min-callsets`. See
[Combining call sets](COMBINE.md), including the GATK3 equivalence.

## Trio / Family Analysis

With a pedigree loaded, vcfclick reports candidate variants under
Mendelian inheritance models:

```bash
vcfclick db ingest fam1 trio.vcf.gz --cohort trio --keep-reference
vcfclick db ped fam1 fam1.ped
vcfclick db trio fam1 --proband CHILD --category denovo
```

See [Trio / family analysis](TRIO.md) for the PED format, the de-novo /
recessive / dominant models, the quality gates, and why de-novo needs
`--keep-reference` (or `--keep-reference-samples` for the parents only).

## Query A Database

Run SQL directly:

```bash
vcfclick db query my-cohort \
  "SELECT count(*) AS variants FROM variants"
```

Use explicit limits when returning rows:

```bash
vcfclick db query my-cohort \
  "SELECT chrom, pos, ref, alt, qual
   FROM variants
   WHERE chrom = 'chr17'
     AND pos BETWEEN 43000000 AND 43200000
   ORDER BY pos
   LIMIT 20"
```

For allele frequency and hom-ref patterns, read
[Schema Reference: Common Query Patterns](SCHEMA.md#common-query-patterns).

## Inspect Stored Data

Basic counts and ingestions:

```bash
vcfclick db info my-cohort
```

Field population and overflow keys:

```bash
vcfclick db stats my-cohort
```

`stats` is the post-ingest complement to `discover`: it tells you what
actually appeared in stored data. It is currently implemented for chDB;
on DuckDB, use `vcfclick db info` for basic counts.

## Compare Cohorts

If two cohort labels exist in the same database:

```bash
vcfclick db diff my-cohort \
  --cohort-a case \
  --cohort-b control \
  --top 50
```

This reports per-variant allele-frequency differences using cohort
sizes from `samples`, not from sparse `genotypes`.

## Export And Import Parquet

Export all tables:

```bash
vcfclick db dump my-cohort --out my-cohort-export/
```

Import into another database:

```bash
vcfclick db create imported
vcfclick db ingest-parquet imported my-cohort-export/ \
  --cohort imported \
  --ingest-id import_a
```

Parquet export is the bridge to DuckDB, Spark, BigQuery, Snowflake,
Iceberg, and backend migration.

## Share A Database Bundle

Create a portable `.tar.gz` bundle:

```bash
vcfclick db push my-cohort my-cohort.tar.gz
```

Restore from a local file:

```bash
vcfclick db pull restored ./my-cohort.tar.gz
```

Restore from HTTPS:

```bash
vcfclick db pull restored \
  https://example.org/path/to/my-cohort.tar.gz
```

Bundles contain Parquet exports, not backend-specific database files,
so they are suitable for sharing and backend migration.

## Work With The TUI

```bash
vcfclick tui --db my-cohort
```

The TUI is optional and requires the `vcfclick[tui]` extra. See
[Terminal UI](TUI.md).

## Use Natural-Language SQL Through MCP

MCP is optional. It lets an MCP client ask vcfclick for schema context,
gene coordinates, and SQL execution while keeping generated SQL visible.

See [MCP and annotations](MCP.md).
