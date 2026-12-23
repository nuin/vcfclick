# Schema reference

Every vcfclick cohort database uses the same core logical tables. This
page lists every column and the query conventions users need to keep in
mind. The authoritative sources are the SQL files in
[`schema/`](../schema/); this doc flattens them for SQL writers.

  | Table | Cardinality | Sort key |
  |---|---|---|
  | [`variants`](#variants) | one row per `(ingest_id, chrom, pos, ref, alt)` | `(ingest_id, chrom, pos, ref, alt)` |
  | [`genotypes`](#genotypes) | sparse — only non-reference calls | `(ingest_id, chrom, pos, ref, alt, sample_id)` |
  | [`samples`](#samples) | one row per `(ingest_id, sample_id)` | `(ingest_id, sample_id)` |
  | [`ingestions`](#ingestions) | one row per VCF upload | `ingest_id` |
  | [`missing_genotypes`](#missing_genotypes) | one row per fully missing (`./.`) call | `(ingest_id, chrom, pos, ref, alt, sample_id)` |
  | [`consequences`](#consequences) | one row per VEP `CSQ` / SnpEff `ANN` / bcftools `BCSQ` entry that belongs to the variant's ALT | `(ingest_id, chrom, pos, ref, alt, source, entry)` |
  | [`pedigree`](#pedigree-and-populations) | one row per `(ingest_id, sample_id)`, loaded by `db ped` | `(ingest_id, sample_id)` |
  | [`populations`](#pedigree-and-populations) | one row per `(ingest_id, sample_id)`, loaded by `db panel` | `(ingest_id, sample_id)` |

On chDB, all tables use `ReplacingMergeTree` keyed by
`ingested_at`. Re-ingesting under the same `ingest_id` is idempotent:
chDB dedupes on merge. Use `SELECT ... FROM <table> FINAL` to force
dedup at query time if you need an immediately consistent count.

On DuckDB, vcfclick mirrors the same logical schema with DuckDB-native
tables.

---

## Four conventions you have to internalise

**0. Absent rows are per sample.** For a sample with `samples.ref_rows_kept = 1`
an absent row at a site is a no-call or a partial call, never `0/0`. For any
other sample an absent row is `0/0` unless `missing_genotypes` records a
no-call. A database can hold both kinds (`--keep-reference-samples`), so
the rule is chosen per sample, not per database. `n_called`, `an_called`,
`ac_called` and `missing_genotypes` cover every sample whether or not it is
kept.

1. **`genotypes` is sparse.** Only non-reference calls are stored.
   A sample absent from `genotypes` at `(chrom, pos, ref, alt)` is
   `0/0` by convention, unless `ref_rows_kept = 1` for that sample (see 0). **Never write `LEFT JOIN … WHERE g.gt IS NULL`**
   to find hom-ref samples — they're just not there. Derive hom-ref
   counts by subtraction:
   `hom_ref = total_samples_in_cohort − count(genotypes) − count(missing_genotypes)`.
   No-calls are not in `genotypes` either; since the population-genetics
   release each fully missing call has a row in
   [`missing_genotypes`](#missing_genotypes), and `variants.n_called` /
   `an_called` / `ac_called` give exact per-site called counts. Older
   ingestions have neither (NULL counts): there, absent means "0/0 or
   no-call".

2. **Rows are NOT merged across ingestions.** The same
   `(chrom, pos, ref, alt)` ingested from two different VCFs is
   *two rows* on `variants` and *two rows per sample* on `genotypes`
   because their QUAL / FILTER / INFO and QC origin can all differ.
   Cross-ingestion correlation is your job at query time, not chDB's
   at storage time.

3. **`gq` / `dp` are often `NULL` on public joint-call releases**
   (1000G Phase 3, gnomAD, etc.) — those datasets ship genotype-only.
   `NULL` silently fails any comparison, so a filter like
   `WHERE g.gq >= 20 AND g.dp >= 10` will drop *every* row. If a
   suspiciously low count comes back, re-run without the filter to
   check whether `gq`/`dp` are populated at all on that cohort. The
   MCP `SCHEMA_DESCRIPTION` instructs the LLM about this trap; SQL-by-
   hand users hit it on their own.

---

## Common query patterns

### Count rows

```sql
SELECT count() AS n_variants
FROM variants;
```

DuckDB also accepts `count(*)`; vcfclick examples use `count()` because
that is the ClickHouse/chDB idiom.

### Compare a Float32 column with a threshold

`qual`, `info_AF`, `info_MQ` and the other `info_*` floats are 32-bit. The
VCF text `0.01` is stored as `0.0099999998`. chDB compares a Float32 column
with a plain decimal literal as a Float64, so a stored `0.01` is below `0.01`
there. DuckDB casts the literal to `REAL`, so the same value is equal to it.
On a chr22 cohort `WHERE filter IS NULL AND info_AF < 0.01` counted 208,313
rows on DuckDB and 208,339 on chDB.

Cast the threshold to `REAL` (Float32 on both engines) and both engines
agree:

```sql
SELECT count() FROM variants WHERE info_AF < CAST(0.01 AS REAL);   -- excludes AF = 0.01
SELECT count() FROM variants WHERE info_AF <= CAST(0.01 AS REAL);  -- includes AF = 0.01
```

`db trio` and `db segregate` do this for `--max-af` themselves. `db query`
and `db export --where` run your SQL as written, so use the cast there.

### Scan a region

```sql
SELECT chrom, pos, ref, alt, info_AF, filter
FROM variants
WHERE chrom = 'chr17'
  AND pos BETWEEN 43044295 AND 43170245
ORDER BY pos
LIMIT 50;
```

### Rank common variants without touching genotypes

For broad ranking, prefer `variants.info_AF` when the VCF carries it:

```sql
SELECT chrom, pos, ref, alt, info_AF
FROM variants
WHERE chrom = 'chr17'
  AND pos BETWEEN 43044295 AND 43170245
  AND info_AF IS NOT NULL
ORDER BY info_AF DESC
LIMIT 20;
```

This is much cheaper than aggregating the full sparse `genotypes` table
and is the right pattern for browser demos and small-memory machines.

### Count non-reference samples at a locus

```sql
SELECT count(DISTINCT (ingest_id, sample_id)) AS n_non_ref_samples
FROM genotypes
WHERE chrom = 'chr17'
  AND pos = 43044295
  AND ref = 'G'
  AND alt = 'A';
```

Do not add `AND gt != 0`; `genotypes` already stores only non-reference
calls.

### Count homozygous-reference samples

```sql
WITH total AS (
    SELECT count(DISTINCT (ingest_id, sample_id)) AS n
    FROM samples
    WHERE cohort = 'study1'
),
non_ref AS (
    SELECT count(DISTINCT (g.ingest_id, g.sample_id)) AS n
    FROM genotypes g
    INNER JOIN samples s
        ON s.ingest_id = g.ingest_id
       AND s.sample_id = g.sample_id
    WHERE s.cohort = 'study1'
      AND g.chrom = 'chr17'
      AND g.pos = 43044295
      AND g.ref = 'G'
      AND g.alt = 'A'
)
SELECT total.n - non_ref.n AS n_hom_ref_samples
FROM total
CROSS JOIN non_ref;
```

Do not use `LEFT JOIN ... WHERE g.gt IS NULL` to find hom-ref samples.
The absence of a genotype row is the encoding.

### Compute cohort AF from sparse genotypes

Compute the denominator from `samples`, not from the join to
`genotypes`:

```sql
WITH cohort_size AS (
    SELECT 2 * count(DISTINCT (ingest_id, sample_id)) AS an
    FROM samples
    WHERE cohort = 'study1'
)
SELECT
    g.chrom,
    g.pos,
    g.ref,
    g.alt,
    sum(g.gt) AS ac,
    cs.an AS an,
    sum(g.gt) / cs.an AS af
FROM genotypes g
INNER JOIN samples s
    ON s.ingest_id = g.ingest_id
   AND s.sample_id = g.sample_id
CROSS JOIN cohort_size cs
WHERE s.cohort = 'study1'
  AND g.chrom = 'chr17'
  AND g.pos = 43044295
GROUP BY g.chrom, g.pos, g.ref, g.alt, cs.an;
```

Counting samples through the genotype join only sees non-reference
samples and inflates AF.

### Check whether GQ/DP filters are usable

```sql
SELECT
    count() AS rows,
    sum(CASE WHEN gq IS NOT NULL THEN 1 ELSE 0 END) AS with_gq,
    sum(CASE WHEN dp IS NOT NULL THEN 1 ELSE 0 END) AS with_dp
FROM genotypes;
```

If `with_gq` or `with_dp` is zero, a filter such as `gq >= 20 AND
dp >= 10` will silently remove rows because comparisons against `NULL`
do not pass.

---

## `variants`

One row per unique `(ingest_id, chrom, pos, ref, alt)`. Multi-allelic
sites must be decomposed before ingest (`bcftools norm -m -`) or ingested
with `--split-multiallelic`; the ingester errors with a helpful message
otherwise.

### Identity + VCF mandatory fields

| Column | Type | Meaning |
|---|---|---|
| `ingest_id` | `LowCardinality(String)` | the `--ingest-id` passed at ingest time |
| `chrom` | `LowCardinality(String)` | UCSC-style (`chr` prefix). GRCh38. |
| `pos` | `UInt32` | 1-based |
| `ref` | `String` | |
| `alt` | `String` | single ALT per row (decomposed) |
| `vcf_id` | `Nullable(String)` | VCF `ID` column; usually rsID or `.` |
| `qual` | `Nullable(Float32)` | VCF `QUAL` column |
| `filter` | `LowCardinality(Nullable(String))` | `'PASS'`, a label such as `'LowQual'`, or `NULL` for `.` (unspecified). Stores ingested before 0.15.1 hold `NULL` for `PASS` too, so test PASS with `(filter IS NULL OR filter = 'PASS')` |
| `ingested_at` | `DateTime` | wall-clock at ingest |

### Reserved INFO scalars (VCF 4.3)

| Column | Type | VCF field |
|---|---|---|
| `info_AC` | `Nullable(UInt32)` | `INFO/AC` (per-ALT, scalar after decomposition) |
| `info_AF` | `Nullable(Float32)` | `INFO/AF` |
| `info_AN` | `Nullable(UInt32)` | `INFO/AN` |
| `info_AD_ref` | `Nullable(UInt32)` | `INFO/AD[0]` |
| `info_AD_alt` | `Nullable(UInt32)` | `INFO/AD[1]` |
| `info_DP` | `Nullable(UInt32)` | `INFO/DP` |
| `info_MQ` | `Nullable(Float32)` | `INFO/MQ` |
| `info_MQ0` | `Nullable(UInt32)` | `INFO/MQ0` |
| `info_NS` | `Nullable(UInt32)` | `INFO/NS` |
| `info_BQ` | `Nullable(Float32)` | `INFO/BQ` |
| `info_SB` | `Nullable(Float32)` | `INFO/SB` |
| `info_END` | `Nullable(UInt32)` | `INFO/END` |
| `info_CIGAR` | `Nullable(String)` | `INFO/CIGAR` |
| `info_AA` | `Nullable(String)` | `INFO/AA` (ancestral allele) |

### Reserved INFO flags

Flags are `UInt8 DEFAULT 0`. Present → `1`, absent → `0`. Never `NULL`.

| Column | VCF field |
|---|---|
| `info_SOMATIC` | `INFO/SOMATIC` |
| `info_VALIDATED` | `INFO/VALIDATED` |
| `info_DB` | `INFO/DB` (in dbSNP) |
| `info_H2` | `INFO/H2` (HapMap2) |
| `info_H3` | `INFO/H3` (HapMap3) |
| `info_1000G` | `INFO/1000G` |

### Common GATK metrics

| Column | Type | VCF field |
|---|---|---|
| `info_QD` | `Nullable(Float32)` | `INFO/QD` |
| `info_FS` | `Nullable(Float32)` | `INFO/FS` |
| `info_SOR` | `Nullable(Float32)` | `INFO/SOR` |
| `info_MQRankSum` | `Nullable(Float32)` | `INFO/MQRankSum` |
| `info_ReadPosRankSum` | `Nullable(Float32)` | `INFO/ReadPosRankSum` |
| `info_ExcessHet` | `Nullable(Float32)` | `INFO/ExcessHet` |
| `info_InbreedingCoeff` | `Nullable(Float32)` | `INFO/InbreedingCoeff` |
| `info_MLEAC` | `Nullable(UInt32)` | `INFO/MLEAC` |
| `info_MLEAF` | `Nullable(Float32)` | `INFO/MLEAF` |
| `info_BaseQRankSum` | `Nullable(Float32)` | `INFO/BaseQRankSum` |
| `info_ClippingRankSum` | `Nullable(Float32)` | `INFO/ClippingRankSum` |

### DRAGEN-specific (germline + somatic)

| Column | Type | VCF field |
|---|---|---|
| `info_FractionInformativeReads` | `Nullable(Float32)` | `INFO/FractionInformativeReads` |
| `info_HAPCOMP` | `Nullable(UInt32)` | `INFO/HAPCOMP` |
| `info_HAPDOM` | `Nullable(Float32)` | `INFO/HAPDOM` |
| `info_DragenSnvHardQUAL` | `Nullable(Float32)` | `INFO/DragenSnvHardQUAL` |
| `info_DragenIndelHardQUAL` | `Nullable(Float32)` | `INFO/DragenIndelHardQUAL` |

### Called-genotype counts

Computed at ingest from cyvcf2's per-sample allele arrays (not
`gt_types`), so ploidy and partial missingness are exact. NULL means
"not recorded" (an ingestion or dump from before these columns
existed).

| Column | Type | Meaning |
|---|---|---|
| `n_called` | `Nullable(UInt32)` | samples whose GT is fully called |
| `an_called` | `Nullable(UInt32)` | called alleles: a haploid call counts 1, a diploid 2, a partial `./1` counts its one called allele |
| `ac_called` | `Nullable(UInt32)` | ALT alleles among the called ones (a haploid `1` counts 1) |

`ac_called / an_called` is the cohort allele frequency with missing
calls excluded — unlike `info_AF`, it is always computed from the GTs
actually loaded:

```sql
WITH n AS (SELECT count(*) AS n_samples FROM samples WHERE ingest_id = 'phase3')
SELECT chrom, pos, ref, alt,
       ac_called / an_called AS af,
       n_called / n.n_samples AS call_rate
FROM variants CROSS JOIN n
WHERE ingest_id = 'phase3' AND an_called > 0;
```

### Overflow

| Column | Type | Meaning |
|---|---|---|
| `info_extra` | `Map(String, String)` | every non-routed `INFO` field, value stringified |

Read a key:

```sql
SELECT info_extra['CSQ'] FROM variants WHERE pos = 43044295;
```

The same string, parsed into one row per transcript entry for the
variant's ALT, is in [`consequences`](#consequences). The raw string
stays here as well, because `db export` rebuilds `INFO` from this map.

Numeric Map values are stored as strings; cast at query time:

```sql
SELECT toFloat32OrNull(info_extra['AS_VQSLOD']) AS vqslod FROM variants;
```

To find out which keys are in `info_extra` for an ingested cohort,
run `vcfclick db stats <name>` — it lists the most frequent overflow
keys. To preview where a *new* VCF's fields will land, run
`vcfclick discover <vcf>`.

### Projections + indexes

- `p_range_scan` — secondary sort by `(chrom, pos)`. Used implicitly
  when a query has a region predicate (`chrom = 'chr17' AND pos
  BETWEEN ...`) without an `ingest_id` filter.

---

## `genotypes`

Sparse: only non-reference calls. One row per
`(ingest_id, chrom, pos, ref, alt, sample_id)`.

### Identity + genotype encoding

| Column | Type | Meaning |
|---|---|---|
| `ingest_id` | `LowCardinality(String)` | same as on `variants` |
| `chrom`, `pos`, `ref`, `alt` | as in `variants` | |
| `sample_id` | `LowCardinality(String)` | per-VCF sample name |
| `gt` | `Int8` | alt-allele count: `1` = het (0/1 or 1/0) or a partial call with one ALT allele (`./1`), `2` = hom-alt (1/1) **or a haploid ALT call** (see below), `0` = hom-ref, stored only for samples with `samples.ref_rows_kept = 1` (`--keep-reference` or `--keep-reference-samples`) and only for a fully called reference genotype (`0/0`, haploid `0`). **The encoder never writes a negative value** (there is no hemizygous code), and `./.` is never stored; for any other sample `0/0` is not stored either. |
| `phased` | `UInt8 DEFAULT 0` | `1` if `|`-separated in the VCF, else `0`. A haploid call (a lone `1`) reads as phased. |
| `ingested_at` | `DateTime` | |

**Haploid calls are stored as `1/1`.** A male's call on the non-PAR chrX or
chrY, or a call on chrM, is a lone allele in the VCF (`GT=1`). It is stored
as `gt = 2` with `phased = 1`: indistinguishable by `gt` alone from a
diploid hom-alt call, and a haploid `0` becomes `gt = 0` (with
`--keep-reference`). Count alleles from `an_called` / `ac_called` on
`variants`, which are ploidy-aware, rather than assuming two alleles per
sample on sex chromosomes. Hemizygosity is derived at query time from the
chromosome, the position (PAR or not, which depends on the build) and the
sample's sex; `db trio --category xlinked` does this (see
[TRIO.md](TRIO.md#chromosome-x)). A partial `./1` is stored as `gt = 1`, so
in a male on non-PAR X it reads as a het, which that model counts as an
artefact.

### Reserved FORMAT scalars

| Column | Type | VCF field |
|---|---|---|
| `gq` | `Nullable(UInt16)` | `FORMAT/GQ` |
| `dp` | `Nullable(UInt16)` | `FORMAT/DP` |
| `mq` | `Nullable(UInt16)` | `FORMAT/MQ` |
| `ft` | `LowCardinality(Nullable(String))` | `FORMAT/FT` (per-sample filter) |
| `ps` | `Nullable(UInt32)` | `FORMAT/PS` (phase set) |
| `pq` | `Nullable(UInt16)` | `FORMAT/PQ` (phasing quality) |

### Reserved FORMAT pairs (`Number=R`)

| Columns | Type | VCF field |
|---|---|---|
| `ad_ref`, `ad_alt` | `Nullable(UInt16)` | `FORMAT/AD` |
| `adf_ref`, `adf_alt` | `Nullable(UInt16)` | `FORMAT/ADF` |
| `adr_ref`, `adr_alt` | `Nullable(UInt16)` | `FORMAT/ADR` |

### Reserved FORMAT triples (`Number=G`, biallelic ploidy-2)

| Columns | Type | VCF field |
|---|---|---|
| `pl_ref_ref`, `pl_ref_alt`, `pl_alt_alt` | `Nullable(UInt16)` | `FORMAT/PL` |
| `gl_ref_ref`, `gl_ref_alt`, `gl_alt_alt` | `Nullable(Float32)` | `FORMAT/GL` |

### Phase

| Column | Type | Meaning |
|---|---|---|
| `alt_hap` | `Nullable(UInt8)` (DuckDB `UTINYINT`) | which haplotype carries the ALT of a phased diploid het: `1` for `1\|0`, `2` for `0\|1`; NULL for every other call (unphased, hom, haploid, partial, other ploidy) and when the ingest's `--phasing` policy did not record it. `auto` (default) records a call with a `ps`; `statistical` every phased het; `off` none. Added after the other columns: an older database gains it on its next ingest (`upgrade_schema`), with NULL in the rows already there. See [PHASE.md](PHASE.md). |

Two hets of one sample with the same non-NULL `ps` are *cis* when their
`alt_hap` is equal and *trans* when it differs. A non-NULL `alt_hap` with
a NULL `ps` is statistical phase (one block per chromosome).

### Overflow

| Column | Type | Meaning |
|---|---|---|
| `format_extra` | `Map(String, String)` | every non-routed `FORMAT` field, value stringified per sample as the VCF spells it: `'5'`, `'1,2,3,4'`, `'.'` for a missing value (end-of-vector padding dropped), so `CAST(format_extra['MIN_DP'] AS INT)` works |

### Projections + indexes

- `idx_sample` — bloom filter on `sample_id`, granularity 4.
  Cheap pre-filter when you JOIN by sample.
- `p_sample_major` — secondary sort by `(ingest_id, sample_id, chrom, pos, ref, alt)`.
  Used implicitly when a query is sample-major (`WHERE sample_id = ...`).

---

## `samples`

One row per `(ingest_id, sample_id)`. `cohort` is the orthogonal
grouping you set at ingest time; the same cohort name can span
multiple ingestions.

| Column | Type | Meaning |
|---|---|---|
| `ingest_id` | `LowCardinality(String)` | |
| `sample_id` | `LowCardinality(String)` | as read from the VCF header |
| `cohort` | `LowCardinality(String)` | the `--cohort` you passed at ingest |
| `sex` | `LowCardinality(Nullable(String))` | always `NULL` from `db ingest`. Sex comes from `db ped`, which writes the `pedigree` table, and `db qc` infers it from chrX |
| `ref_rows_kept` | `Nullable(UInt8)` | `1`: this sample's `0/0` calls are stored as `gt = 0` rows (`--keep-reference`, or the sample is in `--keep-reference-samples`); `0`: sparse; `NULL`: written before this column existed (then `storage.reference_samples` falls back to a probe: older ingestions kept every sample or none, so one `gt = 0` row under the `ingest_id` makes all its `NULL` samples count as kept). `upgrade_schema` adds the column to an older database without rewriting rows. On DuckDB the column sits after `ingested_at`. |
| `ingested_at` | `DateTime` | |

Sample identity is `(ingest_id, sample_id)`. A sample named `S1` in
ingestion `A` is NOT the same as `S1` in ingestion `B`. Cross-
ingestion alias resolution (same patient sequenced twice) is a
user-defined alias table; vcfclick does not auto-merge.

---

## `missing_genotypes`

One row per sample whose GT is **fully** missing (`./.`, `.`) at a
site. Written at ingest by default; `db ingest --no-record-missing`
skips it. Partially missing calls (`./1`, `0/.`) are not rows here.

**Partial calls in `genotypes`.** A call with a missing allele is never
a proven `0/0`. `./0` and `0/.` get no `genotypes` row in either mode,
including `--keep-reference`, so a stored `gt = 0` always means both
alleles were called and trio analysis cannot read a half-call as a
hom-ref parent. `./1` is stored as a het (`gt = 1`): it carries one
observed ALT allele. None of the three counts toward `n_called`; the
per-site `variants.an_called` / `ac_called` count their called alleles
and remain exact.

**Call accounting.** For a site, `variants.n_called` plus the number of
distinct samples with a `missing_genotypes` row equals `ingestions.n_samples`
exactly when no sample has a partial call. `db segregate` reads this as proof
that an absent sample was called with no ALT allele (`absent_called`), and a
shortfall as a partial call at the site; with a NULL `n_called` (an older
ingest) or without the table it proves neither.

Size: about samples × sites × missing rate rows. On a large cohort with
a lot of missing data that can exceed the sparse `genotypes` table, so
pass `--no-record-missing` if you will not run `db popgen` (the per-site
called counts on `variants` are recorded either way).

| Column | Type | Meaning |
|---|---|---|
| `ingest_id` | `LowCardinality(String)` | |
| `chrom`, `pos`, `ref`, `alt` | as `genotypes` | the site |
| `sample_id` | `LowCardinality(String)` | the sample with no call |
| `ingested_at` | `DateTime` | |

With it, called counts per group follow without storing every 0/0:

```sql
-- called alleles per population at diploid sites
SELECT m.chrom, m.pos, p.population, count(*) AS missing
FROM missing_genotypes m
JOIN populations p ON p.ingest_id = m.ingest_id AND p.sample_id = m.sample_id
WHERE m.ingest_id = 'phase3'
GROUP BY m.chrom, m.pos, p.population;
-- called = 2 * (population size - missing)
```

---

## `consequences`

One row per entry of a record's VEP `CSQ`, SnpEff `ANN` or bcftools
`BCSQ` INFO field that belongs to the row's ALT. A record has one entry
per transcript, so the entries do not fit a `variants` column. `BCSQ`
entries that name the same transcript (bcftools writes `splice_region` and
the coding change separately) are one row, with the terms of both. Written
at ingest by default (`db ingest --no-record-consequences` skips it); a
VCF with none of the three fields leaves the table empty, and a database
ingested before the table existed gets it, empty, at the next ingest.

| Column | Type | Meaning |
|---|---|---|
| `ingest_id`, `chrom`, `pos`, `ref`, `alt` | as in `variants` | the variant the entry belongs to |
| `source` | `LowCardinality(String)` | `CSQ`, `ANN` or `BCSQ` |
| `entry` | `UInt32` | 0-based index of the entry in the record's original comma list; empty and skipped entries keep theirs |
| `allele` | `Nullable(String)` | the entry's own allele (`-` for a VEP deletion); NULL for `BCSQ`, which has none |
| `consequence` | `Array(LowCardinality(String))` | Sequence Ontology terms, split on `&` and normalised (`BCSQ` short names and SnpEff-only names map to the VEP term) |
| `worst_consequence` | `LowCardinality(String)` | the term of `consequence` that is first in VEP's severity order; an unknown term ranks last |
| `impact` | `LowCardinality(String)` | `HIGH`, `MODERATE`, `LOW` or `MODIFIER`, never NULL: the annotator's own value, else the highest impact of the terms (all of `BCSQ`) |
| `gene_symbol`, `gene_id`, `feature_type`, `feature_id`, `biotype` | `Nullable(String)` | `SYMBOL`, `Gene`, `Feature_type`, `Feature`, `BIOTYPE` for `CSQ`; `Gene_Name`, `Gene_ID`, `Feature_Type`, `Feature_ID`, `Transcript_BioType` for `ANN`; `gene`, none, `Transcript`, `transcript`, `biotype` for `BCSQ` |
| `hgvsc`, `hgvsp` | `Nullable(String)` | `HGVSc` / `HGVSp` (`CSQ`), `HGVS.c` / `HGVS.p` (`ANN`); NULL for `BCSQ` |
| `canonical` | `Nullable(UInt8)` | `CSQ`: 1 for `CANONICAL=YES`, else 0. `BCSQ` from `db ingest --csq-gff`: 1 for the GFF3's MANE Select transcripts, else 0, NULL for an entry with no transcript. NULL when neither applies |
| `ingested_at` | `DateTime` | |

An empty field is NULL. `CSQ` fields are percent-decoded (`%3D`, `%2C`,
`%3B`, `%7C`). The `entry` column is part of the sort key, so two
entries on one transcript, or with an empty `Feature`, are kept apart.

Allele matching. A record is single-ALT, but an annotator that ran
before `bcftools norm -m -` writes entries for every ALT of the original
site. An entry is kept only when its allele is the row's ALT (`ANN`), or
the row's ALT or VEP's trimmed form of it (`CSQ`: `A>AT` is `T`, `AT>A`
is `-`, `A>G` is `G`). `BCSQ` entries have no allele and are all kept.
Dropped entries are counted in the ingest log (`consequences: N entries
(CSQ), M for other alleles dropped`); a large M means the VCF was
annotated before it was split.

Terms live in an array. On chDB test them with `hasAny`, on DuckDB with
`list_has_any`:

```sql
-- chDB
SELECT chrom, pos, ref, alt, gene_symbol, hgvsp
FROM consequences FINAL
WHERE ingest_id = 'trio1' AND hasAny(consequence, ['stop_gained', 'frameshift_variant']);

-- DuckDB
SELECT chrom, pos, ref, alt, gene_symbol, hgvsp
FROM consequences
WHERE ingest_id = 'trio1' AND list_has_any(consequence, ['stop_gained', 'frameshift_variant']);
```

[CONSEQUENCES.md](CONSEQUENCES.md) covers annotating the VCF and the
`db trio --consequence` / `--min-impact` gate that reads this table.

A site has several rows, one per transcript. Count sites with
`count(DISTINCT (chrom, pos, ref, alt))`, not rows.

---

## `pedigree` and `populations`

Both are loaded separately from VCF ingest and survive a re-ingest
under the same `ingest_id`.

`pedigree` (`vcfclick db ped`, see [TRIO.md](TRIO.md)):
`ingest_id, sample_id, family_id, father_id, mother_id, sex,
affected`. One row per individual. `father_id` / `mother_id` are the
parent's `sample_id` in the same ingestion, or `'0'` for no parent
declared (a founder, or the unknown side of a child with one known
parent). `sex` is `male` / `female` / NULL and `affected` is `affected` /
`unaffected` / NULL, where **NULL means unknown, not unaffected**. A
pedigree can hold several families (`family_id`) and several generations,
so scope a query by `ingest_id` **and** `family_id`; `sample_id` is unique
per ingestion, so a person is in one family. The table is a
ReplacingMergeTree on chDB: a re-inserted individual can be read twice until a
background merge, so read it through `vcfclick db families` (or collapse to the
newest `ingested_at` per `sample_id`) rather than counting rows.

`populations` (`vcfclick db panel`, see [POPGEN.md](POPGEN.md)). A
panel load replaces the labelling of each ingestion it applies to;
re-ingesting an `ingest_id` removes the labels of samples that are no
longer in it. Join to `samples` when counting group sizes by hand, so a
label row for a sample that is not ingested is never counted:

| Column | Type | Meaning |
|---|---|---|
| `ingest_id` | `LowCardinality(String)` | |
| `sample_id` | `LowCardinality(String)` | |
| `population` | `LowCardinality(String)` | e.g. `YRI` |
| `super_population` | `LowCardinality(Nullable(String))` | e.g. `AFR` |
| `sex` | `LowCardinality(Nullable(String))` | `male` / `female` / NULL |
| `ingested_at` | `DateTime` | |

---

## `ingestions`

One row per VCF upload. Useful for management queries ("what's
loaded?") and for the MCP server.

| Column | Type | Meaning |
|---|---|---|
| `ingest_id` | `String` | |
| `cohort` | `LowCardinality(String)` | |
| `vcf_path` | `String` | absolute path passed to `db ingest` |
| `n_variants` | `UInt64 DEFAULT 0` | populated at end-of-ingest |
| `n_samples` | `UInt32 DEFAULT 0` | populated at end-of-ingest |
| `ingested_at` | `DateTime` | start-of-ingest wall-clock |

---

## Cohort allele frequency

There is intentionally no materialised cohort-sizes view. An earlier
draft of the schema carried a `cohort_sizes_mv` `SummingMergeTree`,
but `SummingMergeTree` never decrements on DELETE — rolling back a
samples insert (failed ingest, `--ingest-id` replacement) left the
view's count permanently inflated, so any AF query that used it as
the denominator produced wrong numbers after retries.

The canonical AF pattern is to compute the cohort size against
`samples` *alone* (not through the join to `genotypes`) and bring
the resulting denominator in via a CROSS JOIN. Counting samples
inside the genotypes-join only sees non-reference samples — because
`genotypes` is sparse, `0/0` calls are absent — so the denominator
shrinks to the non-reference set and AF gets inflated.

```sql
WITH cohort_size AS (
    SELECT 2 * count(DISTINCT (ingest_id, sample_id)) AS an
    FROM samples
    WHERE cohort = 'study1'
)
SELECT
    sum(g.gt) AS ac,
    cs.an     AS an,
    sum(g.gt) / cs.an AS af
FROM genotypes g
INNER JOIN samples s
    ON s.ingest_id = g.ingest_id AND s.sample_id = g.sample_id
CROSS JOIN cohort_size cs
WHERE s.cohort = 'study1'
  AND g.chrom = 'chr17' AND g.pos BETWEEN 43044295 AND 43170245
GROUP BY cs.an;
```

At realistic cohort scale (~10^4 samples) the `count(DISTINCT)`
against `samples` runs in microseconds.
`vcfclick db diff <db> --cohort-a A --cohort-b B` already uses
this pattern.

---

## Parquet as a public interchange format

vcfclick reads and writes Parquet whose column-name set and types are
the locked Arrow schemas defined in
[`ingest/_arrow.py`](../ingest/_arrow.py) (`VARIANTS_ARROW_SCHEMA`,
`GENOTYPES_ARROW_SCHEMA`, `SAMPLES_ARROW_SCHEMA`). That makes Parquet
the interop format with the rest of the columnar genomics stack —
DuckDB, polars, Spark — without going through cyvcf2.

The symmetric pair of commands:

```bash
# Out: one Parquet file per table in dump_dir/
vcfclick db dump cohort_a --out dump_dir/

# In: same files, new (cohort, ingest_id) label
vcfclick db create cohort_b
vcfclick db ingest-parquet cohort_b dump_dir/ \
    --cohort B --ingest-id batch_q2
```

### What gets written by `db dump`

One file per table present in the database (`missing_genotypes`,
`populations` and `consequences` are skipped on a database too old to
have them). The
core three:

- `variants.parquet` — every variant row, including the
  `ingested_at` server-default column from the table DDL.
- `genotypes.parquet` — every genotype row (sparse: `0/0`s
  not stored), including `ingested_at`.
- `samples.parquet` — `(ingest_id, sample_id, cohort, sex,
  ingested_at)`.

Plus `missing_genotypes.parquet`, `populations.parquet`,
`consequences.parquet` and `pedigree.parquet`. The ingestions-catalog table is *also* exported as
`ingestions.parquet` for inspection but not consumed by
`ingest-parquet` — provenance for the imported data is
re-created against the new ingest_id at import time.

### What `db ingest-parquet` accepts

The same directory layout `db dump` produces, with the same column
schemas. The required file is `variants.parquet`. `genotypes.parquet`,
`samples.parquet`, `missing_genotypes.parquet`, `consequences.parquet`
and `populations.parquet` are optional (the last three get their
`ingest_id` rewritten like the others; the panel rows for that
`ingest_id` are replaced). A `variants.parquet` without the `n_called` / `an_called` /
`ac_called` columns — a dump from an older vcfclick — is accepted and
loads them as NULL, and so is a `genotypes.parquet` without `alt_hap`.
`db pull` likewise imports whatever columns and tables an older bundle
has. The reverse does not hold: a dump or bundle written by this version
carries `genotypes.alt_hap`, which an older vcfclick refuses.

Sample handling, in order of precedence:

1. `samples.parquet` present → imported as-is, with `ingest_id` and
   `cohort` columns rewritten to the caller's `--ingest-id` and
   `--cohort` (the source values are not honoured — this is what
   makes round-tripping safe under a different label).
2. `samples.parquet` missing but `genotypes.parquet` present → the
   sample list is derived via `SELECT DISTINCT sample_id` against
   the genotypes file; `sex` is left NULL.
3. Neither present → no samples row is written. Valid for a
   variants-only cohort summary (an external AF table without
   per-sample genotypes).

### Server-default columns

Each table's DDL declares `ingested_at DateTime DEFAULT now()` as
the version column for the `ReplacingMergeTree` engine. Dumps
include it; ingest tolerates it on input but does NOT carry it
through. chDB re-defaults `ingested_at` on the new INSERT, so the
column always reflects "when was this row committed to *this*
chDB store," never "when was it ingested upstream."

Adding any other column the locked Arrow schema doesn't list is a
schema-mismatch and is rejected during Phase 1 (before any chDB
write happens). The schema-agreement test
[`tests/test_schema_agreement.py`](../tests/test_schema_agreement.py)
keeps the SQL DDL and the Arrow schemas in lockstep.

### Producing conforming Parquet from external tools

Any tool that can write Parquet matching the column-name set and
type list in `ingest/_arrow.py` can be a Parquet source. The
minimum-viable producer just needs the `variants.parquet` columns
right. From DuckDB:

```sql
COPY (
    SELECT
        chrom, pos, ref, alt, ...        -- every Arrow column
    FROM my_variants_view
) TO 'variants.parquet' (FORMAT 'parquet');
```

Then:

```bash
vcfclick db ingest-parquet cohort_a /path/to/dir/ \
    --cohort EXTERNAL --ingest-id from_duckdb
```

---

## Promoting an overflow field to typed

If a field your VCFs always carry shows up under `info_extra` or
`format_extra` and you'd rather query it as a typed column:

1. Add the column to the relevant SQL file under [`schema/`](../schema/).
2. Add a routing entry in [`ingest/routing.py`](../ingest/routing.py)
   — `INFO_SCALAR`, `INFO_PAIR`, `INFO_FLAG`, `FORMAT_SCALAR`,
   `FORMAT_PAIR`, or `FORMAT_TRIPLE`.
3. Add the matching `pyarrow` type entry in
   [`ingest/_arrow.py`](../ingest/_arrow.py).
4. `vcfclick db rm <name>` and `vcfclick db create <name>` to apply
   the new schema, then re-ingest. The DRAGEN columns shipped in
   v0.1.2 followed this exact recipe.

`vcfclick discover <vcf>` emits a draft DDL fragment for any
overflow field it sees, which you can paste into step 1 unchanged.

---

## See also

- [`schema/01_variants.sql`](../schema/01_variants.sql),
  [`schema/02_genotypes.sql`](../schema/02_genotypes.sql),
  [`schema/03_samples.sql`](../schema/03_samples.sql) — canonical DDL.
- [`ingest/routing.py`](../ingest/routing.py) — the routing tables
  that determine which VCF fields land where.
- [`vcfclick_mcp/server.py`](../vcfclick_mcp/server.py) — the
  `SCHEMA_DESCRIPTION` briefing the MCP server hands to an LLM
  client; states the conventions above in prompt form.
- [`examples/brca1-cohort.md`](../examples/brca1-cohort.md) — five
  worked queries against the demo bundle.
