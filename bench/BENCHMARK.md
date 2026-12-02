# vcfclick ingest benchmark

*Date: 2026-05-31 (Mac M-series arm64, 16 GB RAM, default settings unless noted).*

## Workload

A joint VCF from the **1000 Genomes 30x phased release**, chr17:40M-50M:

- VCF: `CCDG_14151_B01_GRM_WGS_2020-08-05_chr17.filtered.shapeit2-duohmm-phased.vcf.gz`,
  tabix-sliced to `chr17:40,000,000-50,000,000`.
- Source URL:
  `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20201028_3202_phased/`
- 235,768 variants × 3,202 samples = 44,986,737 sparse non-reference calls.
- ~114 MB bgzip-compressed.
- Includes BRCA1, BRCA2 partial, NF1 partial, and other clinically
  recognised genes — representative of real-cohort gene-panel ingestion.

## vcfclick ingest

Native arm64, Python 3.14 + chDB 4.x + cyvcf2 + pyarrow. The parallel
splitter reads the tabix `.tbi` index directly (~1 ms) to balance
work across workers by variant count. Three configurations re-run
from cold (working DB truncated each time):

```
Serial (1 process):       247.7 s   (952 v/s)
Parallel 4 workers:        91.6 s  (2,575 v/s)   2.7×
Parallel 8 workers:        69.4 s  (3,396 v/s)   3.6×
```

Counts match across all runs: **235,768 variants / 44,986,737 calls
stored**. Sparse-table compression: 6.2% of the dense theoretical
maximum (3,202 samples × 235,768 variants ≈ 754M dense cells vs 45M
stored).

Reproduce:

```bash
git clone https://github.com/nuin/vcfclick.git
cd vcfclick
uv sync
./bench/run.sh                          # all three configs
./bench/run.sh serial                   # one config only
./bench/run.sh parallel-4 parallel-8    # subset
```

The script caches the chr17:40-50M slice (~110 MB) under `bench/data/`
on first run, then ingests it into an isolated `bench/.vcfclick/` so
your real `~/.vcfclick/dbs/` is never touched. The ingester's own
`[ingest] done. N variants in X.Xs (Y/s)` line is the measurement.

## Trio queries with GQ/DP on 3,202 samples (chr22 slice)

*Date: 2026-12-01 (Apple M3 Max, 16 cores, 64 GB RAM, vcfclick 0.15.0,
chdb 4.5.1 / chdb-core 26.11.1, duckdb 1.5.3, bcftools 1.25).*

Data (dataset "A, GT:DP:GQ"):

- Source: 1000 Genomes high-coverage 2020 joint call,
  `20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.vcf.gz`
  (`1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/`
  in the AWS open-data bucket `1000genomes`), read over HTTPS with the
  tabix index. The raw file is not stored.
- Slice `chr22:20,000,000-36,300,000` (records with POS in the range),
  about 10.7 GB of the 27.9 GB raw file, streamed in 8 parallel parts:
  `bcftools view -r | bcftools view -i 'POS>=s && POS<=e' |
  bcftools annotate -x '^FORMAT/GT,FORMAT/DP,FORMAT/GQ' | bcftools norm -m -`,
  then `bcftools concat` and tabix. 14.5 min, 4.8 GB bgzipped.
- 852,894 records x 3,202 samples, FORMAT GT:DP:GQ (AD, PL and the rest
  dropped), multi-allelics split, every FILTER value kept. Same
  records (POS, REF, ALT) as the GT-only chr22 file in this range.
- Trio T1: child HG00658, father HG00656, mother HG00657.

Queries (answers from `bcftools query` on the three samples):

- Q4 de novo: child het, both parents `0/0`, GQ >= 20 and DP >= 10 for
  all three (missing fails); no FILTER, AF or allele-balance gate.
  `db trio c --proband HG00658 --category denovo --min-gq 20 --min-dp 10
  --max-af 1 --min-ab 0 --max-ab 1 --strict-missing --no-parent-alt-screen
  --no-pass-only --format json`, keeping `proband_gt == 1`.
- Q5 compound het: PASS, INFO/AF <= 0.01, child het, same GQ/DP gates,
  paternal (father carries, mother `0/0`) or maternal candidates in
  GENCODE v50 basic genes; a gene counts with at least one of each.
  `db trio c --proband HG00658 --category comphet --min-gq 20 --min-dp 10
  --max-af 0.01 --min-ab 0 --max-ab 1 --strict-missing --pass-only
  --format json`.

Hom-ref handling. Q4 and Q5 need the parents' `0/0` calls with their GQ
and DP, and the sparse store keeps no `0/0` rows:

- Sparse ingest (`--workers 8`): 116,918,100 genotypes rows, 24,878,322
  missing_genotypes rows. Q4 and Q5 exit 0 with `blocked: true`,
  `blocked_reason: needs_keep_reference`, 0 candidates, on both backends.
- `--keep-reference` for all 3,202 samples: the slice holds
  2,589,170,166 `0/0` calls (sum of `n_called` less the non-reference
  rows), 22x the sparse table, about 6.7 billion for all of chr22. At 8
  to 13 bytes a row that is 21 to 34 GB for the slice. Not run: the
  machine had 27 GB free.
- Run instead ("trio-ref"): the slice with every `0/0` of the 3,199
  non-trio samples set to `./.` (`bcftools +setGT -t q -n .
  -i 'GT[@others.txt]="RR"'`), ingested with `--keep-reference
  --no-record-missing`. The genotypes table then holds every
  non-reference call of all 3,202 samples plus the trio's 2,434,657
  `0/0` rows (119,352,757 rows), which is the table a "keep reference
  for listed samples" option would write. It is an emulation:
  `n_called` and missing_genotypes differ from a real store, and Q4/Q5
  do not read them. bcftools gives the same Q4/Q5 sets on the modified
  file as on the original.

Results, wall s median of 3 (range), peak RSS max of 3. Load average
(1 min) 4.5 to 7.5 before every command; page cache warm.

| Step | bcftools | chDB | DuckDB | chDB after `db optimize` |
|---|---|---|---|---|
| Ingest, sparse | | 90.9 s, 9.1 GB | 106.5 s, 5.6 GB | |
| Ingest, trio-ref | | 94.0 s, 10.4 GB | 103.6 s, 5.1 GB | |
| Store on disk, sparse / trio-ref | 4.8 GB VCF | 1.71 / 1.71 GB | 1.20 / 1.04 GB | 1.59 GB |
| Q4 de novo | 30.8 s (29.5-36.3), 19 MB | 1.35 s (1.34-1.39), 2.4 GB | 1.05 s (1.04-1.14), 1.3 GB | 1.41 s (1.34-1.43), 2.0 GB |
| Q5 comphet | (same pass as Q4) | 1.54 s (1.51-1.55), 2.4 GB | 1.32 s (1.30-1.35), 1.3 GB | 1.41 s (1.40-1.43), 1.7 GB |
| Q4 / Q5, sparse store | | 0.78 / 0.89 s, blocked | 0.44 / 0.37 s, blocked | |

- bcftools time is one `bcftools query` pass over the 4.8 GB VCF for
  the three samples plus a Python filter that computes Q4 and Q5 together.
- Q4: 312 records on bcftools, chDB, DuckDB and chDB after optimize.
  The sets are identical. vcfclick also returns 18 hom-alt child calls
  (`proband_gt == 2`, 16 with ALT `*`), which the filter drops.
- Q5: 624 candidate variants, 77 genes, 906 pairs on bcftools. vcfclick
  reports the same 77 genes with the same paternal and maternal
  candidates in each (379 distinct variants inside reported genes), on
  both backends, before and after optimize.
- `db optimize` (chDB, trio-ref store): 169 s, 3.2 GB peak RSS (129 s
  merging genotypes, 36 s cleanup wait). genotypes went from 112 parts to
  101, not to 1 as on store B; the cause was not investigated. Q5 fell
  from 1.54 s to 1.41 s, Q4 did not change.

A "keep reference calls for listed samples" ingest option would make
the run above possible on the real file. On this slice it adds about
808,600 rows per listed sample: 2.4 M rows (+2.1 %) for one trio, 1.45 B
rows (12x the sparse table) for all 1,793 members of the 602 trios in
the 1000 Genomes pedigree.

## Open work

1. **Query-workload benchmark** — "samples with non-ref call in BRCA1"
   on the same data, comparing per-query latency across vcfclick
   configurations.
2. **Larger workload** — chr17 full chromosome or whole genome — to
   see how vcfclick's per-configuration speedup curve scales.
