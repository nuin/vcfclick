# Benchmarking VCFs (`vcfclick benchmark`)

`vcfclick benchmark` compares a **query** VCF against a **truth** VCF over a
reference and a confident-region BED, and reports true/false positives and
negatives with precision, recall, and F1 — the same task as
[Illumina `hap.py`](https://github.com/Illumina/hap.py), reimplemented natively
(no hap.py or `vcfeval` at runtime).

It goes beyond a hap.py-style report by making the concordance **queryable**:
stratify by gnomAD frequency / ClinVar significance / gene / genome region,
sweep quality thresholds, audit every error with its annotation context,
benchmark many callers at once, and track metrics across pipeline versions.

> **Status: research preview.** For research QC and pipeline regression testing,
> not clinical reporting. SNP concordance tracks hap.py to ~0.1–0.2%; INDELs to
> ~0.2% with `--engine haplotype`. See [Validation](VALIDATION.md) for the real
> hap.py conformance runs, and the honest caveats at the end of this page.

## Contents

- [Install](#install)
- [Inputs](#inputs)
- [Quick start](#quick-start)
- [Engines](#engines-which-to-use)
- [Output files](#output-files)
- [Reading the metrics](#reading-the-metrics)
- [Core options](#core-options)
- [Concordance analytics](#concordance-analytics-beyond-happy)
- [Multi-caller cohorts](#multi-caller-cohorts)
- [MCP: ask an LLM about the errors](#mcp-ask-an-llm-about-the-errors)
- [Comparing to hap.py](#comparing-to-happy)
- [Troubleshooting](#troubleshooting)
- [ACMG criteria (`benchmark-acmg`)](#acmg-criteria-benchmark-acmg)

## Install

The benchmark commands need the optional `benchmark` extra (`pyfaidx`, `numpy`):

```bash
uv tool install "vcfclick[benchmark]"      # or: pipx install "vcfclick[benchmark]"
```

The annotation-driven analytics (`--stratify`, `--audit`) additionally need the
annotation store loaded (genes / ClinVar / gnomAD) — see [MCP and
annotations](MCP.md).

## Inputs

| Input | What | Notes |
|---|---|---|
| `--truth` | Gold-standard VCF | e.g. a GIAB benchmark VCF. Bgzipped or plain. |
| `--query` | The call set under test | The caller output you're scoring. |
| `--ref` | Reference FASTA | Must be **indexed** (`.fai`); `samtools faidx genome.fa`. Contig names are matched with `chr`/no-`chr` and `MT`/`chrM` aliasing. |
| `--regions` | Confident-region BED | **Strongly recommended.** Where truth is complete; calls outside are UNK (not scored), matching hap.py. Omitting it scores everything and is flagged. |

Multi-allelic records are decomposed automatically; indels are left-aligned
against the reference before matching.

## Quick start

```bash
vcfclick benchmark \
  --truth HG002_benchmark.vcf.gz \
  --query my_calls.vcf.gz \
  --ref GRCh38.fa \
  --regions HG002_confident.bed \
  --engine haplotype \
  -o report/
```

Console output is the headline per variant type and filter view:

```
SNP   PASS  recall=0.9985 precision=0.9990 f1=0.9987
SNP   ALL   recall=0.9985 precision=0.9990 f1=0.9987
INDEL PASS  recall=0.9951 precision=0.9948 f1=0.9949
INDEL ALL   recall=0.9951 precision=0.9948 f1=0.9949
reports → report/
```

## Engines — which to use

| `--engine` | What it does | Use when |
|---|---|---|
| `normalized` (default) | Reference-normalize both sides, then a genotype-aware keyed match. Fast. | SNP-grade benchmarking; a conservative INDEL lower bound. |
| `haplotype` | Adds a local-haplotype pass that resolves representation-different calls (an MNP vs two SNPs; a `1/2` het-alt spelled as two `0/1`). | **hap.py-comparable numbers, especially INDELs.** Recommended for most benchmarking. |
| `exact` | Diagnostic: keys on the trimmed representation *without* left-alignment. | Measuring how much reference normalization is buying you. |

## Output files

Written to the `-o` directory:

| File | Contents |
|---|---|
| `summary.csv` | Strict GA4GH-shaped summary (SNP/INDEL × PASS/ALL): TRUTH.TP/FN, QUERY.TP/FP/UNK, Recall/Precision/F1. Drop-in comparable to hap.py's. |
| `vcfclick.summary.csv` | Same rows plus an `Engine` provenance column. |
| `metrics.json` | The summary as JSON. |
| `run_meta.json` | Provenance: engine, inputs, excluded counts, which extras ran. |
| `index.html` | Self-contained report (headline cards + tables), stamped with the engine and an INDEL caveat. |
| `benchmark.parquet` | The full per-variant classified frame (with `--report-formats parquet`) — the substrate for the analytics below. |

Analytics add more files (`stratified_*.csv`, `roc.tsv`, `fn_annotated.csv`, …),
covered below.

## Reading the metrics

- **TP** — a query call that matches a truth call (genotype-aware).
- **FN** — a truth call the query missed (recall = TP / (TP + FN)).
- **FP** — a query call with no truth match (precision = TP / (TP + FP)).
- **UNK** — a query call **outside** the confident region: truth is unknown
  there, so it is *not scored* (as in hap.py). This is why a confident BED
  matters — without one everything is forced in-region.
- **F1** — harmonic mean of precision and recall.
- **PASS vs ALL** — the `PASS` view scores only query calls that pass FILTER
  (a filtered query call becomes an FN there); `ALL` scores every query call.
  Truth is always scored (never filtered), matching hap.py.
- **SNP vs INDEL** — reported separately. Complex/MNP variants that aren't
  SNP/INDEL are surfaced in `run_meta.json` (`unsummarized_types`), never
  silently dropped.

## Core options

| Option | Default | Meaning |
|---|---|---|
| `--engine {normalized,haplotype,exact}` | `normalized` | See [Engines](#engines-which-to-use). |
| `--regions BED` | none | Confident regions. Omit → everything in-region (warned). |
| `--conf-containment {start,full}` | `start` | Is a variant "in-region" by its start position, or must its whole ref span be inside? |
| `--decompose-mnp / --no-decompose-mnp` | off | Atomize MNPs into per-position SNPs (loses phase; leave off for the haplotype engine). |
| `--on-ref-mismatch {error,skip}` | `error` | If a query/truth REF disagrees with the reference: hard error, or drop the record (count surfaced). |
| `--strict` | off | Promote warnings (e.g. missing `--regions`) to errors. |
| `--pass-only / --all` | both | Restrict the console headline to one filter view. |
| `--report-formats` | all | Subset of `csv,json,parquet,html`. Use `parquet` to keep the per-variant frame. |

## Concordance analytics (beyond hap.py)

These make the concordance queryable against annotations and quality. They read
the per-variant frame, so they work on any run.

### Stratify by annotation — `--stratify`

Recall/precision per **gnomAD AF bin**, **ClinVar significance**, or **gene**,
joined from the annotation store. Requires annotations loaded (see [MCP](MCP.md)).

```bash
vcfclick benchmark ... --engine haplotype --stratify gnomad,clinvar,gene -o report/
```

Writes `stratified_gnomad.csv`, `stratified_clinvar.csv`, `stratified_gene.csv`,
each with `stratum, truth_tp, truth_fn, query_tp, query_fp, recall, precision`.
Answers *"what's my recall on rare variants? on ClinVar-pathogenic sites? in
BRCA1?"* — questions hap.py's design can't.

- **gnomad** bins: `novel` (not in gnomAD), `rare` (<0.001), `low` (<0.05), `common`.
- **clinvar**: one row per clinical-significance value.
- **gene**: one row per gene the variants fall in.

### Stratify by genome region — `--strat-region`

Recall/precision per user-supplied region set (low-complexity, segmental
duplications, GA4GH genome stratifications, …). Repeatable.

```bash
vcfclick benchmark ... \
  --strat-region lowcomplex=low_complexity.bed \
  --strat-region segdup=segmental_dups.bed \
  -o report/
```

Writes `stratified_regions.csv`. A variant in overlapping strata counts in each;
variants in no region fall under `none`.

### Quality ROC / PR curve — `--roc`

Sweep a minimum query-quality (QUAL) threshold: as it rises, low-quality query
calls drop out (recall falls, precision rises), tracing the precision-recall
trade-off.

```bash
vcfclick benchmark ... --roc -o report/
```

Writes `roc.tsv` (`Type, Threshold, TP, FP, Recall, Precision`) — feed it to any
plotter (or `happyR`).

### Audit the errors — `--audit`

Every false negative and false positive, joined to its **gene, ClinVar
significance, and gnomAD AF** — so you can see not just *how many* errors but
*which ones and whether they matter*.

```bash
vcfclick benchmark ... --audit -o report/
```

Writes `fn_annotated.csv` and `fp_annotated.csv`
(`chrom, pos, ref, alt, vtype, gene, clin_sig, af`). *"Did my caller miss any
ClinVar-pathogenic variants?"* is now one file away.

## Multi-caller cohorts

`benchmark-cohort` scores **several callers against one truth in a single pass**
— what would be N separate hap.py runs plus a pile of stitched CSVs.

```bash
vcfclick benchmark-cohort \
  --truth HG002_benchmark.vcf.gz \
  --ref GRCh38.fa \
  --regions HG002_confident.bed \
  --caller gatk=gatk.vcf.gz \
  --caller deepvariant=dv.vcf.gz \
  --caller dragen=dragen.vcf.gz \
  --engine haplotype \
  -o cohort/ \
  --history history.csv --label pipeline-v2.3
```

- Prints per-caller recall/precision by type, and each caller's **relative blind
  spots** — variants it misses that other callers recover.
- Writes `per_caller_metrics.csv`.
- With `--history`/`--label`, appends the metrics to a CSV keyed by label so you
  can **track concordance across pipeline versions** (regression testing).

## MCP: ask an LLM about the errors

With an MCP client configured (see [MCP](MCP.md)) and a concordance parquet
(`--report-formats parquet`), the `benchmark_errors` tool returns the annotated
FN/FP rows, so a language model can answer *"which variants did this caller miss,
and do any of them matter?"* directly:

```
benchmark_errors(concordance_parquet="report/benchmark.parquet", kind="FN")
```

## Comparing to hap.py

vcfclick's `haplotype` engine was validated directly against real hap.py
(v0.3.12, `xcmp`) on synthetic representation cases, GIAB HG002 chr20/chr1, and
an **independent** assembly-based caller (GIAB T2T-Q100). SNP and INDEL
concordance track hap.py to **~0.2%**. Full numbers, method, and the honest
residual are in [Validation](VALIDATION.md).

**Honest caveats:**

- Use `--engine haplotype` for hap.py-comparable INDEL numbers; `normalized` is
  a conservative lower bound.
- Always pass `--regions` — the UNK gating is what makes precision meaningful.
- For caller-vs-caller comparison without a gold truth, you are measuring
  *concordance relative to the baseline you name `--truth`*, not accuracy.
- Validated on GRCh38/HG002; not a blanket guarantee for every
  organism/reference. It's a research preview — for regulatory-grade INDEL
  benchmarking, cross-check against hap.py itself.

## Troubleshooting

- **`contig 'chr1' is not in the reference`** — the VCF and FASTA use
  incompatible contig naming and aliasing couldn't reconcile them. Use a
  reference matching your VCFs' build/naming.
- **`REF ... != reference`** — the VCF's REF allele doesn't match the given
  reference (wrong build, or a different reference). Fix the reference, or pass
  `--on-ref-mismatch skip` to drop those records (the skipped count is surfaced).
- **`No module named 'pyfaidx'`** — install the extra: `vcfclick[benchmark]`.
- **Empty `stratified_*.csv` / audit files** — the annotation store isn't loaded
  or isn't reachable; see [MCP and annotations](MCP.md).
- **Precision looks implausibly high without `--regions`** — without a confident
  BED there is no UNK bucket; supply one.

## ACMG criteria (`benchmark-acmg`)

`vcfclick benchmark-acmg` measures an ACMG criteria classifier against
public expert curations before any rule or weight is tuned. It scores 11
locally computable criteria (BA1, BS1, PM2, PVS1, PP3, BP4, BP7, PM4, BP3,
PM5, PS1) against the met / not-met codes of the ClinGen Evidence Repository
(ERepo), and the five-tier classification against ERepo and ClinVar 3- and
4-star records. PP5, BP6 and any ClinVar-match evidence are off: a
prediction of PP5 or BP6 is ignored and counted, and the classifier input
carries no ClinVar significance. Research preview: no output is clinical.

### Inputs

| Input | Licence | How to get it |
|---|---|---|
| ERepo export | CC0 1.0 (ClinGen terms of use; ClinGen asks for attribution and the access date) | `curl -o erepo.tsv 'https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed'` |
| ClinVar GRCh38 VCF | NCBI public domain | `annotations load-clinvar` downloads it, or <https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz> |
| GRCh38 FASTA (bgzipped, `.fai` and `.gzi`) | open | GENCODE `GRCh38.primary_assembly.genome.fa.gz`, recompressed with `bgzip` and indexed with `samtools faidx` |
| GENCODE GFF3 | open | the file `annotations load` downloads (`gencode.v45.annotation.gff3.gz`) |

### Truth set

```bash
vcfclick benchmark-acmg truth --erepo erepo.tsv --clinvar clinvar.vcf.gz \
    --fasta GRCh38.fa.gz --accessed 2026-12-14 -o truth/
```

- One truth record per ERepo curation (`Uuid`); a variant curated for two
  diseases is two records on one VCF row. Retracted rows are dropped.
- Coordinates come from the ClinVar VCF row whose ID is the ERepo
  `ClinVar Variation Id`. A row ClinVar lacks falls back to its
  `NC_...:g.` GRCh38 expression: an SNV directly, a `del`, `dup`, `ins` or
  `delins` with its anchor base read from the FASTA.
- ClinVar records reviewed by an expert panel (3 stars) or a practice
  guideline (4 stars) whose VariationID no ERepo row names are
  classification-only records. One on a variant an ERepo record holds is
  dropped (it is usually the same VCEP curation without its codes).
  Compound significances (`Pathogenic/Likely_pathogenic`) are dropped and
  counted.
- ClinVar contig names are mapped to the FASTA's (`1` to `chr1`, `MT` to
  `chrM`). `bcftools norm -m - -c x` left-aligns every variant and drops a
  variant whose REF disagrees with the FASTA.
- Codes are split on the first `_`: `PM2_Supporting` is `PM2`, strength
  `Supporting`. Scoring uses the base code. A code in both lists is met.
- Split: 30% dev, 70% held-out, by gene. A gene is `dev` when the first 8
  hex digits of sha256(upper-case symbol), as an integer, are below
  0.30 * 2^32. A variant curated under two genes takes the split of the
  alphabetically first one (ERepo genes first), so no variant is in both
  splits; `split_set_by_variant_gene` counts the records moved. A moved
  record puts its gene in both splits: `split.tsv` gives each gene's hash
  split and its record count per split, and `split.genes_in_both_splits`
  in `truth.json` lists those genes (none in the 2026-12-14 run). The rule,
  `split.tsv` and the input sha256s are stored in `truth.json`;
  `truth_version` is a hash of them and the builder revision, so a new
  ERepo export is a new version.
- Curation date strata: ERepo `Approval Date` before or on/after
  2023-11-01 (the gnomAD v4 release); ClinVar records are `unknown`.

Output: `truth.json` (manifest, counts, per-split summary, records),
`truth.vcf.gz` (+ `.tbi`, one sample `TRUTH`, 0/1) and `split.tsv`.

### Running a classifier

```bash
vcfclick benchmark-acmg run --truth truth/ --classifier all-vus --split dev \
    --csq-gff gencode.v45.annotation.gff3.gz --fasta GRCh38.fa.gz -o out/
```

A run on `dev` or `heldout` writes `truth.<split>.vcf.gz` to the output
directory with only that split's variants; the classifier's `{vcf}` and
the ingest use it, so a dev run never sees a held-out variant. With
`--csq-gff` and `--fasta` that VCF is ingested once per truth version and
split into the database `acmg-<truth_version>-<split>` (or `--db`) through
the consequence step (`db ingest --csq-gff --fasta`, see
[CONSEQUENCES.md](CONSEQUENCES.md)), so a classifier can read the
`consequences` table. A `--db` that already holds another split or truth
version is refused. `report.json` records how many variants got a BCSQ
entry.

A classifier is one of:

- a built-in: `echo-erepo` (copies the ERepo codes; reads the truth file,
  so it only checks the harness) or `all-vus` (every record VUS, no
  criteria);
- `--classifier module:function`, a Python callable taking a
  `benchmark.acmg_classifiers.ClassifierInput` and returning a predictions
  document;
- `--classifier-cmd 'tool {records} {vcf} {db} {out}'`, any command that
  writes the predictions document to `{out}`. Only these four
  placeholders are replaced; other braces pass through. A
  `predictions.json` left in the output directory by an earlier run is
  deleted first, so a command that writes nothing fails.

`{records}` is a JSON list of `record_id`, `variant` (`chrom:pos:ref:alt`,
normalised), `gene`, `disease`, `mondo`, `moi` and `source`. The
predictions document:

```json
{"schema": "vcfclick.acmg-predictions/1", "classifier": "name",
 "predictions": [{"record_id": "...", "classification": "VUS",
                  "criteria": {"PM2": "met", "BA1": "not_met", "PVS1": "not_evaluable"}}]}
```

`benchmark-acmg score --predictions p.json` scores a file made elsewhere.

### Reading the report

Per criterion, only records where ERepo lists the code count. `not_met`,
`not_evaluable` and no entry are negative calls: TP is truth met and
predicted met, FP truth not met and predicted met, FN truth met and not
predicted met. Precision and recall are `null` when their denominator is 0.
`criteria_by_date` repeats the table per curation stratum.
`criteria_disagreements` sorts each ERepo record with a scored code into
`agree`, `frequency` (every disagreeing code is BA1, BS1 or PM2),
`non_frequency` or `mixed`, per stratum. `classification` gives agreement,
the truth class shares and a confusion table for all records, ERepo and
ClinVar. The `echo-erepo` stub scores 1.00 on every criterion; `all-vus`
agreement equals the truth set's VUS share.

Counts are per record. A variant curated for three diseases or by two
panels adds three (or two) to every count, so the figures lean toward
heavily curated variants; `variants` in `report.json` gives the distinct
variants beside `records`.

### Family criteria

PS2, PM6, PM3, PP1 and BS4 need a family, which ERepo rows do not carry.

```bash
vcfclick benchmark-acmg families -o fam/          # 50 met + 50 not met per criterion
vcfclick benchmark-acmg score-families --families fam/ --predictions fp.json
```

Each family is a bgzipped, indexed VCF (GT:AD:DP:GQ) and a PED file;
`families.json` holds the expected state, scenario and parentage. Negatives
are near misses: an inherited variant or non-paternity for PS2, a parent
no-call for PM6, in cis or a benign partner for PM3, one meiosis or an
affected non-carrier for PP1, full cosegregation or an unaffected carrier
for BS4. Background sites (200, or 5 where parentage is meant to stay
unconfirmed) follow Mendelian inheritance. The seed is fixed (20261214).
No classifier for these criteria exists yet; `score-families` is the hook.

### Validation run (2026-12-14)

ERepo export of 2026-12-14 (14,214 rows, sha256 in `truth.json`), ClinVar
VCF of 2026-12-08, GENCODE GRCh38 primary assembly and GFF3 v45. Truth
version `7ec24a0f7d61`: 14,159 ERepo records (6 retracted, 48 without
coordinates and 1 with a non-ACGT allele dropped; 1,547 placed through
their HGVS expression), 9,425 ClinVar-only 3- and 4-star records (1,464 on
an ERepo variant, 124 with a compound significance and 2 with a non-ACGT
allele dropped), 23,572 variants, 181 genes.

| Split | Genes | ERepo records | ClinVar records | Variants |
|---|---|---|---|---|
| dev | 45 | 3,550 | 4,202 | 7,752 |
| held-out | 136 | 10,609 | 5,223 | 15,820 |

| Criterion | Met | Not met | Dev met / not met |
|---|---|---|---|
| BA1 | 1,207 | 4,298 | 305 / 805 |
| BS1 | 816 | 4,771 | 210 / 924 |
| PM2 | 9,956 | 2,322 | 2,634 / 459 |
| PVS1 | 3,191 | 2,641 | 915 / 452 |
| PP3 | 4,591 | 4,327 | 1,308 / 751 |
| BP4 | 2,501 | 3,556 | 586 / 781 |
| BP7 | 1,184 | 2,845 | 225 / 468 |
| PM4 | 262 | 3,298 | 69 / 474 |
| BP3 | 23 | 2,634 | 11 / 353 |
| PM5 | 1,439 | 4,332 | 296 / 895 |
| PS1 | 235 | 3,953 | 82 / 696 |

The split is by gene, so the dev share is 25% of genes and ERepo records
and 33% of variants. ERepo approval dates: 4,233 records before 2023-11-01,
9,926 on or after. The consequence step gave 23,488 of 23,572 variants a
BCSQ entry (21,467 on a MANE Select transcript). `echo-erepo` scored 1.00
precision and recall on all 11 criteria on DuckDB and chDB, with identical
reports. That is a plumbing check: `echo-erepo` reads the truth file, so a
truth builder that drops or mis-splits records also scores 1.00 against
itself. The scorer's counts are checked against a hand-counted oracle in
`tests/test_benchmark_acmg.py`.

`tests/fixtures/acmg/real_7ec24a0f7d61.json` holds the input sha256s and
the counts above. With `VCFCLICK_ACMG_EREPO`, `VCFCLICK_ACMG_CLINVAR` and
`VCFCLICK_ACMG_FASTA` set to the three inputs,
`test_real_truth_set_reproduces_the_documented_counts` rebuilds the truth
set (about 20 s) and compares them; it is skipped otherwise. `all-vus` agreement equals the VUS share: 0.1357 dev, 0.2065
held-out, 0.1833 overall (ERepo 0.2994, ClinVar 0.0088). Against `all-vus`
(no criterion met), 2,618 ERepo records disagree only on BA1, BS1 or PM2,
1,439 only on other criteria and 9,361 on both.
