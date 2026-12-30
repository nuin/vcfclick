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
- [Rank benchmark (`vcfclick benchmark-rank`)](#rank-benchmark)
- [db rank (M11)](#db-rank-m11)
- [Case reanalysis (M12)](#case-reanalysis-m12)
- [Head to head with Emedgene (`benchmark-emedgene`)](#head-to-head-with-emedgene)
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

## Rank benchmark

`vcfclick benchmark-rank` measures how high the causal gene of a published
case ranks among the candidates `db trio` returns. It is a research
measurement on public cases. The Meng 2023 cohort behind Emedgene's 96.7%
top-10 figure is private, so the numbers here are not comparable to it.

### Cases

Phenopacket Store release 0.1.27 (`all_phenopackets.zip`, BSD-3-Clause,
sha256 `d0c70005…edf205a`) holds 10,377 phenopackets. `benchmark-rank cases`
keeps a case when every causal variant has a GRCh38 `vcfRecord` that is a
SNV or indel (A, C, G, T only, at most 50 bp per allele) on chr1..22 or
chrX, the genotype fits one mode of inheritance, and the subject has at
least one observed HPO term. With `--fasta` and `--gff` it also checks REF
against GRCh38 (`bcftools norm -c x`), left-aligns indels and adds the
`bcftools csq` consequence. Nothing is lifted over.

| | cases |
|---|---|
| phenopackets | 10,377 |
| kept | 9,601 (692 genes) |
| dropped: no `vcfRecord` (HGVS or structural description only) | 635 |
| dropped: zygosity fits no mode below | 83 |
| dropped: symbolic, N-containing or > 50 bp allele | 47 |
| dropped: chrY, chrM or unplaced contig | 10 |
| dropped: no observed HPO term | 1 |
| dropped: REF does not match GRCh38 | 0 |
| dropped: not GRCh38 | 0 |

No case in 0.1.27 has a GRCh37-only record, so the liftover rule drops
nothing in this release.

| genotype in the phenopacket | MOI | cases |
|---|---|---|
| one autosomal het | AD | 5,915 |
| one autosomal hom, or two hets in one gene | AR | 3,420 (2,484 hom, 936 compound het) |
| one chrX hemizygous, subject not female | XLR | 263 |
| one chrX het, subject female | XLD | 3 |

### Frozen split

The split is by gene: the first 8 bytes of sha256 of the upper-case gene
symbol, modulo 100, below 70 is `train` (the dev split), the rest
`held_out`. All cases of a gene fall on one side. On 0.1.27: 474 genes and
5,885 cases in `train`, 218 genes and 3,716 cases in `held_out`. The case
share is 61/39 because genes differ in case count. `held_out` has no XLD
case. A run takes cases in a fixed hash order of their ids; `held_out` is
capped at 500. `tests/test_benchmark_rank.py` pins the split of five genes.

### Background

- Pool: 60 unrelated 1000 Genomes samples (founders of the 3,202-sample
  pedigree), 6 per superpopulation and sex, picked by hash
  (`benchmark-rank pool`).
- Regions: GENCODE v45 CDS on chr1..22 and chrX, padded by 20 bp and merged:
  211,418 intervals, 44.3 Mb (`benchmark-rank exome-bed`).
- Genotypes: the high-coverage phased panel
  (`20220422_3202_phased_SNV_INDEL_SV`), streamed for the pool over the
  exome regions by `scripts/fetch_1kgp_exome_background.sh`, split to
  biallelic records, consequences added once by `benchmark-rank
  background-csq`. Nothing of it is committed. The file used for the
  numbers below has 840,597 records; it was joined from whole-chromosome
  fetches cut short and resumed in parts (the script's part mode), so a
  clean fetch should give the same count.
- The panel has GT only. GQ, DP and allele-balance gates cannot bind, and
  the `db trio` effective-gate report says so for every trio.
- INFO/AF: each background record carries its highest superpopulation
  frequency (AF_AFR, AF_AMR, AF_EAS, AF_EUR, AF_SAS of the panel), the
  counterpart of a gnomAD grpmax gate (`--af-source popmax`, the default).
  With the 3,202-sample AF (`--af-source all`) a variant at 3% in AFR is
  about 0.9% overall and passes the 1% gate: on 9 check cases the median
  rare protein-altering count was 968 against 397 (an AFR trio had 1,503
  against 673).

Each case takes a window of the pool rotated by a hash of its id: a father,
a mother and at least 20 other samples. The proband is synthetic. At each
background site it inherits one allele from the father and one from the
mother, chosen by a per-case hash; a son's non-PAR chrX comes from the
mother and is written haploid. A proband of unknown sex (PED sex 0; 691 of
the 9,601 cases, all AD or AR) is written diploid on chrX, like a
daughter. A trio therefore has no background de novo call.

The causal variants are spiked by MOI:

| MOI | proband | father | mother |
|---|---|---|---|
| AD | het | ref | ref (de novo) |
| AR homozygous | hom | het | het |
| AR compound het | het + het | het at variant 1 | het at variant 2 |
| XLR | hemizygous | ref | het |
| XLD | het | ref | ref (de novo) |

Inherited dominant disease (a het parent, affected) is not simulated: every
AD row below is de novo AD, which the `denovo` model lists, and says nothing
about a dominant variant carried by a parent.

`run` puts `--batch-size` cases (default 25; the dev run used 50) in one
batch database: the 60 pool samples as the
cohort plus a copy of each case's father, mother and proband. Background
records with INFO/AF above 0.05 are left out of the batch file
(`--background-max-af`): the preset's ceiling is 0.01, so no model could
keep them. The batch databases therefore have no common variants, and any
statistic computed from the cohort's genotypes is invalid on them:
`variants.ac_called` / `an_called`, relatedness and kinship, and a cohort
AF. Rarity in the benchmark is the INFO/AF gate, which the summary reports
as `trio_af_gate` (`applied` in every trio of the dev run and of the
smoke set); a run where the cohort-AF probe switched it off would read
the truncated cohort.

### Background frequency bias

gnomAD v4.1 genomes contain the HGDP and 1000 Genomes samples, so a
1000 Genomes background variant looks less rare than it is to a gnomAD
gate. The plan was to subtract the HGDP+1KG subset counts. The v4.1 sites
VCF has none: the genomes chr22 header (288 lines) has 0 fields matching
`hgdp`, `tgp` or `1kg`, and the only subset it names is `non_ukb` (exomes
too; checked with `bcftools view -h` on the v4.1 genomes and exomes
chr22 sites files, 0 matching header lines in each). Nothing is subtracted. In this benchmark the gnomAD gate is unbound (no
gnomAD store is loaded), and rarity is the panel's superpopulation maximum
INFO/AF, computed over all 3,202 samples, the pool included.

Every case is also gated on its background: the proband's calls that pass
the INFO/AF ceiling and have a HIGH or MODERATE consequence, the spiked
variants left out. The summary lists the cases outside 100..500.

### Ranker

- trio: `db ingest --keep-reference` (the de novo, dominant and
  compound-het models need stored hom-ref calls), `db ped`, then `db trio
  --preset broad-first-pass --build GRCh38 --format json`. The candidates
  are every variant any model lists.
- singleton: `db trio` has no singleton mode. The candidates are the
  proband's non-reference calls that pass the preset's INFO/AF ceiling
  (0.01), read with `db query`; no genotype model applies.
- Score: each candidate gene gets `Phenotype.gene()` from
  `cli/trio_phenotype.py`, the score `db trio --hpo` prints, with `--hpo-method`
  ic and resnik. The smoke test checks that the in-process score equals
  `phenotype_score` from `db trio --hpo` for a spiked row.
- Rank: 1 + the number of other candidate genes that score at least as high
  as the causal gene (ties count against the case). The causal gene is the
  case's gene, its phenopacket symbol matched case-insensitively to a
  gene-table symbol at the spiked variants; other genes at those positions
  compete with it. A symbol the gene table spells differently falls back
  to the best gene at the site (`causal_gene_source: site`). A case whose
  spiked variants are not all candidates is `missed`.
- `trio_causal_models` names the `db trio` models that list every causal
  variant. On the smoke set: AD `denovo` only, AR homozygous `recessive`
  only, AR compound het `comphet` and `dominant`.

### Running it

```bash
M=data/m4   # downloads, never committed
vcfclick benchmark-rank pool $M/bg/20130606_g1k_3202_samples_ped_population.txt -o $M/bg/pool.tsv
vcfclick benchmark-rank exome-bed $M/ref/gencode.v45.annotation.gff3.gz -o $M/bg/exome.bed
vcfclick benchmark-rank exome-bed $M/ref/gencode.v45.annotation.gff3.gz --gap 2000 -o $M/bg/coarse.bed
scripts/fetch_1kgp_exome_background.sh $M/bg/pool.ids $M/bg/coarse.bed $M/bg/exome.bed $M/bg/full 16
vcfclick benchmark-rank background-csq $M/bg/full/background.vcf.gz -o $M/bg/background.csq.vcf.gz \
    --fasta $M/ref/GRCh38.fa.gz --gff $M/ref/gencode.v45.annotation.gff3.gz
vcfclick benchmark-rank cases $M/ppstore/all_phenopackets.zip -o $M/cases.jsonl \
    --fasta $M/ref/GRCh38.fa.gz --gff $M/ref/gencode.v45.annotation.gff3.gz
vcfclick benchmark-rank run --cases $M/cases.jsonl --pool $M/bg/pool.tsv \
    --background $M/bg/background.csq.vcf.gz --gff $M/ref/gencode.v45.annotation.gff3.gz \
    --hpo-genes $M/hpo/phenotype_to_genes.txt --hp-obo $M/hpo/hp.obo \
    --hgnc $M/hgnc/hgnc_complete_set.txt --split train --minutes 60 -o $M/dev
```

The FASTA must be bgzipped or plain (`samtools faidx`); GENCODE ships it
gzipped, so recompress it with `bgzip`. `run` appends to
`results.jsonl` batch by batch, so a rerun resumes. HPO files: release
v2026-06-06 (`phenotype_to_genes.txt`, `hp.obo`), user-fetched and never
bundled.

The full sets are meant for the Mac Studio, queued so they do not hold an
interactive session:

```bash
D=/absolute/path/to/m4   # absolute: the job runs in its own worktree
agent-job --queue ~/Projects/vcfclick "Run the rank benchmark held-out split: uv sync --extra benchmark; \
  uv run vcfclick benchmark-rank run --cases $D/cases.jsonl --pool $D/bg/pool.tsv \
  --background $D/bg/background.csq.vcf.gz --gff $D/ref/gencode.v45.annotation.gff3.gz \
  --hpo-genes $D/hpo/phenotype_to_genes.txt --hp-obo $D/hpo/hp.obo \
  --hgnc $D/hgnc/hgnc_complete_set.txt --split held_out --batch-size 50 -o $D/heldout; \
  then report $D/heldout/summary.json. Do not commit anything." 20
```

The data must be on the Mac Studio at that path.

Run the same with `--split train` (no `--limit`) for the whole dev split.

### Exomiser

`--exomiser-jar exomiser-cli.jar` (with `--exomiser-arg` for the data
properties) also ranks each trio with Exomiser 14 on the same trio VCF, PED
and HPO terms, recorded as method `exomiser` under mode `trio`. vcfclick
does not install or ship Exomiser (AGPL-3.0; its data carries CADD and
REVEL terms). Only a stub has run through this path.

### CI smoke set

`tests/test_benchmark_rank.py::test_smoke_chr22_golden` runs 50 chr22 cases
on chDB and DuckDB and compares every rank with
`tests/fixtures/rank/golden_chr22.json`. The fixture holds no HPO release
file and no 1000 Genomes data: the cases come from Phenopacket Store (its
BSD licence is in `tests/fixtures/rank/LICENSE-phenopacket-store.txt`), the
gene-term table is built from other Phenopacket Store cases of the same
genes plus hashed decoy genes, the ontology is flat, and the background is
synthetic. Its numbers test the harness, not the ranker.

### Dev-split baseline

These numbers come from commit 7597e0d, before the case-gene ranking and
the unknown-sex change above; they were not rerun. At 7597e0d the causal
score was the best gene at the site: 82 of the 700 cases have more than one
gene there (each case's own gene is among them), and their ranks can move.
48 of the 700 probands have unknown sex and were written haploid on chrX.
The summary of the run is committed as
[`benchmark-rank-dev-7597e0d.json`](benchmark-rank-dev-7597e0d.json), with
the code commit and data releases.

700 train cases (259 genes; the first 700 in frozen hash order), chDB,
`--batch-size 50 --minutes 55`, 14 batches, median 239 s per batch,
55 minutes in all, on a shared machine:

```bash
vcfclick benchmark-rank run --cases cases.jsonl --pool bg/pool.tsv \
  --background bg/background.csq.vcf.gz --gff ref/gencode.v45.annotation.gff3.gz \
  --hpo-genes hpo/phenotype_to_genes.txt --hp-obo hpo/hp.obo \
  --hgnc hgnc/hgnc_complete_set.txt --split train --batch-size 50 --minutes 55 -o dev
```

Top-k, pessimistic rank, causal gene among all candidate genes:

| Mode | Method | MOI | n | top-1 | top-5 | top-10 | median genes |
|------|--------|-----|---|-------|-------|--------|--------------|
| trio | ic | all | 700 | 550 (78.6%) | 630 (90.0%) | 655 (93.6%) | 814.5 |
| trio | ic | AD (de novo) | 371 | 265 (71.4%) | 324 (87.3%) | 342 (92.2%) | 813 |
| trio | ic | AR | 296 | 260 (87.8%) | 277 (93.6%) | 284 (95.9%) | 817 |
| trio | ic | XLR | 33 | 25 (75.8%) | 29 (87.9%) | 29 (87.9%) | 792 |
| trio | resnik | all | 700 | 547 (78.1%) | 631 (90.1%) | 652 (93.1%) | 814.5 |
| trio | resnik | AD (de novo) | 371 | 264 (71.2%) | 325 (87.6%) | 340 (91.6%) | 813 |
| trio | resnik | AR | 296 | 259 (87.5%) | 277 (93.6%) | 283 (95.6%) | 817 |
| trio | resnik | XLR | 33 | 24 (72.7%) | 29 (87.9%) | 29 (87.9%) | 792 |
| singleton | ic | all | 700 | 550 (78.6%) | 630 (90.0%) | 655 (93.6%) | 822.5 |
| singleton | resnik | all | 700 | 547 (78.1%) | 631 (90.1%) | 652 (93.1%) | 822.5 |

Singleton and trio rank the same in every MOI cell. XLD has no case in
the first 700 (3 in the whole train split). No case was missed: every
spiked variant was a candidate in both modes.

What the numbers mean:

- **Trio barely narrows the list** (814.5 against 822.5 genes). The
  union over models is ranked, and `dominant` supplies nearly all of it:
  a check batch of 9 trios had 559 to 1,438 dominant rows each against
  0 to 73 for the other models. `dominant` keeps a proband het carried by
  exactly one parent and does not read whether that parent is affected,
  so with two unaffected parents a trio removes little. Ranking only the
  MOI-matching model is left open.
- **Phenotype circularity inflates top-1.** 569 of 700 causal genes
  (81.3%) score 1.0, the maximum. HPO gene annotations are likely built
  in part from the same case reports, so the phenotype score has seen
  the answer. On the 131 cases scoring below 1.0, top-1 is 74 (56.5%)
  and top-10 109 (83.2%). A leave-publication-out score is the fix and is
  not in this change.
- **Background gate**: 595 of 700 (85.0%) inside 100..500 rare
  protein-altering calls (HIGH or MODERATE on any transcript, INFO/AF at
  most 1%); median 374, range 239..736, none below 100. All 105 outside
  cases are above 500 and every one has an AFR parent: AFR/AFR 40 of 40
  outside, AFR/SAS 39 of 58, AFR/AMR 26 of 75; no case without an AFR
  parent is outside. The two parents are drawn independently from the
  rotated pool, so they can come from different superpopulations.
- INFO/AF gate: applied in all 700 trios. Gates GQ, DP and AD are unbound
  (GT-only background). `xlinked` was reported blocked in 22 trios whose
  proband has unknown sex (12 AD, 10 AR cases; it ran in every XLR case).

## HPO-only ranking

`benchmark-rank hpo-only` ranks each rank-benchmark case's causal gene among
every gene with a `gene_disease` row, from the case's HPO terms alone (no
variants, no VCF). Code: `benchmark/rank/hpo_only.py`; the scores are those of
[PHENOTYPE.md section 5](PHENOTYPE.md#5-disease-method-hpo-method-disease).

```bash
vcfclick annotations load-hpo-ontology hp.obo            # into a scratch store
vcfclick annotations load-hgnc hgnc_complete_set.txt
vcfclick annotations load-gene-disease --source hpoa --file phenotype.hpoa --file genes_to_disease.txt
vcfclick annotations load-gene-disease --source gencc --file gencc-submissions.tsv
vcfclick annotations load-gene-disease --source clingen --file clingen-gene-validity.csv
vcfclick annotations load-gene-disease --source orphanet --file en_product6.xml --file en_product4.xml
vcfclick annotations load-mondo-xref --file mondo.sssom.tsv
vcfclick benchmark-rank hpo-only --cases cases.jsonl --store store.duckdb \
    --split held_out -o out/held_out_leaveout          # --no-leave-out for the full table
```

Methods, one gene universe (6,591 genes, every `gene_disease` source),
pessimistic ties (rank = 1 + the genes scoring at least as high), a gene
outside the universe a miss:

| method | score |
|---|---|
| `ic` | gene-level IC of `--hpo-method ic` |
| `resnik` | gene-level Resnik of `--hpo-method resnik`: the M4 baseline |
| `resnik_all` | the same with gene links from every source |
| `bma` | disease-level Resnik best-match average, gene = best disease |
| `lr` | disease-level LIRICAL-style log10 LR, gene = best disease, ties by the log10 sum of the gene's disease LRs (what `--hpo-method disease` ranks by) |

The gene-level methods read gene annotations built from `disease_terms`: a
gene carries a term when one of its diseases does, propagated up is_a. So a
leave-out changes the baseline and the disease methods alike. `ic` and
`resnik` link genes through the hpoa rows of `gene_disease`
(genes_to_disease.txt), which is how HPO builds `phenotype_to_genes.txt`, the
M4 input. Check, every third train case, no leave-out: top-10 72.53% with
those links, 72.68% with M4's own `phenotype_to_genes.txt` resnik, 71.66%
with every source's links. The baseline is the first.

Leave-publication-out: for a case of disease X from publication P, every
`disease_terms` row of X whose `reference` (split on `;`) holds P or any
`OMIM:` id is removed; IC, background frequencies and the gene annotations
are recomputed from the reduced table. Cases are grouped by (X, P) and each
group reads `Corpus.patched`, which changes X's row and the per-term sums;
`tests/test_phenosim.py::test_patched_view_equals_a_rebuild` proves it equal
to a rebuild on random worlds (a disease emptied, N changing, a disease
added). Two kinds of row stay, so the leave-out is partial: rows of other
diseases that cite P, and every row of the ORPHA, MONDO or DECIPHER twin of
an OMIM case disease (Orphanet rows cite `ORPHA:` references, not P). See
the sensitivity rows below.

### Results (2026-12-17)

Data: hpoa and genes_to_disease v2026-12-09, hp.obo v2026-12-09, GenCC
2026-12-17, ClinGen validity 2026-12-14, Orphadata products 4 and 6
2026-06-23, MONDO SSSOM read 2026-12-17, HGNC complete set (no release in
the file name); 12,884 diseases (374 rows on obsolete or non-P terms left
out). Cases: the M4 file (Phenopacket Store), frozen gene split, all 3,716
held-out cases (the M4 500-case cap is not applied) and 5,885 train cases.
Public literature cases, not diagnostic yield. Cells are top-1 / top-5 /
top-10 %.

Held out, leave-publication-out (the M10 gate):

| stratum | n | ic | resnik | resnik_all | bma | lr |
|---|---|---|---|---|---|---|
| all | 3716 | 8.1 / 18.5 / 24.9 | 8.9 / 19.4 / 26.6 | 8.6 / 19.6 / 26.2 | 7.8 / 22.8 / 31.6 | 9.6 / 21.2 / 29.4 |
| MOI AD | 2539 | 7.1 / 18.9 / 26.7 | 7.6 / 20.5 / 29.3 | 7.5 / 19.9 / 27.9 | 7.0 / 24.3 / 35.0 | 9.3 / 22.9 / 33.4 |
| MOI AR | 1112 | 10.7 / 18.2 / 21.7 | 12.1 / 17.6 / 21.7 | 11.5 / 19.8 / 23.4 | 9.9 / 20.3 / 25.3 | 10.7 / 18.4 / 21.8 |
| MOI XLR | 65 | 3.1 / 6.2 / 6.2 | 6.2 / 6.2 / 7.7 | 4.6 / 6.2 / 7.7 | 3.1 / 6.2 / 6.2 | 3.1 / 3.1 / 3.1 |
| <5 terms | 1042 | 3.1 / 8.9 / 12.3 | 3.3 / 11.7 / 17.4 | 3.4 / 11.8 / 16.3 | 6.5 / 22.0 / 30.1 | 8.8 / 22.2 / 33.2 |
| >=5 terms | 2674 | 10.1 / 22.2 / 29.8 | 11.1 / 22.4 / 30.2 | 10.7 / 22.7 / 30.0 | 8.3 / 23.1 / 32.1 | 9.9 / 20.9 / 27.9 |
| X keeps no row | 775 | 1.0 / 2.3 / 3.2 | 0.7 / 3.9 / 5.9 | 1.0 / 4.3 / 5.9 | 2.5 / 9.0 / 13.9 | 2.5 / 9.2 / 11.7 |
| X keeps rows | 2941 | 10.0 / 22.7 / 30.6 | 11.1 / 23.5 / 32.1 | 10.6 / 23.7 / 31.5 | 9.2 / 26.4 / 36.2 | 11.5 / 24.4 / 34.1 |

Gate: `lr` top-10 29.41% against `resnik` 26.64%, +2.77 points; the gate
asks for +5. Not met. `bma` reaches 31.57%, +4.93, also short (and `lr` was
the method fixed on train before the held-out run).

The universe is the 6,591 genes with a `gene_disease` row, not the genome,
and it differs by store. The M4 variant-pool figure (Resnik top-10 652 of
700) ranks among the genes of a case's candidate variants, so its absolute
numbers do not compare with these.

Sensitivity of the held-out leave-out top-10 (computed in the PR review with
an ad hoc script over the same store, not with `benchmark-rank hpo-only`):

| leave-out also drops | groups | resnik | lr | bma |
|---|---|---|---|---|
| (as above) | 0 | 26.64 | 29.41 | 31.57 |
| rows of any disease citing P | 27 of 565 | 26.61 | 29.41 | 31.40 |
| rows of ORPHA twins reached by OMIM, MONDO, ORPHA exact matches | 178 of 565 | 19.21 | 20.91 | 20.91 |

Dropping the twins costs every method, the baseline too; both margins fall
to +1.70.

Term check (`--map-terms`, the default since the HPO term check; the table
above ran without it, as `--no-map-terms` does). Against hp.obo
2026-12-09, 11 held-out term occurrences in 11 cases change (10 alt_id, 1
replaced; 8 distinct ids) and 25 train occurrences in 25 cases (all alt_id,
6 ids); none is dropped. Before, those terms were unknown to the ontology
and left out of the query; now they are scored as their live ids. Held-out
leave-out top-10: `resnik` 990 / 3716 (26.64%) both ways, `bma` 1173
(31.57%) both ways, `lr` 1093 (29.41%) before and 1092 (29.39%) after: one
case moves from rank 10 to 11. 10 of the 11 cases change rank under `lr`
(4 better, 6 worse) and `bma`, 9 under `resnik`. None of the changed ids
is one of the 25 alt_ids whose obsolete stanza disagrees with the alt_id,
so the alt_id-first rule does not move these counts. `--no-map-terms` reproduces the merged
numbers case for case. The Orphanet rows are a separate curation and need not come from
the case paper, so that row is an upper bound on the leak.

Held out, no leave-out:

| stratum | n | ic | resnik | resnik_all | bma | lr |
|---|---|---|---|---|---|---|
| all | 3716 | 39.4 / 55.6 / 62.9 | 39.7 / 55.0 / 62.8 | 37.8 / 54.7 / 62.1 | 38.1 / 60.7 / 69.0 | 46.1 / 63.8 / 69.8 |
| <5 terms | 1042 | 18.3 / 34.4 / 41.1 | 18.2 / 34.5 / 41.6 | 17.0 / 33.7 / 40.6 | 26.7 / 47.4 / 55.0 | 31.1 / 54.5 / 61.7 |
| >=5 terms | 2674 | 47.6 / 63.9 / 71.5 | 48.0 / 62.9 / 71.0 | 45.9 / 62.8 / 70.5 | 42.6 / 65.8 / 74.4 | 52.0 / 67.4 / 73.0 |

Held out, store loaded with `--exclude-omim-derived` (6,380 genes, 4,402
diseases; every case disease is an OMIM id, so it is absent and the leave-out
removes nothing; 43 causal genes have no gene_disease row left and count as
misses for every method). No retained disease cites any held-out case PMID
here, so this is the setting with the least leak. Top-10 margins over
`resnik`: `lr` +4.61, `bma` +6.41.

| stratum | n | ic | resnik | resnik_all | bma | lr |
|---|---|---|---|---|---|---|
| all | 3716 | 11.4 / 20.4 / 27.4 | 12.1 / 22.5 / 29.5 | 11.9 / 21.4 / 28.6 | 15.2 / 28.9 / 35.9 | 16.7 / 26.0 / 34.1 |
| <5 terms | 1042 | 1.8 / 8.2 / 11.6 | 2.4 / 11.5 / 16.8 | 2.7 / 11.0 / 16.6 | 13.2 / 27.5 / 31.4 | 13.2 / 23.9 / 37.0 |
| >=5 terms | 2674 | 15.2 / 25.2 / 33.5 | 15.9 / 26.8 / 34.4 | 15.4 / 25.5 / 33.2 | 15.9 / 29.4 / 37.7 | 18.1 / 26.8 / 33.0 |

Train (the dev split):

| run | n | ic | resnik | resnik_all | bma | lr |
|---|---|---|---|---|---|---|
| leave-out | 5885 | 11.1 / 21.1 / 27.2 | 11.6 / 21.5 / 28.0 | 10.1 / 20.3 / 26.2 | 8.2 / 21.2 / 30.0 | 15.0 / 24.8 / 30.6 |
| no leave-out | 5885 | 51.0 / 67.4 / 73.7 | 51.0 / 67.2 / 73.3 | 49.4 / 65.7 / 72.0 | 46.2 / 69.3 / 77.9 | 62.6 / 76.2 / 80.4 |
| `--exclude-omim-derived` | 5885 | 9.2 / 17.4 / 23.6 | 10.0 / 18.3 / 24.7 | 9.8 / 17.5 / 23.5 | 11.4 / 21.5 / 28.3 | 15.7 / 24.5 / 29.4 |

### What was tuned, on train only

- No constant moved from LIRICAL v2.4.2 or phenol v2.1.6. Tried on train
  leave-out, each within 1.2 points of top-10 28.36% (`lr`, gene = best
  disease, no tie-break): phenol cohort 50 (28.24), no-match LR 1/1000 or
  1/20 (28.45, 28.41), induced-graph decay 4 or 2 (28.05, 27.19), merging
  OMIM and ORPHA ids of one MONDO concept (29.01), a one-sided BMA (25.85
  against 29.96 symmetric).
- Kept: the tie-break of `lr` by the log10 sum of a gene's disease LRs
  (train top-10 28.36 to 30.54, top-1 10.26 to 15.00). Genes sharing one
  best disease (a gene list of a syndrome, a GenCC disease listed under
  several genes) tie under the maximum, and pessimistic ties put the causal
  gene last among them.
- Why the gap stays: under leave-out 27% of train cases (1,593 of 5,885)
  keep no row of their disease, and every method finds 11-12% of those. In
  81 of 88 misses (every third train case) where `resnik_all` ranked the gene in the top 10 and
  `lr` did not, the gene's best disease was not the case disease: the
  gene-level score pools terms across the gene's diseases, the disease
  score takes one. Summing over diseases outright (`lr` ranked by the
  tie-break alone) reached 30.65 on train, still +2.6.

## PP4 from the phenotype

How often `--acmg-pp4-phenotype` ([ACMG.md](ACMG.md#pp4-from-the-phenotype))
fires on literature cases, and how often the gene it fires on is the case's
causal gene. It sets `MARGIN_LOG10` in `cli/acmg_pp4.py` to 6.0 (rule
`pp4-phenotype-2`; `pp4-phenotype-1` used 1.0). Code:
`scripts/pp4_phenotype_sweep.py`.

```bash
python3 scripts/pp4_phenotype_sweep.py --store store.duckdb --cases cases.jsonl \
    --split train --margins 1,2,4,5,6,8,10 --floors 2 --genes 1 -o train.json
python3 scripts/pp4_phenotype_sweep.py --store store.duckdb --cases cases.jsonl \
    --split held_out --margins 1,6 --floors 2 --genes 1 -o held_out.json
```

### Method

The scores are those of the HPO-only `lr` method above: each gene scores its
best disease's log10 LR, with leave-publication-out per (disease, pmid)
through `World.reduced_view`. PP4 fires on a case when the top gene score is
at least the floor (2.0) and the (genes+1)-th score is below the top score
minus the margin; `--genes` is `MAX_GENES`. A fire is causal when no gene
scores above the case's gene and that gene holds the top score. A gene
with no scored disease is no competitor, as in `cli/acmg_pp4.py`. Case terms
go through the term resolver (`annotations/hpo_check.py`) first, as in
`benchmark-rank hpo-only`; `--no-map-terms` skips it. Both changes left every
figure below unchanged (the store holds no alt_id map; the resolver dropped
a handful of terms absent from hp.obo).

### Data

Data: hpoa and genes_to_disease v2026-12-09, hp.obo v2026-12-09, GenCC
2026-12-17, ClinGen validity 2026-12-14, Orphadata 2026-06-23, MONDO SSSOM
2026-12-17; 6,591 genes. Cases: the Phenopacket Store file of the HPO-only
section, frozen gene split, 5,885 train and 3,716 held-out. Public
literature cases, no patient data. In the store the case's causal gene tops
every gene in 1,121 of 5,885 train cases and 516 of 3,716 held-out cases.

### Results (2026-12-27)

Train, the sweep (one gene allowed, floor 2.0; 5,885 cases):

| margin (log10) | fires | causal | precision |
|---|---|---|---|
| 1 | 2,189 | 447 | 20.4% |
| 2 | 1,337 | 355 | 26.6% |
| 4 | 572 | 213 | 37.2% |
| 5 | 367 | 165 | 45.0% |
| 6 | 258 | 127 | 49.2% |
| 8 | 152 | 79 | 52.0% |
| 10 | 74 | 35 | 47.3% |

Held-out, one confirmation run (one gene allowed, floor 2.0; 3,716 cases):

| margin (log10) | fires | fire rate | causal | precision |
|---|---|---|---|---|
| 1 | 1,399 | 37.6% | 211 | 15.1% |
| 6 | 159 | 4.3% | 54 | 34.0% |

- The floor is nearly inert. Moving it from 2 to 6 changes precision by
  under 0.5 points at every margin; the median top score is 9.17.
- Allowing two or three genes within margin 1 does not help on train:
  3,327 fires, 669 causal (20.1%) for two genes, 3,858 and 737 (19.1%) for
  three. `MAX_GENES` stays 1.
- Margin 6 was picked on train as the largest margin that keeps at least
  250 fires (258, 49.2%). Margin 8 has the highest train precision (52.0%)
  but 152 fires, and margin 10 drops to 47.3% on 74 fires. Held-out ran
  only margins 1 and 6, so margin 8 was not tested there.

### Caveats

- The validity and mode-of-inheritance gates of `cli/acmg_pp4.py` are not
  applied here. They only remove fires, so the fire counts are upper
  bounds on those two gates for the shipped rule; its precision can move
  either way.
- A real case fires only on a gene that holds a candidate variant. Here
  every gene is eligible, so the fire rates above do not carry over to a
  case's variant list.
- The leave-out is partial, as in the HPO-only section: rows of other
  diseases citing the same publication, and the ORPHA, MONDO or DECIPHER
  twin of an OMIM disease, stay.
- Precision fell 15 points from train to held-out at margin 6 (49.2% to
  34.0%), and 5 points at margin 1 (20.4% to 15.1%). The margin is partly
  fit to train, so 34.0% is the figure to quote.

## db rank (M11)

How high `db rank` ([RANK.md](RANK.md)) puts the causal gene of a spiked
case, against the M4 baseline. Code: `benchmark/rank/m11.py`,
`benchmark/rank/rank_features.py`.

```bash
vcfclick benchmark-rank collect --cases cases.jsonl --pool pool.tsv \
  --background background.csq.vcf.gz --store store.duckdb \
  --fasta GRCh38.primary_assembly.genome.fa.gz --split train --n 1500 -o m11/train
vcfclick benchmark-rank collect ... --split held_out --n 1000 -o m11/held_out
vcfclick benchmark-rank fit --cases cases.jsonl --store store.duckdb \
  --features m11/train --restricted-store revel_store.duckdb -o m11/weights
vcfclick benchmark-rank score --cases cases.jsonl --store store.duckdb \
  --features m11/held_out --weights m11/weights \
  --restricted-store revel_store.duckdb --split held_out -o m11/score
```

`collect` spikes each case into a 1000 Genomes background as M4 does (AD
and XLD cases de novo, AR from both parents, XLR from the mother), ingests 50 cases
per batch database, and dumps every proband's units twice: `trio` (the
trio models) and `singleton` (the same proband with its parents ignored).
The gates are broad-first-pass in both. `fit` and `score` read only the
dumps.

Same rules for every method:

- Candidates: the dump's units. A case whose spiked variants are not all
  candidates is a miss for every method.
- Gene: the case gene when a gene at the spiked site spells it, else every
  gene there (as M4's `score.rank_case`).
- Rank: pessimistic. A gene scores its best unit; rank = 1 + the other
  candidate genes scoring at least as high.
- Leave-publication-out: the case disease's `disease_terms` rows that cite
  the case PMID or any `OMIM:` reference, and every row of its MONDO and
  ORPHA exactMatch twins (one or two `disease_xref` hops), are removed
  before IC, background frequencies and gene annotations are computed
  (`World.reduced_view(..., twins=True)`, `Corpus.patched_many`). The
  gene_disease rows of a disease that is left with no phenotype row go
  from `moi_fit`, `disease_gene` and the focused mask
  (`m11.left_out_diseases`, `m11.kept_rows`).

Methods:

| method | score |
|---|---|
| `baseline` | gene-level Resnik (`db trio --hpo-method resnik`), the M4 method, over the same candidates |
| `rank` | `db rank` with the open weights fit on train |
| `rank_without_X` | `db rank` refit on train with component X removed |
| `rank_restricted` | `db rank` refit with REVEL as well (never shipped) |
| `*_focused` | the same, listing only `--mode focused` genes |

### Results (2026-12-17)

Public literature cases, not diagnostic yield. Cases: the M4 file
(Phenopacket Store), frozen gene split. Train: 1,500 of 5,885 cases, 474
genes; held out: 1,000 of 3,716 cases, 218 genes. Both are gene-stratified
(`m11.stratified`: genes in hash order, one case per gene per round); the
ids are in `selected_<split>.txt` beside the dumps. The full held-out split
was not run: collection took about 7.5 s per case, so 3,716 cases came to
about 7.7 h against the 6 h budget. Data: hpoa, genes_to_disease and hp.obo
v2026-12-09, GenCC 2026-12-17, ClinGen validity 2026-12-14, Orphadata
2026-06-23, MONDO SSSOM 2026-12-17, ClinVar 2026-12-08, AlphaMissense
(Zenodo 10813168), GENCODE v45, gnomAD v4.1 (a partial slice: most spiked
and background variants have no record, so `faf_common` is mostly 0),
1000 Genomes backgrounds (GT only). REVEL for the restricted fit from a
separate store, 19,661 of the dumped variants.

The ACMG feature in the benchmark closes PVS1's ClinVar mechanism route and
skips PS1 and PM5. 75% of the case variants are in ClinVar (train 2,522 of
3,382, held out 1,565 of 2,201), so those routes would read the answer.

Held out, leave-publication-out. Cells are top-1 / top-5 / top-10 % of
1,000 cases; 6 cases whose spiked variants are not all broad-first-pass
candidates count as misses for every method:

| method | singleton | trio |
|---|---|---|
| `baseline` | 12.4 / 27.3 / 35.8 | 12.4 / 27.4 / 36.2 |
| `rank` | 64.3 / 85.8 / 91.1 | 96.0 / 99.3 / 99.4 |
| `rank_focused` | 66.4 / 87.2 / 92.2 | 96.4 / 99.3 / 99.4 |
| `rank_restricted` (REVEL) | 66.4 / 86.3 / 91.2 | 96.4 / 99.2 / 99.4 |
| `rank_without_phenotype` | 57.1 / 77.1 / 87.1 | 95.1 / 99.0 / 99.4 |
| `rank_without_moi_fit` | 49.7 / 70.4 / 76.5 | 89.7 / 98.2 / 98.7 |
| `rank_without_variant_prior` | 50.2 / 73.1 / 80.3 | 90.6 / 98.4 / 99.4 |
| `rank_without_segregation` | 40.0 / 72.7 / 80.2 | 41.1 / 73.4 / 80.6 |
| `rank_without_acmg` | 61.8 / 83.8 / 90.5 | 96.0 / 99.3 / 99.4 |
| `rank_without_parentage`, `rank_without_call_quality` | not run: both features are 0 on every spiked unit | |

`baseline_focused` equals `baseline` in every cell. By MOI (`rank`, all
genes):

| MOI | n | baseline | rank singleton | rank trio |
|---|---|---|---|---|
| AD | 393 | 16.5 / 33.1 / 42.0 | 42.7 / 74.8 / 83.7 | 99.2 / 100.0 / 100.0 |
| AR | 562 | 9.8 / 23.5 / 31.5 | 77.6 / 92.5 / 95.7 | 93.8 / 98.9 / 99.1 |
| XLR | 45 | 8.9 / 24.4 / 35.6 | 86.7 / 97.8 / 97.8 | 95.6 / 97.8 / 97.8 |

Gates:

- Top-10 at least 15 points over the baseline: singleton 91.1 against
  35.8 (+55.3), trio 99.4 against 36.2 (+63.2). Met.
- The ACMG feature does not lower top-10: singleton 91.1 with it, 90.5
  without; trio 99.4 both. Met.
- Exomiser: not run. Neither Exomiser nor a Java runtime is installed here.

How to read them:

- The trio column is high by construction. AD and XLD cases are spiked
  de novo and the background has no de novo calls, so the de novo model
  isolates the causal variant. The singleton column is the informative one.
- The spiked variants are published pathogenic variants and the
  backgrounds are 1000 Genomes calls below AF 0.05, so the variant prior
  separates them more cleanly than in a clinical exome.
- The baseline ranks by phenotype alone among the same candidates. Its
  no-leave-out top-10 on 250 train trio groups is 94.8% (237 of 250),
  next to M4's 652 of 700 (93.1%), so the leave-out (with twins) is what
  takes it to 36%.

### What was tuned, on train only

- The phenotype feature: the raw best-disease log10 LR gave the empty-gene
  floor (-4 to -30, by number of terms) a large share of the weight. Held
  to [-2, 10], 0 for a gene with no disease (`pheno_features`): train
  loss 319 to 282 on the first 150 cases.
- The gene-disease leave-out rule: `emptied` over `strict`, from the
  train check above.
- Nothing else. L2 1.0, three rounds of pair re-selection, damped Newton.
  The held-out split was scored after the weights, ablations and the
  restricted fit were frozen: once before the gene-disease leave-out fix
  and once after the refit.

## Case reanalysis (M12)

Does `db case reanalyze` ([CASE.md](CASE.md)) surface a causal variant that
gained a P/LP ClinVar record between two releases, and can every change it
lists be traced to a release that changed? Code:
`scripts/m12_reanalysis_validation.py`.

Setup:

- Cases: the M4 file rebuilt from Phenopacket Store 0.1.27
  (`all_phenopackets.zip`, sha256 `d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a`,
  checked) with `benchmark-rank cases --fasta --gff` (GENCODE v45): 9,601
  cases, 3,716 held_out, as in M4.
- Sample: the 1,000 held_out cases of the M11 run, the gene-stratified
  order of `m11.stratified` (218 genes); the script checks the M11 index
  against it. The full held_out split has no M11 dump to rebuild from.
- ClinVar: GRCh38 VCF of 2025-12-15 (archive_2.0, md5 checked, 4,132,693
  rows loaded) and of 2026-12-15 (the current weekly, 4,623,846 rows).
- Stores: two copies of the M11 store (data as listed under db rank
  (M11)), ClinVar reloaded in each with `annotations load-clinvar --vcf`
  (md5 `8569c7ded09f17d4704caee5ebb263cd` for 2025-12-15,
  `829f5cbbca67480d313230ddd2aa627f` for 2026-12-15; the commands are in
  the script's docstring). Only the `clinvar` release differs between them.
- Background, reduced: no 1000 Genomes fetch. Each proband's calls are its
  broad-first-pass singleton candidates from the M11 dump (`collect`
  features), plus its causal variants (6 of 1,000 cases were missing one),
  het or hom as the dumped model says, INFO/AF=0.001 on every record (each
  passed the 0.01 ceiling in M11). Consequences from `db ingest --csq-gff`.
  Singletons only (no parents), 50 probands per DuckDB database, the M11
  batches.
- Per case: `db case create` with the 2025-12-15 store, focused mode,
  limit 50, the case's HPO terms; then `db case reanalyze --store` the
  2026-12-15 store. No leave-publication-out: the rank is not measured
  here.
- Truth, independent of the reanalysis: each causal variant's CLNSIG is
  read from the two raw ClinVar VCFs and classified by the script's own
  exact match on the first term (`Pathogenic`, `Likely_pathogenic`,
  `Pathogenic/Likely_pathogenic`, low penetrance folded in), not by
  `cli.case_reanalysis.is_plp`. A case counts when a causal variant is
  not P/LP in the old release and P/LP in the new one. A case counts as
  surfaced when the reanalysis lists a `gained_plp` assertion for every
  such variant.

### Results (2026-12-18)

Rerun after the review fixes (contig spelling, `dropped` kind, tracing
without the catch-all), with the raw-VCF truth: the same numbers as the
first run. The 5.2% gain rate and the counts of new top-10 entries, moves
and dropped units are properties of this sample (gene-stratified order,
reduced singleton background), not rates for a real cohort.

| | |
|---|---|
| cases | 1,000 (218 genes) |
| distinct causal variants | 798; P/LP in 2025-12-15: 493, in 2026-12-15: 518 |
| cases whose causal variant gained P/LP | 52 |
| of those, surfaced by the reanalysis | 52 (100%); all 52 causal variants were in the ranked list |
| of those, with a `new_top10`, `move` or `acmg` change on the causal variant | 0: only the `assertion` kind surfaces them |
| untraced changes | 0 |
| new top-10 entries | 17 (in 17 cases) |
| moves of more than 5 places | 21 |
| top-10 units dropped from the list | 0 |
| ACMG points or class changes | 76, all PVS1 (its ClinVar route) |
| ClinVar assertion changes | 6,530 (every case had at least one): 234 gained P/LP (90 on calls outside the ranked list), 211 lost P/LP, 6,085 other (a record added or removed outside P/LP, another class outside P/LP, other review stars) |
| review burden | 0.234 gained P/LP assertions per case, 52 of them on a causal variant |
| time per case | 14.6 s mean (create plus reanalyze), 3 workers on a shared machine |

The first 500 cases, run first, gave 24 of 24 surfaced, 0 untraced, 10
new top-10 entries and 12 moves.

How to read them:

- Every change is traced to `clinvar`, the one release that differs. The
  rank moves and new top-10 entries come from PVS1 in the rank's ACMG
  feature: its ClinVar mechanism route counts P/LP truncating variants in
  the gene, so a new P/LP record elsewhere in the gene changes the points.
- None of the 52 causal variants changed ACMG points, class or rank
  (crossing the 52 cases with their `acmg`, `new_top10` and `move`
  changes). PP5 is off and the rank leaves it out, so the plan's three
  kinds alone surface 0 of 52; the `assertion` kind surfaces all 52.
  It lists every ClinVar difference on the proband's calls, so 100%
  recall shows the store diff is read; the 234 gained P/LP assertions
  (182 not causal) are what a reviewer reads to find the 52.
- 0 untraced on a run where one source differs shows the tracing finds the
  source; it does not show it would refuse a wrong one. The unit tests
  cover that: identical snapshots with a changed result, and a change next
  to an unrelated release, are reported untraced.
- The gate in PLAN.md (100% surfaced, 0 untraced) is met on this sample.

```bash
M=data/m12
uv run python scripts/m12_reanalysis_validation.py run --cases $M/cases.jsonl \
    --m11 data/m11/held_out --old $M/stores/old.duckdb --new $M/stores/new.duckdb \
    --gff $M/ref/gencode.v45.annotation.gff3.gz --fasta $M/ref/GRCh38.fa.gz \
    --n 1000 --workers 3 -o $M/run
uv run python scripts/m12_reanalysis_validation.py summary -o $M/run \
    --cases $M/cases.jsonl --old $M/stores/old.duckdb --new $M/stores/new.duckdb \
    --old-vcf clinvar_20251215.vcf.gz --new-vcf clinvar_20261215.vcf.gz
```

## Head to head with Emedgene

`vcfclick benchmark-emedgene` compares `db rank` with Emedgene on your own
solved cases: the same VCF and the same HPO terms go to both tools, and the
causal variant's rank is read from `db rank` and from that case's Emedgene
export. It reports top-1/5/10/20 and the median rank for both tools, at
variant and gene level, with the paired top-10 table. Research preview: a
comparison of two rankers on solved cases, not diagnostic yield. Code:
`cli/benchmark_emedgene.py`, `benchmark/emedgene/`.

### Patient data

The command is built to run on real cases on your own machine:

- No network call: every input is a local file, and nothing is fetched.
  The test suite runs the command with every socket connect and name
  lookup blocked in every Python process it starts.
- No model or LLM call.
- Stdout, stderr and the JSON report carry totals only: counts, rates,
  intervals, the paired table, reason codes. A case is named by its
  manifest row number in progress lines and errors.
- Case ids, truth variants and genes, matched rows, Emedgene scores and the
  raw error text of a failed step go only to the `--per-case FILE` you ask
  for.
- `inspect` prints an export's column names and row count, never a row.
  It prints no name at all when a header cell looks like a value (a number,
  `chr1`, `chr1:1000`, an HGVS or HPO id), falls outside the name shape
  (letters, digits, space and `_-./()#%`, at most 40 characters), or
  repeats a value of its own column (a repeated `Pathogenic`): the header
  row is then likely a data row. A data row of plain words that repeat
  nowhere can still pass; check the printed names before you share them.
- The temporary scratch home holds the ingested case VCFs. Its path goes to
  stderr, and it is removed at the end, on Ctrl-C, SIGTERM and SIGHUP. A
  `kill -9` leaves it: remove the printed directory.
- The command refuses to write the report, `--per-case` or `--scratch`
  inside a git work tree (any directory with a `.git` above it, after
  symlinks are resolved), so a run from the checkout cannot be committed by
  accident. `--force` overrides.
  `.gitignore` lists `emedgene-benchmark*.json` and `emedgene-per-case*`.

The synthetic test cases are built by `tests/fixtures/make_emedgene_cases.py`.

### How to run it on your cases

1. Write the manifest, one object per solved case (JSON; a TSV with the
   same keys as its header works too):

   ```json
   [
     {"case_id": "C001", "vcf": "vcf/C001.vcf.gz", "ped": "ped/C001.ped",
      "proband": "P1", "hpo": "@hpo/C001.txt",
      "truth_variants": "chr7:117559590:ATCT:A", "truth_genes": "CFTR",
      "export": "exports/C001.csv"},
     {"case_id": "C002", "db": "fam2", "home": "/data/vcfclick", "proband": "P2",
      "hpo": "HP:0001250,HP:0001263", "truth_genes": "SCN1A",
      "export": "exports/C002.csv"}
   ]
   ```

   | field | meaning |
   |---|---|
   | `case_id` | unique; written only to `--per-case` |
   | `db` + `proband` | an existing vcfclick database, in `home` (else `--home`, else `$VCFCLICK_HOME`); its PED decides trio or singleton |
   | `vcf` (+ `ped`) + `proband` | or a VCF to ingest into a scratch home (`db create`, `db ingest --serial`, `db ped`) |
   | `family` | optional declared kind (`singleton`, `duo`, `trio`), used only when `db rank` could not run; `cases.family_kind_mismatch` counts disagreements |
   | `hpo` | the same terms Emedgene got: a comma list or `@FILE` (one term per line, `#` comments) |
   | `truth_variants` | causal variants, `chrom:pos:ref:alt` (`-` for an empty allele), `;` or `,` separated |
   | `truth_genes` | causal genes, `;` or `,` separated; one of the two truths is required |
   | `export` | that case's Emedgene export, CSV or TSV |
   | `column_map` | optional: this case's map instead of `--column-map` (an export layout that changed between Emedgene versions) |
   | `build` | optional: `GRCh38` (default) or `GRCh37` (`hg19`, `b37`, `hs37d5`), the build of the VCF and the truth variants. Without it a VCF case takes the build its `##contig` lengths name, else GRCh38. A `db` case must be GRCh38 |

   Relative paths resolve against the manifest's directory. Errors name the
   manifest row, never the case id.

2. Look at one export and write the column map:

   ```bash
   vcfclick benchmark-emedgene inspect exports/C001.csv
   cp examples/emedgene-column-map.example.toml ~/bench/map.toml   # edit the names
   vcfclick benchmark-emedgene inspect exports/C001.csv --column-map ~/bench/map.toml
   ```

3. Run it, writing outside the checkout:

   ```bash
   VCFCLICK_ANNOTATIONS_DB=~/stores/grch38.duckdb vcfclick benchmark-emedgene run \
       --manifest ~/bench/cases.tsv --column-map ~/bench/map.toml \
       -o ~/bench/emedgene-benchmark.json --per-case ~/bench/emedgene-per-case.tsv
   ```

   Options: `--preset` (the `db rank` preset for every case; default the
   `db rank` default, broad-first-pass; a name is passed to every
   `db rank` as `NAME@FINGERPRINT`, so a database home whose stored preset
   of that name differs is refused as `preset_mismatch`; a file is passed
   by its absolute path), `--mode focused|discovery`
   (default focused), `--rank-limit` (`db rank --limit`, default 500; a
   truth below it is a miss), `--fasta` (left-align indels before matching,
   and `db rank --fasta`), `--store`, `--home`, `--scratch DIR` (a new or
   empty directory, kept; default a temporary directory, removed),
   `--ingest-arg` (repeatable, passed to `db ingest` for VCF cases, e.g.
   `--ingest-arg=--csq-gff --ingest-arg=gencode.gff3.gz`), `--timeout`
   (seconds per subprocess).

   A VCF case with a PED is ingested with `--keep-reference`: the de novo
   model reads the parents' 0/0 calls and is blocked without them. A
   database case is ranked as it was ingested. The report counts every
   model `db rank` could not run, by reason (`vcfclick.blocked_models`),
   and the cases whose HPO terms `db rank` dropped or could not use
   (`cases.hpo`); stdout repeats both. A trio whose de novo model is
   blocked is not ranked on the same evidence as in Emedgene.

### GRCh37 (hg19) cases

The annotation store and `db rank` are GRCh38. A GRCh37 case, export or
truth is lifted to GRCh38 offline with a UCSC chain file you supply, by
the code of `vcfclick liftover` ([LIFTOVER.md](LIFTOVER.md)). Nothing is
downloaded.

How to run it on hg19 cases:

1. Get `hg19ToHg38.over.chain.gz` (UCSC, `goldenPath/hg19/liftOver/`) and
   an indexed GRCh38 FASTA (`samtools faidx GRCh38.fa`). Split
   multi-allelic VCFs: `bcftools norm -m - in.vcf.gz -Oz -o split.vcf.gz`.
2. Set `build = "GRCh37"` in the column map of the GRCh37 exports.
3. In the manifest, give each GRCh37 VCF case `"build": "GRCh37"`, or
   leave it out when the VCF's `##contig` lengths are GRCh37's (chr1
   249,250,621). Write the truth variants on GRCh37, as the case was
   solved. A `db` case must be GRCh38: give a GRCh37 case as its VCF.
4. Run with `--chain` and `--fasta`:

   ```bash
   VCFCLICK_ANNOTATIONS_DB=~/stores/grch38.duckdb vcfclick benchmark-emedgene run \
       --manifest ~/bench/cases.tsv --column-map ~/bench/map37.toml \
       --chain ~/ref/hg19ToHg38.over.chain.gz --fasta ~/ref/GRCh38.fa \
       -o ~/bench/emedgene-benchmark.json --per-case ~/bench/emedgene-per-case.tsv
   ```

What happens to each side:

- A VCF case is lifted with `vcfclick liftover` into the scratch home
  before `db ingest`; the PED is unchanged. The input hashes are of the
  original VCF. When more than 10% of its records are rejected (a wrong
  chain, a wrong `--fasta` or a wrong build), neither tool is scored on
  the case: reason `vcf_unlifted_share`.
- An export row keeps its Emedgene rank. A row whose variant does not lift
  keeps its place with a placeholder, so a dropped row never moves a truth
  up; its gene still counts. `export_rows.variant_unlifted` counts those
  rows (they are not part of the 5% unparsed rule). When more than 10% of
  an export's rows do not lift, neither tool is scored on the case:
  reason `export_unlifted_share`.
- Every truth variant of a GRCh37 case is lifted and counted. One that
  does not lift makes the case could-not-run for both tools, reason
  `truth_unlifted`. So does a truth that lifts while its own VCF record
  is rejected by `vcfclick liftover` (a REF that runs past a block edge, a
  b37 `MT` on an hg19 `chrM` chain): vcfclick could never list it. To
  find those, the case's liftover writes its rejected records to a reject
  file (mode 0600) beside the lifted VCF in the scratch home; it is read
  and deleted before the next step.
- A GRCh37 case whose column map is not GRCh37 is counted in
  `warnings.build_mismatch`: its export rows are not lifted and will not
  match.
- Lifted variants carry chr-style names (`chr1`). With `chrom_style =
  "exact"` the database side must use them too; `auto` drops the prefix.
- Without `--chain`, a GRCh37 map, manifest build or VCF header stops the
  run with a message naming `--chain`. A manifest build that the VCF
  header contradicts stops the run too.

The report's `liftover` block (null without `--chain`) records the chain's
sha256 and the totals per side: `export` (rows, rows not lifted, by
reason, cases over the reject share), `truth` (lifted, not lifted, cases
`truth_unlifted`, by reason, `vcf_rejected`) and `vcf` (cases, records,
lifted, rejected by reason, cases over the reject share). `truth.lifted`
counts the truths of the cases kept; `truth.unlifted` counts every truth
that did not lift, `vcf_rejected` those of them whose VCF record was
rejected.
`cases.builds` counts the cases per build, and the per-case file adds
`case_build`, `export_build` and `emedgene_rows_unlifted`. Stdout prints
one line of lift totals.

### The column map

A TOML file (`examples/emedgene-column-map.example.toml`):

| key | values |
|---|---|
| `build` | `GRCh38` (or `hg38`), or `GRCh37` (`hg19`, `b37`, `hs37d5`): lifted to GRCh38 with `run --chain` and `--fasta` ([GRCh37 cases](#grch37-hg19-cases)); refused without them |
| `delimiter` | `auto` (`.tsv` tab, `.csv` comma, else sniffed from the header line), `,`, `\t` or `tab`, `;`, `\|` |
| `header_row` | 1-based line of the column names (exports with a preamble) |
| `chrom_style` | `auto`: `chr` dropped and `M` read as `MT` on every side; `exact`: compared as written |
| `rank_order` | `ascending` (rank 1 best) or `descending` (a score column used as the rank) |
| `[columns] gene` | required; genes in one cell split on `,` `;` `\|`; inside each part the HGNC-like words (a letter, then letters, digits, `-`) are kept and the rest dropped, so `BRCA1 (NM_007294.4)` is BRCA1 and `KCNQ2 KCNQ3` is two genes |
| `[columns] chrom pos ref alt` | together, or instead one `variant` column; a multi-allelic alt (`G,T`) lists one variant per allele |
| `[columns] variant` | `chr1:1000:A:G`, `1-1000-A-G`, `chr1_1000_A_G`, `1:1000:A>G`, `chr1:1000 A>G`, `chr1 1000 A G`, HGVS genomic substitutions `chr1:g.1000A>G` and `NC_000001.11:g.1000A>G` (the accession version is not checked). HGVS `del`, `dup`, `ins` name no bases and do not parse. |
| `[columns] rank` | optional; without it the rank is the row order. Digits with an optional decimal point and exponent; a comma (`1,500`, `1,5`) does not parse |
| `[columns] score`, `classification` | optional; copied to `--per-case` for the matched row |

An unknown key, a missing required column, both `variant` and the split
columns, or a mapped column the export lacks is an error that names the key
and the column. XLSX is refused: it needs openpyxl, which is not a vcfclick
dependency; save the sheet as CSV or TSV.

### Matching

- Variant: chrom normalised (`chrom_style`), alleles upper case, `-` or `.`
  an empty allele, then the shared suffix and the shared prefix trimmed
  down to the empty string with POS moved past the prefix. The VCF's
  anchored `chr1:1000:AC:A` and an export's `1:1001:C:-` match. With
  `--fasta`, every side (truth, export, `db rank`) is left-aligned first
  (`benchmark/normalize.left_align`); without it, an indel in a repeat
  matches only when both sides chose the same position.
  `matching.normalisation` says which was applied.
- Gene: upper case, an alias or previous symbol mapped to the approved
  symbol through the store's HGNC table (`annotations load-hgnc`), on the
  truth, the export and the `db rank` genes. `matching.gene_aliases` is
  false when the store has no alias table.

### Ranks and metrics

- One counting rule for both tools. A list is a run of entries (an export
  row, a `db rank` candidate), each listing variants and genes. A truth's
  rank is one plus every distinct non-truth item listed by an entry placed
  before the truth's best entry, or tied with it and listing no truth. The
  other gene of the truth's row and the other variant of a compound-het
  candidate are not counted against it.
- vcfclick: the `db rank` list in `db rank`'s order. Candidates tie only
  when their unrounded scores are equal (`tie_group` in the `db rank`
  JSON); the shown score is rounded to 4 places. `db rank` lists only the
  variants each candidate reads (`chosen`), so a truth that is an unlisted
  member of a candidate is a variant miss while its gene hits;
  `warnings.variant_miss_not_chosen` counts those cases. Emedgene lists
  every row, so this counts against vcfclick only.
- Emedgene: the rank column (or the row order). A variant or gene on
  several rows takes its best row. A row whose rank does not parse sorts
  last; a row whose variant or gene does not parse still takes a place, so
  no truth moves up. `export_rows` counts them, and stdout prints the
  counts. A case fails as `export_rank_unreadable` or
  `export_variant_unreadable` when more than 5% of its rows have a rank or
  a variant that does not parse (a rank mapped to a text column, ref and
  alt mapped to the wrong columns).
- Two warnings, counted in `warnings` and printed on stdout, flag a column
  map that reads but is probably wrong: `rank_order_disagrees` (the rank
  goes down along the rows in most rows: a score mapped as the rank, or
  the wrong `rank_order`) and `no_variant_overlap` (no export variant is a
  `db rank` candidate: swapped ref and alt, or `pos` mapped to an end
  column). A short export can have no overlap legitimately.
- Ties are pessimistic on both sides: a truth tied with other items takes
  the worst position of the tie (`ties` counts the cases). Two truths of
  one case in one tie do not push each other down.
- A case hits at k when its best truth ranks at k or better. A truth a
  tool does not list is a miss at every k.
- Every figure is over the paired cases: both tools ran, and the case has
  a truth at that level. A case a tool could not run is counted under
  `not_run` by reason: `vcf_missing`, `ped_missing`, `ingest_failed`,
  `ped_failed`, `db_missing`, `proband_missing`, `preset_mismatch`, `rank_failed`,
  `rank_output_unreadable`, `timeout`, `truth_unreadable`;
  `export_missing`, `export_unsupported_format`, `export_unreadable`,
  `export_columns_missing`.
- Median rank counts a miss, or a rank beyond `rank_limit` on either
  tool, as worse than any rank; it is null when the median falls there.
  `db rank` lists at most `--rank-limit` candidates while an export lists
  every row: the shared cap keeps the medians comparable.
- Wilson 95% intervals on every top-k rate; the paired top-10 table (both,
  only vcfclick, only Emedgene, neither) with a two-sided exact McNemar p
  (binomial on the discordant pairs; 1 when there are none).
- Strata: `all` (every case), and one per family kind (`singleton`,
  `duo`, `trio`) holding only the paired cases of that kind, so its
  `cases` equals its `paired`. The kind is `db rank`'s own
  (`family.kind`). `not_run.by_declared_family` counts the cases a tool
  could not run by the manifest's `family` (`undeclared` without one).

The report records `vcfclick.version`, `vcfclick.commit` (the git commit
when run from a vcfclick checkout, else null), `backend`, the preset name
and fingerprint, `mode`, `rank_limit`, the weights (`weights_detail`: name,
variant and fit record), the blocked models, the `--ingest-arg` flag names
(not their values), the store's `annotation_sources` releases, the sha256
of the manifest and each column map, and `inputs.case_inputs_sha256`, one
digest over every case's export, VCF, PED and HPO hashes (the per-file
hashes are in `--per-case`). It holds no path, time or case id, and its JSON is byte-stable
(sorted keys, rates and intervals to 4 places, p to 6 significant digits):
two runs on the same inputs give the same bytes.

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

- a built-in: `vcfclick-acmg` (vcfclick's ACMG engine, below),
  `echo-erepo` (copies the ERepo codes; reads the truth file, so it only
  checks the harness) or `all-vus` (every record VUS, no criteria);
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
A predictions document may carry a `banner` string (`vcfclick-acmg`
writes its research-preview banner there); the run and `score` print it
first and copy it into `report.json`.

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
ClinVar. `co_fires` counts records where both PM2 and BS1 (or PM2 and
BA1) are predicted met; the run prints it. The `echo-erepo` stub scores
1.00 on every criterion; `all-vus` agreement equals the truth set's VUS
share.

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
for BS4. Background sites follow Mendelian inheritance on chr1 to chr22:
2,000 where parentage is meant to confirm or contradict (M3 needs 1,000
marker SNVs on 10 or more autosomes), 5 where it is meant to stay
unconfirmed. A het call's alt fraction is kept in [0.3, 0.7], inside the
default AB gate. The seed is fixed (20261214).

`predict-families` runs vcfclick's own family rules on every family:
`db create`, `db ingest --keep-reference --serial`, `db ped` and
`db evidence --acmg --acmg-phenotype-fit highly_specific --variant TARGET`,
each family in a fresh process with its own `VCFCLICK_HOME`, on the
backend `VCFCLICK_BACKEND` names. The annotation store is synthetic: gene
SYNFAM1 over the target and the PM3 partner, one gnomAD record elsewhere
on chr1 and 30x coverage at both sites, so both meet PM2. The partner's
class is the VCF's `INFO/CLNSIG`.

```bash
vcfclick benchmark-acmg predict-families --families fam/ -o fp.json   # fp.score.json beside it
```

The command prints the research-preview banner first. A family whose run
crashed or passed the 600 s timeout has no prediction: the score counts it
under `errors` and leaves it out of TP, FP, FN and TN. With any such
family the command writes both files and then exits 1.

Result (2026-12-15, seed 20261214, 50 met and 50 not met per criterion):

| Criterion | chDB met on positives | chDB met on negatives | DuckDB met on positives | DuckDB met on negatives |
|---|---|---|---|---|
| PS2 | 50/50 | 0/50 | 50/50 | 0/50 |
| PM6 | 50/50 | 0/50 | 50/50 | 0/50 |
| PM3 | 50/50 | 0/50 | 50/50 | 0/50 |
| PP1 | 50/50 | 0/50 | 50/50 | 0/50 |
| BS4 | 50/50 | 0/50 | 50/50 | 0/50 |

500 families per backend, 0 errors, 0 `not_evaluable`. Every PP1 positive
scores 5 meioses (N 1/32, Strong); every PS2 positive 2 SVI points
(Strong), every PM6 positive 1 (Moderate), every PM3 positive 1 (Moderate).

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

### vcfclick-acmg classifier

`--classifier vcfclick-acmg` runs vcfclick's ACMG engine
([ACMG.md](ACMG.md)): BA1, BS1, PM2, BS2, PP3 and BP4 from the annotation
store `VCFCLICK_ANNOTATIONS_DB` names, Tavtigian points and class. It needs
no ingest (no `--csq-gff`) except for PVS1, which reads the consequence
step's transcript and the run's `--fasta` ([PVS1](#pvs1) below); PP5 and
BP6 stay off, as ClinVar is part of the truth. The report's
`strength_agreement` gives, per criterion, how often the strength matches
where truth and prediction are both met (an ERepo code without a suffix
carries its default strength). `VCFCLICK_ACMG_PREDICTOR` names the primary
predictor of PP3 / BP4 (default `alphamissense`). `VCFCLICK_ACMG_GENE_FILE` names a gene file; none was used below, so
every gene gets the generic thresholds (BA1 5%, BS1 1%, PM2 0.1%).

Run of 2026-12-15 on truth `7ec24a0f7d61`. Store: gnomAD v4.1 exomes and
genomes sites for the truth variants' regions (393,028 and 162,373
records, fetched over tabix-HTTPS; no chrM), gnomAD v4.0 exome and v3.0.1
genome coverage at those positions (1 bp bins, 393,809 and 670,344),
AlphaMissense (Zenodo 10813168) and REVEL v1.3 predictor scores, primary
predictor AlphaMissense. The PM2 fold (BS1 / 10) was fixed on dev before
the single held-out run.

`scripts/acmg_benchmark_store.sh` builds that store and runs the
classifier; its header lists the source URLs. A region is every truth
variant position padded by 5 bp, positions at most 1,000 bp apart merged
(1,226 regions). The script keeps only the INFO keys `load-gnomad` reads,
loads exomes before genomes and coverage at `--bin-size 1`:

```bash
scripts/acmg_benchmark_store.sh regions truth/ work/
scripts/acmg_benchmark_store.sh fetch work/                     # network
scripts/acmg_benchmark_store.sh load work/ revel-v1.3_all_chromosomes.zip
scripts/acmg_benchmark_store.sh run truth/ work/ dev
scripts/acmg_benchmark_store.sh run truth/ work/ heldout
# = VCFCLICK_ANNOTATIONS_DB=work/store.duckdb vcfclick benchmark-acmg run \
#     --truth truth/ --classifier vcfclick-acmg --split heldout -o work/runs/heldout
```

A store rebuilt from the fetched files at commit 09b5942 gave reports
identical to the ones below. `tests/fixtures/acmg/vcfclick_acmg_7ec24a0f7d61.json`
pins both reports whole and the store's row counts and content sums. With
`VCFCLICK_ACMG_TRUTH_DIR` (the truth directory) and `VCFCLICK_ACMG_STORE`
(the store) set, `test_vcfclick_acmg_reproduces_the_documented_run` reruns
dev and held-out on a copy of the store (about 20 s) and compares; it is
skipped otherwise. A threshold change (M9) updates the file with
`VCFCLICK_UPDATE_GOLDENS=1` and this table in the same change.

| Held-out (10,609 ERepo records) | TP | FP | FN | Not evaluable | Precision | Recall |
|---|---|---|---|---|---|---|
| BA1 | 232 | 3 | 670 | 22 | 0.9872 | 0.2572 |
| BS1 | 23 | 158 | 583 | 16 | 0.1271 | 0.0380 |
| PM2, all | 7,145 | 1,397 | 177 | 190 | 0.8365 | 0.9758 |
| PM2, approved on or after 2023-11-01 | 5,101 | 1,120 | 101 | 90 | 0.8200 | 0.9806 |
| PM2, approved before 2023-11-01 | 2,044 | 277 | 76 | 100 | 0.8807 | 0.9642 |
| PP3 | 1,997 | 368 | 1,286 | 1,984 | 0.8444 | 0.6083 |
| BP4 | 557 | 391 | 1,358 | 2,023 | 0.5876 | 0.2909 |

Co-fires: PM2+BS1 0, PM2+BA1 0. Of the 177 PM2 misses, 151 are
`not_evaluable`, 148 of them on chrM (no gnomAD chrM data loaded). The 3
BA1 false positives are RUNX1 indels the Myeloid Malignancy VCEP curated
LB or VUS. Most BA1 and BS1 misses are VCEP gene-specific thresholds below
the generic ones (dev: 121 of 204 BA1 misses have a benign statistic
between 0.1% and 5%); they need the CSpec rules of M9. Classification
agreement is 0.3134 on ERepo records (VUS share 0.2994): PVS1 (not_evaluable on this store, which holds no transcripts; see PVS1 below), PS1,
PM1, PM4 and PM5 are not evaluated yet; the family criteria are
scored on the synthetic pedigrees only. PS3, BS3, PS4 and PP4 come only from
a user's `--evidence-file` ([ACMG.md](ACMG.md#user-asserted-evidence-ps3-bs3-ps4-pp4));
the benchmark has none, so they are `not_evaluable` and score 0 points. On
this store (the M7 store, no transcripts and no SpliceAI scores) BP7 (M9a)
is `not_evaluable` on every record.

Splice criteria (M9a), dev, against the PVS1 store with the bcftools csq
step: BP7 is `not_met` on 461 records (not synonymous or intronic at or
beyond +7/-21, or a protein change) and `not_evaluable` on 232 (no
SpliceAI score). BP7 reads the transcript of the record's own gene and
counts a synonymous term listed after `splice_region_variant`; before
that change the split was 457 / 236. No SpliceAI file is loaded, so PP3 and BP4 TP, FP, FN, TN
and the class agreement (0.3318 on ERepo records) equal the M8 run's. BP4
on 63 protein-changing records moves from `not_evaluable` to `not_met`;
one PP3 moves from `not_met` to `not_evaluable`.

Dev (3,550 ERepo records, same store): BA1 precision 0.9902 (101 / 102),
PM2 recall 0.9582 (0.9612 on or after 2023-11-01, 0.9489 before); 0
co-fires. With exome coverage only, dev PM2 recall was 0.9476.

#### PVS1

Run of 2026-12-16 on truth `7ec24a0f7d61`, DuckDB backend. Store: the one
above plus GENCODE v45 transcripts, ClinVar 2026-12-08 with
`variant_summary.txt.gz`, ClinGen dosage (2026-12-14) and gnomAD v4.1.2
constraint (`scripts/acmg_benchmark_store.sh load-pvs1`). The run has the
consequence step and the FASTA (`run-pvs1`: `--csq-gff` GENCODE v45,
`--fasta` the GENCODE GRCh38 primary assembly). Dev was read for the miss
categories below. Held-out first ran once before the review fixes of PR
#110 (contig spellings, a FASTA without the contig, IC1 limited to the
gene's own MANE transcripts); dev and held-out were rerun after them on
2026-12-16, and every record got the same PVS1 state and leaf. A
`not_evaluable` PVS1 counts as not met.

**The held-out PVS1 figures below are no longer a clean held-out result.**
The M8 held-out breakdown listed "NF3 32" among its 70 false positives;
those in-frame deletions led to the in-frame fix of M9b
([Protein criteria](#protein-criteria-m9b)), so the rule changed after
held-out errors were read. The held-out tables are the runs after that
fix. The independent evidence for the fix is dev: PVS1 false positives 15
before, 9 after. Before the fix held-out had 70 false positives (2,073 TP
and 45 FP after it); the pre-fix PVS1 golden is in commit 67b0bd0, and
the PR #113 rerun reproduced the committed post-fix PVS1
blocks exactly.

The default suite and CI skip this table (the data are private). With
`VCFCLICK_ACMG_TRUTH_DIR`, `VCFCLICK_ACMG_PVS1_STORE` (the M9 store, with
the repeat mask), `VCFCLICK_ACMG_PVS1_GFF` and `VCFCLICK_ACMG_PVS1_FASTA`
set, `test_vcfclick_acmg_reproduces_the_documented_pvs1_run` reruns dev,
held-out, the held-out run with expert-panel ClinVar records excluded, the
held-out ClinVar-route ablation, the dev and held-out leak-free runs of
[Protein criteria](#protein-criteria-m9b) and their four "without"
baselines, and compares the PVS1 blocks, the PS1 / PM5 / PM4 / BP3 blocks
and the ERepo 3-class agreement with
`tests/fixtures/acmg/vcfclick_acmg_pvs1_7ec24a0f7d61.json`.

Headline, leak-free: the ClinVar store holds the expert-panel submissions
the truth set comes from, so the headline run leaves ClinVar records
reviewed by an expert panel or a practice guideline (3 and 4 stars) out of
PVS1's ClinVar counts (`VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1`, the
`db evidence --acmg-pvs1-exclude-expert-panel` setting; off by default for
users). Held-out ran once per setting on 2026-12-17:

| PVS1, held-out ERepo records | TP | FP | FN | TN | Not evaluable | Met/not-met agreement | Exact strength (both met) |
|---|---|---|---|---|---|---|---|
| **ClinVar route on, expert panel excluded (leak-free)** | 2,063 | 45 | 213 | 2,144 | 126 | **0.9422** | 0.8100 (1,671 / 2,063) |
| ClinVar route on (default) | 2,073 | 45 | 203 | 2,144 | 117 | 0.9445 | 0.8186 (1,697 / 2,073) |
| ClinVar route closed (`VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0`) | 1,360 | 37 | 916 | 2,152 | 842 | 0.7866 | 0.8022 (1,091 / 1,360) |

Excluding the expert-panel records turns 10 held-out true positives into
misses (9 of them `not_evaluable`) and leaves the 45 false positives.

The tables above and the breakdown below are the runs after the in-frame
fix of M9b ([Protein criteria](#protein-criteria-m9b)): before it, every
in-frame deletion was typed nonsense, with 70 held-out and 15 dev false
positives. The critical-region threshold table further down is the
decision record from before the fix.

The breakdown below is the default run (route on, nothing excluded):

| PVS1, ERepo records | Truth met | Truth not met | TP | FP | FN | TN | Not evaluable | Met/not-met agreement | Exact strength (both met) |
|---|---|---|---|---|---|---|---|---|---|
| Held-out | 2,276 | 2,189 | 2,073 | 45 | 203 | 2,144 | 117 | 0.9445 | 0.8186 (1,697 / 2,073) |
| Held-out, approved on or after 2023-11-01 | 1,387 | 1,726 | 1,206 | 39 | 181 | 1,687 | 96 | 0.9293 | |
| Dev | 915 | 452 | 832 | 9 | 83 | 443 | 26 | 0.9327 | 0.7428 (618 / 832) |

Held-out misses (248):

- 127 not met where the curators applied PVS1 (leaf `NULL0`: not a null
  variant on the MANE Select transcript). By their bcftools csq terms on
  any transcript: 75 splice-region (non-canonical splice sites), 18
  missense, 20 intronic, 5 synonymous (BRCA1, DYSF, ATM, GAA, APC and
  others); 4 stop-lost (GCK, PAX6) and 1 frameshift through the stop codon
  (TP53), which the tree does not count as null; 3 canonical splice sites of
  a 5' non-coding exon (TP53 exon 1, PAX6 exon 3), which the tree reads as
  leaving the CDS intact; 1 chrM stop gain that vcfclick does not see
  because it translates with the standard code.
- 31 `not_evaluable`: a +/-1,2 variant at the exon holding the start codon.
- 19 `not_evaluable`: exon deletions (structural variants, out of scope).
- 10 `not_evaluable` on a CDS that is not a multiple of 3: 9 mitochondrial
  transcripts whose stop codon is completed by polyadenylation, and 1 PAX6
  deletion whose only null consequence was on a transcript with an
  incomplete CDS; 5 more on chrM have no MANE Select transcript.
- 5 `not_evaluable`: no LoF mechanism (no HI 3/30, fewer than 2 ClinVar LoF).
- 3 REF mismatch against the FASTA; 3 NMD or exon-frequency leaves (NF2,
  NF4, SS2) where the curators applied PVS1.
- 45 met where the curators did not: NF1 19, splice leaves 11, NF6 7, NF3 4 (the
  ClinVar critical-region proxy finds truncating variants downstream),
  IC2/IC3 4.

Strength: 376 of the 2,073 both-met records differ, mostly Very Strong in
the truth against Strong from NF3/SS7/SS3 (gene specifications such as GCK,
APC, RAG1, CYP1B1, MECP2 that keep Very Strong when NMD is escaped) and
Strong in the truth against SS1 Very Strong (CDH1). They are CSpec rules
for M9.

ClinVar route: the ClinVar store holds the VCEP submissions the truth set
comes from; the variant itself is never counted, but other curated
variants of the gene are. `pvs1.mechanism_basis` in predictions.json lists
the routes that established the mechanism (`clingen_hi`, `gene_file`,
`clinvar_count`). `VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0` closes the
ClinVar route (the run's `settings.pvs1_clinvar_mechanism` is then false):

| Held-out, ClinVar route closed | TP | FP | FN | TN | Not evaluable | Met/not-met agreement | Exact strength (both met) |
|---|---|---|---|---|---|---|---|
| `VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0` | 1,360 | 37 | 916 | 2,152 | 842 | 0.7866 | 0.8022 (1,091 / 1,360) |

Before the in-frame fix, 728 of the 2,143 held-out met calls rested on the
ClinVar route alone (713 agree with the truth, 15 do not); closing it
turns them `not_evaluable` (`MECH?`).

Critical-region threshold (decision of 2026-12-17): the proxy needs one
downstream ClinVar 2-star P/LP truncating variant. Two was evaluated on
the dev split only, to be adopted only if dev met/not-met agreement did
not drop (`VCFCLICK_ACMG_PVS1_CRITICAL_MIN=2`):

| PVS1, dev | TP | FP | FN | TN | Not evaluable | Met/not-met agreement |
|---|---|---|---|---|---|---|
| >= 1 (kept), route on | 831 | 15 | 84 | 437 | 26 | 0.9276 |
| >= 2, route on | 828 | 15 | 87 | 437 | 26 | 0.9254 |
| >= 1 (kept), expert panel excluded | 816 | 15 | 99 | 437 | 26 | 0.9166 |
| >= 2, expert panel excluded | 810 | 15 | 105 | 437 | 26 | 0.9122 |

Agreement dropped, so >= 1 stays and held-out was not run at >= 2. On dev
the second variant removed no false positive: every NF3 call it undid was
a true positive.

The gnomAD exon-frequency node reads only the gnomAD rows of the store,
which here hold the truth variants' regions (+/-5 bp), so it rarely finds a
frequent LoF variant elsewhere in the exon.

ERepo classification agreement at M8, with PVS1 in the sum: held-out 0.3390
(0.3134 before), dev 0.3318 (0.3073).

#### Protein criteria (M9b)

PS1, PM5, PM4 and BP3 ([ACMG.md](ACMG.md#protein-criteria)) on truth
7ec24a0f7d61, the M8 store plus the UCSC hg38 `simpleRepeat` mask
(`acmg_benchmark_store.sh load-repeats`, 1,049,715 regions), GENCODE v45
and the GRCh38 primary assembly (`run-pvs1`). PM1, PP2 and BP1 have no
input in this run (no domain BED, no CSpec) and stay `not_evaluable`.

Headline, leak-free: the ERepo curations are ClinVar expert-panel records,
and they are most of the PS1 / PM5 comparators. The headline run leaves
expert-panel and practice-guideline records out of both the PVS1 counts and
the comparators (`VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1`,
`VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=1`). Rules were developed on
dev; held-out ran once per setting on 2026-12-17.

Review rerun (PR #113, 2026-12-17). The code-review fixes were made and
checked on dev only, then dev and held-out ran once more through the
golden test: PM5 counts beside a same-change comparator when a CSpec
switches PS1 off, PM5 is not met at SpliceAI >= 0.2, PM4 / BP3 / PM1 /
PP2 / BP1 read a consequence term only on the MANE transcript, and an
insertion anchored on a repeat's last base is outside it. Without a CSpec
or SpliceAI the first two change nothing here. The MANE-only term turned
4 held-out PM4 calls on chrM transcripts (no MANE Select) into
`not_evaluable`, one of them a false positive, and moved records with a
term on another transcript only from `not_met` to `not_evaluable`. PS1,
PM5 and every agreement figure are unchanged.

| Held-out ERepo records | TP | FP | FN | TN | Not evaluable | Precision | Recall |
|---|---|---|---|---|---|---|---|
| **PS1, leak-free** | 4 | 5 | 149 | 3,252 | 576 | 0.444 | 0.026 |
| **PM5, leak-free** | 127 | 161 | 1,016 | 3,276 | 54 | 0.441 | 0.111 |
| PS1, default | 47 | 23 | 106 | 3,234 | 576 | 0.671 | 0.307 |
| PM5, default | 675 | 418 | 468 | 3,019 | 54 | 0.618 | 0.591 |
| PM4 (either) | 135 | 37 | 58 | 2,787 | 204 | 0.785 | 0.699 |
| BP3 (either) | 10 | 0 | 2 | 2,281 | 173 | 1.000 | 0.833 |

| Dev ERepo records | TP | FP | FN | TN | Not evaluable |
|---|---|---|---|---|---|
| PS1, leak-free / default | 0 / 14 | 4 / 14 | 82 / 68 | 692 / 682 | 134 / 134 |
| PM5, leak-free / default | 33 / 249 | 55 / 200 | 263 / 47 | 840 / 695 | 15 / 15 |
| PM4 | 63 | 0 | 6 | 474 | 25 |
| BP3 | 10 | 0 | 1 | 353 | 16 |

PS1 and PM5 by applied strength (held-out, met against truth met / not
met): leak-free PM5 Moderate 35 / 40, Supporting 92 / 121, PS1 Moderate
3 / 4, Strong 1 / 1; default PM5 Moderate 440 / 150, Supporting 235 / 268,
PS1 Moderate 22 / 14, Strong 25 / 9.

- PS1 `not_evaluable` (576 held-out) is mostly intron and UTR positions:
  the splicing PS1 of Walker 2023 is not implemented. The dev misses were
  splice-site variants of HNF1A, BMPR2, IDUA and RPGR.
- PM5 false positives cluster in genes whose CSpec drops or restricts PM5
  (LDLR, ITGB3, CDKL5 on dev): the CSpec hook's `off` list is the fix.
- PM4 strength: 35 of the 135 held-out both-met records are Supporting in
  the truth (a CSpec choice) against Moderate here. Held-out PM4 misses:
  40 not met with no PVS1 call (not characterised further), 11 not met
  because PVS1 is met, 7 `not_evaluable` (before the review rerun). 19 of
  the 37 false positives are RUNX1 (dev had none). No rule changed after
  held-out was read; the review fixes above came from code review.

ERepo 3-class agreement (P/LP, VUS, LB/B, from points; computed from the
report's `classification.erepo.confusion`), with the M9b criteria and
without them (`VCFCLICK_ACMG_SKIP_CRITERIA=m9b` leaves PS1, PM5, PM4, BP3,
PM1, PP2 and BP1 out before the caps):

| | Held-out | Dev |
|---|---|---|
| Leak-free | 0.5015 (0.4869 without) | 0.4896 (0.4792 without) |
| Default | 0.5208 (0.4876 without) | 0.5231 (0.4792 without) |

Expert B/LB records at 6 points or more, held-out: 2 leak-free and 3
default. Two are PVS1 Very Strong alone (RYR1 chr19:38580126 CA>C, LZTR1
chr22:20989676 38-bp deletion); the third (default only) is MECP2
chrX:154032241 G>A at PP3 Strong + PM5 Moderate + PM2, where the curators
also applied PM5 and PP3 and reached LB through BS1 and BS2. On dev the
count was 4 before PM4 stopped combining with PVS1 and the in-frame PVS1
fix, and 0 after.

PVS1 fix: in-frame deletions were typed nonsense (leaf NF3) because the
shifted reference stop was compared with the reference protein length.
The fix lowers PVS1 false positives on dev from 15 to 9 and on held-out
from 70 to 45; the PVS1 tables above are the runs after it.

#### ClinGen CSpec (M9d)

Run on 2026-12-25 at commit 4fe957b, truth aac5c4c1ddb6, open-only:
AlphaMissense is the primary predictor, and REVEL, BayesDel, CADD and
SpliceAI are NULL in a copy of the M9b store. Leak-free flags on
(`VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1`,
`VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=1`), every opt-in departure
off. CSpec snapshot accessed 2026-12-17 (`api_svis.json` sha256 `28e20daf36fec2cb27e38c6ba21a1d1ff3f42b7412458377eaf269200f122b4c`;
131 Released specifications, 934 reviewed rows, 0 stale), loaded into the
copy with `annotations load-cspec --dir SNAPSHOT`: the curated AF
cut-offs, splice and protein rules and the 151 PVS1 strength rules
checked against each spec's transcript (docs/ACMG.md). The classifier
picks a record's specification from its gene, MONDO id and mode of
inheritance, never its expert panel. Developed on dev; held-out was run
twice: once at 258d659, then after the two read-through rules (4fe957b), dev first; both runs give the same predictions record by record. The previous pinned run (truth
7ec24a0f7d61, 655 curated entries) gave held-out 0.5531, dev 0.5366; on
truth aac5c4c1ddb6 before the curated AF, splice, protein and PVS1 rules
it gave dev 0.5376, held-out 0.5516.

Recipe (`scripts/acmg_benchmark_store.sh`): `load-pvs1` and
`load-repeats` build the M9b store; `open-store M9B_STORE WORK SNAPSHOT`
copies it, sets the REVEL, BayesDel, CADD and SpliceAI columns NULL,
removes their source rows and runs `annotations load-cspec --dir
SNAPSHOT`; `run-cspec TRUTH_DIR WORK SPLIT GFF3 FASTA cspec|generic` runs
one arm with the leak-free flags; `benchmark-acmg score` scores its
predictions. Each run's `predictions.json` records the store's predictor
columns (`settings.predictor_columns`, rows with a score): AlphaMissense
71,034,269, REVEL, BayesDel, CADD and SpliceAI 0.

`test_vcfclick_acmg_reproduces_the_documented_cspec_run`
(tests/test_benchmark_acmg.py; private data: `VCFCLICK_ACMG_TRUTH_DIR`,
`VCFCLICK_ACMG_CSPEC_STORE`, `VCFCLICK_ACMG_PVS1_GFF`,
`VCFCLICK_ACMG_PVS1_FASTA`) reruns both arms on both splits and pins
them in `tests/fixtures/acmg/vcfclick_acmg_cspec_aac5c4c1ddb6.json`; its
CSpec arm reproduces the `run-cspec` figures.
`test_benchmark_doc_prints_the_pinned_cspec_run` checks this section
against that file.

ERepo 3-class agreement (P/LP, VUS, LB/B, from points):

| | Held-out (n 10,703) | Dev (n 3,620) |
|---|---|---|
| CSpec | 0.5621 | 0.5912 |
| `--acmg-generic` | 0.5005 | 0.4914 |
| CSpec, every opt-in on (not the default; see below) | 0.5851 | 0.6182 |

5-class agreement (P, LP, VUS, LB, B), CSpec arm: held-out 0.4176, dev
0.4050; every opt-in on: 0.4377, 0.4315.

The opt-in row is the integration run of 2026-12-25 on truth
aac5c4c1ddb6, before the PVS1 transcript check, with
`VCFCLICK_ACMG_SPLICE_LOCATION_ONLY=1`,
`VCFCLICK_ACMG_LB_TWO_SUPPORTING=1`,
`VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=dated` and
`VCFCLICK_ACMG_SPLICE_PS1=1`. Its dated arm keeps expert-panel
comparators that ClinVar dates before the record's approval, which
lets in a comparator the same panel curated days before, in the same
batch (see below), so its held-out figure is not leak-free. It is not
pinned by the golden test.

The PVS1 transcript check moves 2 dev records (UBE3A; dev 0.5909 to
0.5912 against the same store loaded from the unchecked file).

The target was 0.80; it is not met. Expert B/LB records at 6 points or
more, held-out: 1 with CSpec, 2 generic (target 0). PM2 and BS1 never
fire together on either split.

The opt-in departures of [ACMG.md](ACMG.md#opt-in-departures), measured
on dev only (truth aac5c4c1ddb6, ERepo n 3,620, CSpec arm, open-only
store, leak-free flags), ERepo 3-class agreement. Set the variable in the
environment of `scripts/acmg_benchmark_store.sh run-cspec`, which passes
it on to `benchmark-acmg run`:

| Run | Dev 3-class |
|---|---|
| defaults | 0.5376 |
| `VCFCLICK_ACMG_SPLICE_LOCATION_ONLY=1` | 0.5633 |
| `VCFCLICK_ACMG_LB_TWO_SUPPORTING=1` | 0.5431 |
| both | 0.5602 |

The run with defaults writes the same `predictions.json` and
`criteria.tsv` byte for byte as before the options existed. The location
route moves BP7 from 0 to 197 true positives (37 false, recall 0.864)
and BP4 from 203 to 413 (precision 0.583 to 0.711). The LB rule alone
moves 99 records at -1 from LB to VUS: 58 are VUS by the truth, 38 LB
or B, net +20. On top of the location route it moves 164: 70 VUS, 81 LB
or B, net -11.

Per expert panel, held-out, every panel with at least 30 held-out
variants (42). Four drop; each drop blocks a merge until it is resolved:

| VCEP | n | CSpec | generic | delta |
|---|---:|---:|---:|---:|
| Myeloid Malignancy VCEP | 1680 | 0.6488 | 0.5482 | +0.1006 |
| Phenylketonuria VCEP | 826 | 0.4479 | 0.4334 | +0.0145 |
| Monogenic Diabetes VCEP | 751 | 0.4567 | 0.3728 | +0.0839 |
| Severe Combined Immunodeficiency Disease VCEP | 491 | 0.6558 | 0.5316 | +0.1242 |
| Lysosomal Diseases VCEP | 414 | 0.6039 | 0.5725 | +0.0314 |
| Glaucoma VCEP | 409 | 0.6626 | 0.6333 | +0.0293 |
| Platelet Disorders VCEP | 409 | 0.5501 | 0.5281 | +0.0220 |
| RASopathy VCEP | 383 | 0.5117 | 0.3838 | +0.1279 |
| Cerebral Creatine Deficiency Syndromes VCEP | 368 | 0.6060 | 0.5163 | +0.0897 |
| Malignant Hyperthermia Susceptibility VCEP | 341 | 0.6598 | 0.6598 | +0.0000 |
| Rett and Angelman-like Disorders VCEP | 333 | 0.6306 | 0.3904 | +0.2402 |
| CDH1 VCEP | 329 | 0.5836 | 0.6261 | -0.0426 **drop** |
| Limb Girdle Muscular Dystrophy VCEP | 324 | 0.5062 | 0.4691 | +0.0370 |
| ACADVL VCEP | 304 | 0.6546 | 0.6217 | +0.0329 |
| PTEN VCEP | 235 | 0.4809 | 0.5277 | -0.0468 **drop** |
| Mitochondrial Diseases VCEP | 230 | 0.5783 | 0.5739 | +0.0043 |
| Cardiomyopathy VCEP | 211 | 0.6540 | 0.4929 | +0.1611 |
| Hereditary Breast, Ovarian and Pancreatic Cancer VCEP | 209 | 0.6220 | 0.6077 | +0.0144 |
| ABCA4 VCEP | 197 | 0.5025 | 0.4924 | +0.0102 |
| Hearing Loss VCEP | 193 | 0.4456 | 0.4093 | +0.0363 |
| TP53 VCEP | 189 | 0.4603 | 0.4921 | -0.0317 **drop** |
| Coagulation Factor Deficiency VCEP | 181 | 0.3536 | 0.3149 | +0.0387 |
| X-linked Inherited Retinal Disease VCEP | 178 | 0.5281 | 0.4270 | +0.1011 |
| InSiGHT Hereditary Colorectal Cancer/Polyposis VCEP | 138 | 0.5000 | 0.4493 | +0.0507 |
| Leber Congenital Amaurosis/early onset Retinal Dystrophy VCEP | 137 | 0.6788 | 0.5839 | +0.0949 |
| FBN1 VCEP | 114 | 0.2895 | 0.4912 | -0.2018 **drop** |
| Congenital Myopathies VCEP | 110 | 0.4727 | 0.3909 | +0.0818 |
| Urea Cycle Disorders VCEP | 110 | 0.7000 | 0.6818 | +0.0182 |
| ENIGMA BRCA1 and BRCA2 VCEP | 109 | 0.3119 | 0.2752 | +0.0367 |
| Thrombosis VCEP | 105 | 0.5619 | 0.4952 | +0.0667 |
| Antibody Deficiencies VCEP | 102 | 0.5294 | 0.4804 | +0.0490 |
| Galactosemia VCEP | 82 | 0.5122 | 0.5122 | +0.0000 |
| Leukodystrophy and Leukoencephalopathy VCEP | 80 | 0.7625 | 0.4250 | +0.3375 |
| Hereditary Hemorrhagic Telangiectasia VCEP | 74 | 0.5270 | 0.4865 | +0.0405 |
| Ocular Anterior Segment Disorder VCEP | 63 | 0.5238 | 0.3968 | +0.1270 |
| Epilepsy Sodium Channel VCEP | 52 | 0.3654 | 0.2308 | +0.1346 |
| Brain Malformations VCEP | 43 | 0.4186 | 0.2791 | +0.1395 |
| Hemoglobinopathy VCEP | 43 | 0.5349 | 0.4884 | +0.0465 |
| Peroxisomal Disorders VCEP | 42 | 0.5000 | 0.3333 | +0.1667 |
| VHL VCEP | 39 | 0.6410 | 0.4359 | +0.2051 |
| Potassium Channel Arrhythmia VCEP | 37 | 0.5946 | 0.5946 | +0.0000 |
| Neurofibromatosis and Schwannomatosis VCEP | 34 | 0.4706 | 0.3824 | +0.0882 |

What the drops were on truth 7ec24a0f7d61 (from its saved predictions;
not re-read on aac5c4c1ddb6, where CDH1, PTEN, TP53 and FBN1 drop again
and KCNQ1 no longer does):

- FBN1 (24 broken, 1 fixed), PTEN (41 / 30), TP53 (13 / 7), KCNQ1 (2 /
  1): the specification lists PP3 at Supporting (TP53: up to Moderate),
  so AlphaMissense's calibrated PP3_Strong drops to Supporting; FBN1,
  PTEN and KCNQ1 list PM5 only at Moderate, so a Likely pathogenic
  comparator's PM5_Supporting becomes `not_met`. The P/LP records then
  fall to VUS.
- CDH1 (21 / 18): the spec applies BP4 to splicing only, so the missense
  BP4 goes; its PM2 cut-off (1 in 100,000) removes PM2 from LB records.

These follow the specifications as written. Specifications written before
Pejaver 2022 list PP3 at Supporting only, with REVEL cut-offs; with no
REVEL in an open-only run their bands never apply, and the cap is all
that remains. How a met strength below every listed one should be
treated (`not_met`, or raised to the lowest listed) is open.

#### Dated expert-panel comparators and splice-site PS1

A change of the leak-free protocol for PS1 / PM5, approved by the user.
The `=1` exclusion drops every ClinVar expert-panel comparator, including
curations the ERepo curators could have read when they approved the
record. `VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=dated` keeps an
expert-panel comparator whose ClinVar `last_evaluated` is before the
truth record's approval date and drops it otherwise (same date, later,
or no `last_evaluated`). The scored variant's own ClinVar row is never a
comparator. `benchmark-acmg run` passes each record's approval date to
the classifier as metadata (`ClassifierInput.as_of`, never written to
`records.json`); a ClinVar truth record has none and keeps the plain
exclusion. The run's `settings.protein_expert_panel_as_of` says
`approval_date`. `VCFCLICK_ACMG_SPLICE_PS1=1` adds the opt-in
splice-site PS1_Supporting ([ACMG.md](ACMG.md#protein-criteria);
`settings.splice_ps1`). `run-cspec TRUTH_DIR WORK SPLIT GFF3 FASTA cspec
dated` runs the dated arm; without the seventh argument `run-cspec` runs
the documented `=1` arm, unchanged.

Dev only, truth aac5c4c1ddb6, open-only CSpec store, `run-cspec` on
2026-12-24. Held-out was not run.

| Dev ERepo (n 3,620) | 3-class agreement | PS1 TP / FP | PM5 TP / FP |
|---|---|---|---|
| `=1` (documented arm) | 0.5376 | 0 / 2 | 18 / 18 |
| `=1`, splice-site PS1 | 0.5384 | 2 / 2 | 18 / 18 |
| `=dated` | 0.5412 | 4 / 2 | 134 / 41 |
| `=dated`, splice-site PS1 | 0.5442 | 14 / 5 | 134 / 41 |

The `=1` run's predictions are byte-identical to the run before this
change. The dated gate moves 13 ERepo records into the right 3-class bin
and none out. The splice-site PS1 fires on 38 dev records (21 ERepo, 17
ClinVar), all at intron offsets 1 to 5. On the 21 ERepo records ERepo
writes PS1 met on 10, not met on 3 and no PS1 on 8; 11 move from VUS to
P/LP (right), 5 were P/LP already, 5 stay VUS. Under `=1` the leak check
drops most of its comparators (0.5384).

The dated arm is not leak-free at the granularity of one curation batch.
The gate compares ClinVar's current `last_evaluated` with the approval
date, so a comparator the same VCEP curated days before the scored
record, in the same batch, stays a comparator. Read the dated figures
beside the `=1` arm: 0.5376 against 0.5412, a gain of 0.0036, of which
part may come from such batches.

The splice-site PS1 and PVS1 meet on the same records. Each of the 11
ERepo records it moves from VUS to P/LP has PVS1 met, so PS1_Supporting
adds 1 point to PVS1's evidence of the same splice defect. On those 11
ERepo writes PS1 met on 7 (each with PVS1 met), not met on 2 and no PS1
on 2. Skipping the splice-site PS1 where PVS1 is met removes the whole
gain: 0.5412, scored on the `dated`-plus-splice predictions with the 47
PVS1-met records that the splice PS1 changes put back to their `dated`
predictions (substituted predictions, no engine run).

PVS1 strengths from the specifications (docs/ACMG.md#clingen-vcep-specifications-cspec),
dev only, CSpec arm, the same open-only store with the 152 `pvs1_strength`
rows loaded (151 since the transcript check above) (`annotations load-cspec --dir SNAPSHOT` again), leak-free
flags on: ERepo 3-class agreement 0.5376 to 0.5812 (2,104 of 3,620; 159
records move into agreement, 1 out). RPGR's ORF15 (NF3 and SS3 / SS7 to
full PVS1) gives 122 of them, HNF1A 17, RPE65 6, IDUA 5, CDKL5 4, FOXN1
2, CEP290 2, ITGB3 1. Three are the generic fix of an insertion at an
exon edge, read in the exon (CEP290, IDUA, ITGB3); the chrM genes' only
transcript changes PVS1 records but no class. The one record lost is an
HNF1A start-exon splice variant the expert panel left a VUS. Reading the
RPGR rule as NF3 to NF6 (every ORF15 truncation) gives 0.5840: 10 more
RPGR records at NF4 (LoF frequent in the exon). The spec's text ties
full PVS1 to disrupting glutamylation and gives no ORF15 boundary, so
that reading is left out. The CDKL5 read-through and PIK3R1 exon 1-7
rules move no dev record. The pinned figures above include these
rules.

#### Case-evidence oracle (ORACLE, an upper bound)

The figures in this section are an ORACLE arm. They read the truth labels
and are never a result. They show what the engine's points and combining
give when the case evidence is perfect.

A real case gets PP4, PM3, PS4, PS3, PP1, PS2, PM6, BS4, BS3, BP2 and BP5
from its pedigree, phase, phenotype and the literature. A benchmark
record has none of these, so the engine leaves them `not_evaluable`.
`benchmark-acmg run --classifier vcfclick-acmg --case-evidence-oracle`
gives each ERepo record its curated met criteria of that set as user
evidence (benchmark/acmg_case_oracle.py):

- Each criterion is one evidence-file row at the curated strength. A
  criterion ERepo writes without a strength gets its 2015 default (PS
  Strong, PM Moderate, PP and BP Supporting, BS Strong).
- The rows pass the validation `--evidence-file` runs
  (`cli/acmg_user_evidence.evidence_rows`). They then go through the same
  rules and `merge_asserted` ([ACMG.md](ACMG.md#user-asserted-evidence-ps3-bs3-ps4-pp4)),
  the CSpec adjustments and the caps.
- The rows cite no PMID, because the truth set keeps none. `assessor`
  names the expert panel, `date` the approval date and `note` the record
  id (the truth set's build date for an undated record). A PP4 row's
  `phenotype_assessment` is `erepo:<record id>`.
- The evidence is per record (`ClassifierInput.case_evidence`), so two
  records of one variant keep their own criteria. The truth set has 11
  variants whose records differ in these criteria.
- A curated Stand-alone BP5 (1 dev record) has no evidence-file form. It
  is counted in `case_evidence.oracle.json` under `unsupplied`.
- Criteria vcfclick computes from the store are untouched. Dev ERepo
  records show 0 state differences against the default run.

`records.json` (each record), `predictions.json` (`settings.case_evidence`)
and `report.json` (`case_evidence`) say `oracle (curated truth)`. The
console prints an `ORACLE:` line and `ORACLE classification agreement`,
and `benchmark-acmg score` prints the same from the predictions. Without
the flag every output is unchanged: the dev default run's four files are
byte-identical to origin/main's on the same store (`predictions.json`
sha256 `a5311900335a52df...`). `run-cspec TRUTH_DIR WORK SPLIT GFF3 FASTA
cspec 1 oracle` runs the arm into `WORK/runs/SPLIT_cspec_oracle`.

Truth aac5c4c1ddb6, open-only CSpec store with `annotations load-cspec`
reloaded from the 2026-12-17 snapshot (131 specifications, 841 reviewed
thresholds), `run-cspec ... cspec` on 2026-12-25, leak-free flags on.
Developed on dev; held-out was run once with the arm, as a label check.
The default rows are this store's own: its predictions are byte-identical
to code ffa078e's (the PVS1 transcript check that followed moves 2 dev
UBE3A records: dev default 0.5912). The dev 0.5812 above was read on an earlier store, before
the cspec reload, so the two defaults differ.

| ERepo | 3-class | 5-class |
|---|---|---|
| Dev default (n 3,620) | 0.5909 | 0.4050 |
| Dev ORACLE | 0.8213 | 0.7392 |
| Held-out default (n 10,703) | 0.5621 | 0.4176 |
| Held-out ORACLE | 0.7943 | 0.7014 |

3-class groups P and LP, and LB and B. The analysis greedy oracle had put
dev near 0.77. It replaced five codes (PP4, PM3, PS4, PS3, PP1) on an
older 0.5376 baseline, outside CSpec and the caps. The arm supplies all
eleven on a 0.5909 baseline, so 0.8213 sits above it and the user-evidence
path loses no evidence.

Dev rows supplied: 4,363 on 2,283 records (PP4 1,516, PM3 712, PS4 668,
PP1 615, PS3 490, PS2 99, PM6 82, BP5 77, BS3 65, BP2 30, BS4 9). 4,335
reach the prediction at the curated strength. The other 28 are CSpec
policy: the specification's structured fields do not list the curated
strength, or do not use the criterion.

- 11 are lowered to the strongest listed strength below the curated one:
  CDKL5 PP4 Moderate to Supporting (4), MAP2K1 PS3 (2) and PM6, ETHE1
  PM3 (2) and PP1, VWF PP1.
- 12 are dropped because no listed strength is at or below the curated
  one: ITGB3 PS3 Supporting (8; GN011 lists Strong and Moderate), ETHE1
  PM3 Supporting (3; GN014 lists Moderate), BRCA2 PS3 Supporting (1;
  GN097 lists Strong).
- 5 are dropped because the specification does not use the criterion:
  PM6 for DICER1 and BMPR2, BP2 for IDUA, BP5 for MYO15A and CHM.

These 28 are left to the specification; correcting them would bypass
CSpec. No cap touches a case-level criterion.

Held-out: 11,212 rows on 5,997 records, none unsupplied; 11,059 reach the
prediction at the curated strength. The other 153 are the same CSpec
policy: 104 lowered, 31 dropped for want of a listed strength, 18 not
used by the specification. Of the 104 lowered, 75 are PS3 Strong to
Moderate. 0 rows are lost by the evidence path and 0 computed
criteria change state. The arm adds 0.2304 (dev) and 0.2322
(held-out) to the 3-class agreement, so dev and held-out agree.
