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
