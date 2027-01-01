# Tertiary Variant Analysis Quickstart

**Research preview, not for clinical use.** Every shortlist, ACMG
classification, secondary-findings screen, and report produced by vcfclick
is intended for exploratory research workflows, not clinical reporting.

This guide walks through the complete rare-disease SNV/indel workflow —
from a raw VCF (+ optional PED and HPO terms) to a ranked shortlist,
ACMG/AMP evidence, ACMG SF v3.2 secondary findings, saved case log, and
HTML/Markdown report — in **two commands** (plus optional curation and
comparison).

---

## 1. Bootstrap the Annotation Store (Once)

`vcfclick annotations setup` loads the open-licence reference sources in
dependency order (MANE Select transcripts before ClinVar; HPO ontology and
disease terms before `build-disease-ic`).

Inspect the plan first without downloading anything:

```bash
vcfclick annotations setup --profile tertiary --dry-run
```

Run the open-source bootstrap (auto-downloads GENCODE genes & transcripts,
ClinVar, ClinGen dosage & validity, GenCC, Orphanet Science, MONDO
crosswalk, and ClinGen CSpec rules):

```bash
vcfclick annotations setup --profile tertiary
```

Add `--profile full` to also load AlphaMissense (CC BY 4.0, pinned sha256;
use `--regions panel.bed` or `--genes genes.txt` to load a slice).

### Adding local reference files (HPO, HGNC, gnomAD, constraint)

Drop downloaded files (`hp.obo`, `phenotype_to_genes.txt`, `phenotype.hpoa`,
`genes_to_disease.txt`, `hgnc_complete_set.txt`,
`gnomad.v4.1.constraint_metrics.tsv`) into one directory and point
`--from-dir` at it — `setup` auto-discovers standard filenames and builds
`disease_ic` automatically:

```bash
vcfclick annotations setup --profile tertiary --from-dir ~/ref/annotations
```

Add gnomAD sites VCFs with `--gnomad` (repeatable) or later via
`vcfclick annotations load-gnomad`. Check everything currently loaded and
its licences with:

```bash
vcfclick annotations sources
```

See [SOURCES.md](SOURCES.md) and [PREDICTORS.md](PREDICTORS.md) for licence
rules and restricted predictor handling (`REVEL`, `CADD`, `SpliceAI`).

---

## 2. Run One-Command Case Analysis (`vcfclick analyze`)

### Trio (or duo) with HPO terms and ACMG SF v3.2 secondary findings

```bash
vcfclick analyze trio.vcf.gz \
  --proband CHILD \
  --ped trio.ped \
  --hpo HP:0001250,HP:0001263 \
  --secondary-findings \
  --fasta GRCh38.fa \
  --report-out child_report.html
```

What `analyze` automates (preview any time with `--dry-run`):
1. Creates a named database (`db create`, derived from the VCF filename or `--db`).
2. Ingests the VCF (`db ingest`), automatically enabling `--keep-reference`
   when `--ped` is given so de novo and mosaic models can prove parental `0/0`
   calls. Pass `--csq-gff gencode.v45.annotation.gff3.gz --fasta GRCh38.fa` if
   your VCF is not already VEP/SnpEff/BCSQ-annotated, and `--split-multiallelic`
   if multi-allelic sites are not yet decomposed.
3. Loads the pedigree (`db ped`).
4. Runs `db rank` + `db evidence --acmg` + optional ACMG SF v3.2 screen and
   saves the case (`db case create`).
5. Writes a self-contained report (`md`, `html`, or `json`, inferred from
   `--report-out`).

### Singleton (no PED)

Omit `--ped` — `analyze` runs singleton models (`het`, `hom`,
`comphet_unphased`, and `comphet_phased` when read-backed phase is present):

```bash
vcfclick analyze proband.vcf.gz \
  --proband PROBAND1 \
  --hpo HP:0001250,HP:0000252 \
  --secondary-findings \
  --report-out proband1.md
```

### GRCh37 (hg19 / b37) VCF

Add `--liftover-chain` alongside `--fasta` to lift offline before ingest
([LIFTOVER.md](LIFTOVER.md)):

```bash
vcfclick analyze hg19_trio.vcf.gz \
  --proband CHILD --ped trio.ped \
  --liftover-chain hg19ToHg38.over.chain.gz \
  --fasta GRCh38.fa \
  --hpo HP:0001250 \
  --report-out child_grch38.html
```

### Carrier screening (`--mode carrier`)

Re-use the already-ingested database to screen heterozygous rare ClinVar
P/LP, ACMG P/LP, or non-benign LoF variants in focused recessive / X-linked
genes (`AR`, `SD`, `XLR`, `XL`), independent of phenotype:

```bash
vcfclick analyze trio.vcf.gz \
  --db trio --reuse-db \
  --proband CHILD --case child_carrier \
  --mode carrier \
  --report-out child_carrier.md
```

---

## 3. Curate, Reanalyze, and Explore

Record curator tags, class overrides, and notes in the append-only,
hash-chained log ([CASE.md](CASE.md)):

```bash
vcfclick db case tag trio CHILD chr7:117559590:AT:A \
  --tag reported --class P --curator ana --note "Confirmed on Sanger"

vcfclick db case report trio CHILD --format html -o child_final.html
vcfclick db case finalize trio CHILD --curator ana
```

When a newer ClinVar, CSpec, or gene-disease release arrives, diff what
changed and trace every shift to the annotation release that moved it:

```bash
vcfclick db case reanalyze trio CHILD --save
```

Explore interactively in your browser or terminal:

```bash
vcfclick web trio    # local browser UI (SQL, NL->SQL, trio, rank, evidence, compare)
vcfclick tui --db trio
```

---

## 4. Multi-Sample Comparison & Head-to-Head Benchmarking

- **Compare 2–32 labelled samples** without a proband (affected/unaffected
  groups, gene-level burden, ClinVar P/LP rescue, `--clinvar-exclude`, and
  `--view phenotype --hpo-method ic|resnik|disease`): see
  [COMPARE.md](COMPARE.md).
- **Benchmark `db rank` against Emedgene exports** on your own solved cases
  offline (no network, no patient data printed to stdout): see
  [BENCHMARK.md](BENCHMARK.md#head-to-head-with-emedgene).

---

## 5. Scope & Honest Limits

- **In scope:** germline SNVs and indels (trio, duo, singleton, extended
  pedigrees, mosaic / chrX mosaic, read-backed & statistical compound-het
  phase, ACMG/AMP criteria with ClinGen CSpec, disease-level HPO ranking,
  carrier screening, ACMG SF v3.2 secondary findings, case reanalysis).
- **Out of scope:** CNVs, SVs, STR/repeat expansions, mtDNA heteroplasmy,
  ROH, paralog/PGx calling, microarrays, FASTQ/BAM alignment or IGV views,
  free-text EHR→HPO extraction, and hosted multi-tenant LIMS/SaaS services.
- **Open-data vs licensed sources:** splice criteria (`PP3`/`BP4`/`BP7`
  splice) remain `not_evaluable` until you load your own SpliceAI file;
  PS3/BS3 functional studies and external PS4 case counts come from your
  `--evidence-file` or `--acmg-ps4-case-store` ([ACMG.md](ACMG.md)).
