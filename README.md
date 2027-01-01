# vcfclick

[![test](https://github.com/nuin/vcfclick/actions/workflows/test.yml/badge.svg)](https://github.com/nuin/vcfclick/actions/workflows/test.yml)
[![PyPI](https://img.shields.io/pypi/v/vcfclick.svg)](https://pypi.org/project/vcfclick/)
[![PyPI downloads](https://img.shields.io/pypi/dm/vcfclick.svg)](https://pypistats.org/packages/vcfclick)
[![GitHub stars](https://img.shields.io/github/stars/nuin/vcfclick.svg?style=flat)](https://github.com/nuin/vcfclick/stargazers)
[![live demo](https://img.shields.io/badge/demo-try%20in%20browser-b45309)](https://nuin.github.io/vcfclick-demo/)

vcfclick turns VCF cohorts into local, queryable SQL databases and provides
an open-source, auditable tertiary analysis workbench (SNV/indel, CNV/SV,
STR, ROH/UPD, mtDNA, and CPIC PGx) for research labs and bioinformatics
teams.

- **One-command tertiary workflow (`vcfclick analyze`):** ingest a VCF (+
  optional PED, GRCh37→GRCh38 liftover, and `bcftools csq` annotation), rank
  candidates, evaluate ACMG/AMP criteria, screen ACMG SF v3.2 secondary
  findings, optionally bundle extended screens (`--extended-screens`: ROH,
  trio UPD, mtDNA, PGx, CNV/SV, STR), save a case, and export an
  HTML/Markdown/JSON report.
- **Ranked shortlists & phenotype intake (`db rank`, `annotations extract-hpo`):**
  `focused`, `discovery`, and `carrier` modes combining disease-level HPO
  likelihood ratios, MOI fit, variant priors, segregation, read-backed/
  statistical phasing, parentage, and ACMG points — with per-edge provenance
  evidence graphs, offline negation-aware clinical notes → HPO extraction,
  and opt-in ACMG SF v3.2 secondary-findings screening (`--secondary-findings`).
- **ACMG/AMP criteria (`db evidence --acmg`):** Tavtigian 2020 points and
  Richards 2015 table, Abou Tayoun 2018 PVS1 tree, 43 ClinGen VCEP
  specifications (`annotations load-cspec`), population/family/protein/
  predictor/PP4/case-store PS4/user-evidence rules, benchmarked against
  ClinGen ERepo (`benchmark-acmg`).
- **Broad genomic screens:** CNV/SV with ClinGen HI/TS dosage overlap
  (`db sv`), repeat expansions from ExpansionHunter/GangSTR/TRGT VCFs
  (`db str`), autosomal ROH & trio UPD (`db roh`, `db upd`), mitochondrial
  heteroplasmy & maternal transmission (`db mito`), and curated GRCh38 CPIC
  Level A pharmacogenomics (`db pgx`).
- **Trio, family & multi-sample analysis:** `db trio` (de novo, mosaic +
  chrX mosaic, recessive, dominant, X-linked, compound het with read-backed
  phasing, lineage, filter presets), `db segregate`, `db compare` (2–32
  labelled samples with `--clinvar-exclude` and `--hpo-method
  ic|resnik|disease`), and `db case` (append-only hash-chained curator log,
  reanalysis diffs, reports, optional local-LLM cited summaries).
- **SQL, QC & population genetics:** query variants, genotypes, and
  consequences with SQL on embedded chDB (ClickHouse) or DuckDB; sample QC
  (`db qc`), KING relatedness (`db relatedness`), population genetics
  (`db popgen`, PCA), GATK3-style `combine` (`set=` provenance), and
  concordance / head-to-head benchmarking (`benchmark`, `benchmark-emedgene`).
- **Interfaces:** terminal UI (`vcfclick tui`), interactive local browser
  workbench (`vcfclick web` with SVG Evidence Graph, clickable ACMG matrix,
  pedigree SVG, HPO autocomplete, reanalysis diff viewer, opt-in `--curate`
  CSRF-protected curation, and opt-in `--bam-dir` IGV-style SVG pileup
  tracks), portable Parquet bundles (`db push`/`pull`), and a read-only
  stdio MCP server.

Status: **research preview**. vcfclick is intended for exploratory
research workflows, not clinical reporting.

## Try It First

**[Try the live browser demo](https://nuin.github.io/vcfclick-demo/)** —
DuckDB-Wasm over a public 1000 Genomes Parquet cohort, no install required.

**[Run the demo notebook in Colab](https://colab.research.google.com/github/nuin/vcfclick/blob/main/examples/vcfclick-demo.ipynb)**
([`examples/vcfclick-demo.ipynb`](examples/vcfclick-demo.ipynb)) — installs
vcfclick, downloads its own VCFs, and runs ingest → SQL, GIAB-validated trio
de novo, compound-het + gnomAD rarity filtering, sample QC, and `combine`.

## Install

Install as a standalone CLI using [`uv`](https://docs.astral.sh/uv/)
(recommended) or [`pipx`](https://pipx.pypa.io/):

```bash
uv tool install vcfclick            # or: pipx install vcfclick
uv tool install "vcfclick[tui]"     # optional terminal UI: vcfclick tui
uv tool install "vcfclick[web]"     # optional local browser UI: vcfclick web <db>
```

From a source checkout:

```bash
git clone https://github.com/nuin/vcfclick.git
cd vcfclick
uv sync --extra tui --extra web --extra benchmark --group dev
uv run vcfclick --help
```

### Platform notes

Prebuilt wheels (`cyvcf2`, `chdb`, `duckdb`, `pyarrow`) cover macOS arm64
and Linux x86_64. If building `cyvcf2` from source, install `htslib`
development headers first. `bgzip`, `tabix`, and `bcftools` are used by
`--csq-gff`, `merge`, and `liftover`.

## Quick Start

### Path A: 30-second SQL & TUI demo

```bash
vcfclick db pull demo \
  https://github.com/nuin/vcfclick/releases/download/v0.1.0/1000g-brca1-demo.tar.gz

vcfclick db query demo \
  "SELECT count(DISTINCT (ingest_id, sample_id)) AS samples
   FROM genotypes
   WHERE chrom = 'chr17' AND pos BETWEEN 43044295 AND 43170245"

vcfclick tui --db demo
```

### Path B: Rare-disease tertiary analysis (VCF → shortlist, ACMG & report)

```bash
# 1. Bootstrap the open-source annotation store once (inspect first with --dry-run)
vcfclick annotations setup --profile tertiary

# 2. Ingest, rank, evaluate ACMG + ACMG SF v3.2 secondary findings, and write report
vcfclick analyze trio.vcf.gz \
  --proband CHILD --ped trio.ped \
  --hpo HP:0001250,HP:0001263 \
  --secondary-findings \
  --report-out child_report.html
```

See [Tertiary Variant Analysis Quickstart](docs/WORKFLOW_TERTIARY.md) for
singletons, GRCh37 liftover, carrier mode, curator tagging, and reanalysis.

## Documentation

### Start here
- [Getting started](docs/GETTING_STARTED.md) — install, 30-second SQL demo, and first tertiary analysis.
- [Tertiary analysis quickstart](docs/WORKFLOW_TERTIARY.md) — end-to-end guide: `annotations setup`, `vcfclick analyze`, curation, reanalysis, and scope.
- [User guide](docs/USER_GUIDE.md) — create databases, ingest VCFs, query, inspect, export, bundle, and restore.
- [CLI reference](docs/CLI.md) — every command, example, and option list.
- [FAQ](docs/FAQ.md) — install, memory, query, backend, and interpretation questions.

### Tertiary & family analysis
- [Ranked shortlist & secondary findings](docs/RANK.md) — `db rank` (`focused`, `discovery`, `carrier`), evidence graphs, and ACMG SF v3.2 `--secondary-findings`.
- [ACMG/AMP criteria](docs/ACMG.md) — `db evidence --acmg`, Tavtigian points, PVS1 tree, ClinGen CSpec, PP4 phenotype, PS4 case store, and user evidence.
- [Evidence records](docs/EVIDENCE.md) — `db evidence`: per-candidate inputs with source, release, and licence.
- [Case records & reanalysis](docs/CASE.md) — `db case create|tag|reanalyze|report|finalize`, hash-chained log, and template/cited reports.
- [Trio & family analysis](docs/TRIO.md) — `db trio` (de novo, mosaic, chrX mosaic, recessive, dominant, X-linked, comphet, lineage).
- [Read-backed & statistical phasing](docs/PHASE.md) — `--phasing`, compound-het trans/cis verdicts, chrX phasing, and PM3 integration.
- [Multi-sample comparison](docs/COMPARE.md) — `db compare` (2–32 samples, variant/gene/flagged/phenotype views, `--clinvar-exclude`, `--hpo-method`).
- [Filter presets](docs/PRESETS.md) — named shareable presets, `--funnel`, `--near-miss`, `preset diff`, and effective-gate reports.
- [Phenotype similarity](docs/PHENOTYPE.md) — HPO IC, Resnik, LIRICAL-style disease LR, `hpo-check`, and `hpo-diseases`.
- [Consequence annotation](docs/CONSEQUENCES.md) — `--csq-gff` (`bcftools csq`), VEP/SnpEff/BCSQ ingest, and `consequences` table.
- [In silico predictors](docs/PREDICTORS.md) — AlphaMissense, REVEL, BayesDel, CADD, SpliceAI loading, calibration, and licence rules.
- [Literature cache & cited summaries](docs/LITERATURE.md) — `annotations fetch-literature` (PubTator3/LitVar2) and verified local-LLM `--summary`.
- [Annotation sources & licences](docs/SOURCES.md) — `annotations setup`, `annotations sources`, and redistribution rules.
- [GRCh37→GRCh38 liftover](docs/LIFTOVER.md) — offline `vcfclick liftover` with a UCSC chain file.

### Cohort queries, QC, popgen & VCF tools
- [Schema reference](docs/SCHEMA.md) — table definitions, sparse genotype rules, and SQL query patterns.
- [Sample QC](docs/QC.md) — `db qc` het/hom, Ti/Tv, call rate, and chrX sex check.
- [Population genetics](docs/POPGEN.md) — `db panel`, `db popgen` (θ, π, Tajima's D, Fay & Wu's H, SFS, Hudson F_ST), and PCA.
- [Combining call sets](docs/COMBINE.md) — `combine` multiple callers with `set=` provenance (GATK3 `CombineVariants`).
- [Bundles](docs/BUNDLES.md) — `db push`/`pull` portable Parquet tarballs and restricted-key stripping.
- [Backends](docs/BACKENDS.md) — chDB vs DuckDB, install paths, conda, and moving data between backends.

### Benchmarks, validation & interfaces
- [Benchmarking](docs/BENCHMARK.md) — VCF concordance (`benchmark`), `benchmark-acmg`, `benchmark-rank`, and head-to-head `benchmark-emedgene`.
- [Trio validation](docs/VALIDATION.md) — GIAB HG002 trio validation and `bcftools +mendelian2` cross-check.
- [Terminal UI](docs/TUI.md) — Textual TUI (`vcfclick tui`).
- [Web UI](docs/WEB.md) — local FastAPI browser interface (`vcfclick web`).
- [MCP server](docs/MCP.md) — stdio MCP setup for visible LLM-generated SQL and read-only analysis tools.
- [Interfaces](docs/API.md) — stable CLI JSON contracts and public Python helpers.

### Project & contributor docs
- [Examples](examples/README.md) — worked BRCA1 natural-language SQL session.
- [Ingest benchmarks](bench/BENCHMARK.md) — ingest performance measurements.
- [Contributing](CONTRIBUTING.md) — development setup, tests, releases.
- [Citation](docs/CITATION.md) — DOI and BibTeX.
- [License rationale](LICENSING.md) — Apache 2.0 and what it means.

## Core Concepts

### One Database Per Cohort Or Project

Named databases live under `~/.vcfclick/dbs/<name>/` (override with
`VCFCLICK_HOME`). Cohort data lives in your selected backend (`chdb` default
when installed, or `duckdb` via `VCFCLICK_BACKEND=duckdb`). Reference
annotations live in one shared embedded DuckDB store (`annotations sources`).

| Table | Meaning |
|---|---|
| `variants` | one row per `(ingest_id, chrom, pos, ref, alt)` |
| `genotypes` | **sparse** non-reference sample calls only (no `0/0` unless `--keep-reference`) |
| `samples` | one row per `(ingest_id, sample_id)` |
| `ingestions` | one row per uploaded VCF or imported dump |
| `missing_genotypes` | one row per fully missing (`./.`) sample call |
| `consequences` | parsed VEP CSQ / SnpEff ANN / bcftools BCSQ annotations |
| `pedigree`, `populations` | family relationships and population panel labels |

See [schema query patterns](docs/SCHEMA.md#common-query-patterns) before
writing hand-written AF or hom-ref SQL queries.

## Current Limits

- Multi-allelic sites require `--split-multiallelic` at ingest or prior
  `bcftools norm -m - input.vcf.gz`.
- Pedigrees are loaded explicitly (`db ped` or `analyze --ped`); vcfclick
  does not infer pedigrees from the VCF.
- Trio de novo / mosaic calling needs `db ingest --keep-reference` (handled
  automatically by `vcfclick analyze --ped`).
- `db popgen` analyses one ingestion at a time (diploid autosomes;
  `--include-sex-chroms` adds chrX/chrY by declared sex).
- ACMG/AMP classification, ranked shortlists, and ACMG SF v3.2 screening are
  research-preview aids, not clinical calls.
- Structural variants, CNVs, repeat expansions, and mtDNA heteroplasmy are
  out of scope (SNVs and indels only).
- The MCP server runs over stdio only ([MCP](docs/MCP.md)).

## License

Apache License 2.0. See [LICENSE](LICENSE) and [LICENSING.md](LICENSING.md).
