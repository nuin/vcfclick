# vcfclick

[![test](https://github.com/nuin/vcfclick/actions/workflows/test.yml/badge.svg)](https://github.com/nuin/vcfclick/actions/workflows/test.yml)
[![PyPI](https://img.shields.io/pypi/v/vcfclick.svg)](https://pypi.org/project/vcfclick/)
[![PyPI downloads](https://img.shields.io/pypi/dm/vcfclick.svg)](https://pypistats.org/packages/vcfclick)
[![GitHub stars](https://img.shields.io/github/stars/nuin/vcfclick.svg?style=flat)](https://github.com/nuin/vcfclick/stargazers)
[![live demo](https://img.shields.io/badge/demo-try%20in%20browser-b45309)](https://nuin.github.io/vcfclick-demo/)

vcfclick turns VCF cohorts into local, queryable SQL databases for research
labs and bioinformatics teams.

- Ingest joint VCFs or batches of per-sample VCFs.
- Query variants, genotypes, samples, and ingestions with SQL.
- Run trio / family analysis (de-novo, recessive, dominant,
  compound-het) over a loaded pedigree, with gnomAD population-AF rarity
  filtering — validated against the GIAB benchmark trio.
- Check per-sample quality with `db qc` (het/hom, Ti/Tv, call rate, chrX sex check).
- Compute population-genetics statistics per population with
  `db popgen` — θ_W, π, Tajima's D, Fay & Wu's H, heterozygosity, the
  site-frequency spectrum (projected for missing data) and Hudson F_ST,
  genome-wide or in sliding windows — after loading a population panel
  (1000 Genomes format) with `db panel`.
- Combine multiple callers' call sets with `set=` provenance — the
  GATK3 `CombineVariants` that GATK4 removed.
- Explore cohorts in an optional terminal UI, or a local browser UI
  (SQL, natural-language→SQL, trio, combine).
- Share databases as portable Parquet bundles.
- Use MCP to let an LLM write visible, auditable SQL.

Status: **research preview**. vcfclick is intended for exploratory
research workflows, not clinical reporting.

## Try It First

**[Try the live browser demo](https://nuin.github.io/vcfclick-demo/)**.

The browser demo runs DuckDB-Wasm over a public 1000 Genomes Parquet
cohort. It does not require installing vcfclick. It is a quick way to
see the core interaction: ask a genomics question, inspect the generated
SQL, and view the result.

**[Run the demo notebook in Colab](https://colab.research.google.com/github/nuin/vcfclick/blob/main/examples/vcfclick-demo.ipynb)**
([`examples/vcfclick-demo.ipynb`](examples/vcfclick-demo.ipynb)) — a
self-contained notebook that installs vcfclick, downloads its own VCFs,
and runs the headline flows: ingest → SQL, GIAB-validated trio de novo,
compound-het + gnomAD rarity filtering, sample QC, and `combine`.

The installable CLI is different: it creates local databases under your
`VCFCLICK_HOME` (default `~/.vcfclick`) and can use embedded chDB
(ClickHouse engine) or DuckDB as the storage backend.

## Install

vcfclick is a Python CLI installed as a standalone tool — no
project, virtualenv, or `pip` juggling. Use [`uv`](https://docs.astral.sh/uv/)
(recommended) or [`pipx`](https://pipx.pypa.io/):

```bash
uv tool install vcfclick      # or: pipx install vcfclick
vcfclick --help
```

With the optional terminal UI or local web UI:

```bash
uv tool install "vcfclick[tui]"     # terminal UI: vcfclick tui
uv tool install "vcfclick[web]"     # browser UI:  vcfclick web <db>
```

Upgrade or remove later:

```bash
uv tool upgrade vcfclick      # pipx: pipx upgrade vcfclick
uv tool uninstall vcfclick    # pipx: pipx uninstall vcfclick
```

From a source checkout:

```bash
git clone https://github.com/nuin/vcfclick.git
cd vcfclick
uv sync --extra tui --group dev
uv run vcfclick --help
```

### Platform notes

vcfclick depends on native Python wheels (`cyvcf2`, `chdb`, `duckdb`,
`pyarrow`), which `uv` / `pipx` resolve automatically. Prebuilt wheels
cover common macOS arm64 and Linux x86_64 Python versions; if your
platform builds `cyvcf2` from source, install `htslib` development
headers first.

There is no Homebrew or conda-forge package: `chdb` (the embedded
ClickHouse engine) ships as a binary wheel with no source build, so a
from-source formula isn't possible. `uv tool install` / `pipx` are the
supported install paths and work the same on macOS and Linux.

## 30-Second CLI Demo

Pull the public BRCA1 demo bundle, then run a SQL query:

```bash
vcfclick db pull demo \
  https://github.com/nuin/vcfclick/releases/download/v0.1.0/1000g-brca1-demo.tar.gz

vcfclick db query demo \
  "SELECT count(DISTINCT (ingest_id, sample_id)) AS samples
   FROM genotypes
   WHERE chrom = 'chr17'
     AND pos BETWEEN 43044295 AND 43170245"
```

Open the same database in the TUI:

```bash
vcfclick tui --db demo
```

## Documentation

Start here:

- [Getting started](docs/GETTING_STARTED.md) - install, pull the demo,
  run first SQL queries, launch the TUI.
- [CLI reference](docs/CLI.md) - every command, with a summary, an
  example, and its full option list.
- [Interfaces](docs/API.md) - the JSON outputs, which of them are
  stable, and the few Python functions usable as is.
- [User guide](docs/USER_GUIDE.md) - create databases, ingest VCFs,
  query, inspect, compare, export, bundle, and restore.
- [Backends](docs/BACKENDS.md) - chDB vs DuckDB, install paths, conda,
  and moving data between backends.
- [Terminal UI](docs/TUI.md) - install the Textual extra and use the
  Locus, Operations, and SQL panes.
- [Web UI](docs/WEB.md) - `vcfclick web` local browser interface: SQL
  explorer, natural-language→SQL, trio and combine panels.
- [MCP and annotations](docs/MCP.md) - configure an MCP client, load
  gene/ClinVar references, and use visible LLM-generated SQL.
- [Trio / family analysis](docs/TRIO.md) - merge per-sample VCFs, load
  a pedigree, and report de-novo / recessive / dominant / compound-het
  candidates.
- [Evidence records](docs/EVIDENCE.md) - `db evidence`: per candidate,
  the inputs a classification reads, each met / not met / not evaluable
  with its source, release and licence.
- [Phenotype](docs/PHENOTYPE.md) - HPO terms to a `db trio --gene-file`
  list, and a recipe for Exomiser and LIRICAL.
- [Sources](docs/SOURCES.md) - annotation sources, their licences and
  `annotations sources`.
- [Bundles](docs/BUNDLES.md) - `db push` / `db pull`, and the restricted
  predictor keys a push removes.
- [Filter presets](docs/PRESETS.md) - named, shareable `db trio` filter
  sets (built-in starting points or your own), and a report of which
  gates actually bind in your data.
- [Trio validation](docs/VALIDATION.md) - de-novo recovery against the
  GIAB benchmark trio with its high-confidence BED as ground truth,
  cross-checked with `bcftools +mendelian2`.
- [Combining call sets](docs/COMBINE.md) - merge multiple callers of the
  same cohort with `set=` provenance and consensus filtering (the GATK3
  CombineVariants GATK4 removed).
- [Benchmarking VCFs](docs/BENCHMARK.md) - `benchmark` a query against a
  truth (hap.py-style concordance), plus SQL-native stratification by
  gnomAD/ClinVar/gene/region, ROC curves, annotated-error audit, and
  multi-caller cohorts.
- [Liftover](docs/LIFTOVER.md) - `liftover` a GRCh37 (hg19, b37) VCF to
  GRCh38 offline with your own chain file; `benchmark-emedgene --chain`
  compares GRCh37 cases.
- [Sample QC](docs/QC.md) - `db qc` per-sample het/hom, Ti/Tv, and a
  chrX-heterozygosity sex check flagged against the pedigree.
- [Population genetics](docs/POPGEN.md) - load a population panel and
  compute θ, π, Tajima's D, Fay & Wu's H, SFS and Hudson F_ST per
  population; how missing data and ancestral alleles are handled.
- [Schema reference](docs/SCHEMA.md) - table definitions, query
  conventions, sparse genotype rules, and common SQL patterns.
- [Consequence annotation](docs/CONSEQUENCES.md) - VEP, SnpEff or bcftools csq
  before ingest, the `consequences` table, and `db trio --consequence`.
- [FAQ](docs/FAQ.md) - common install, memory, query, backend, and data
  interpretation questions.

Project and contributor docs:

- [Examples](examples/README.md) - worked BRCA1 natural-language SQL
  session.
- [Benchmarks](bench/BENCHMARK.md) - ingest performance measurements.
- [Contributing](CONTRIBUTING.md) - development setup, tests, releases.
- [Citation](docs/CITATION.md) - DOI and BibTeX.
- [License rationale](LICENSING.md) - Apache 2.0 and what it means.

## Core Concepts

### One Database Per Cohort Or Project

The CLI manages named databases under:

```text
~/.vcfclick/dbs/<name>/
```

Set `VCFCLICK_HOME=/path/to/home` if you want databases somewhere else.

### Cohort Tables

Every database has the same core logical tables:

| Table | Meaning |
|---|---|
| `variants` | one row per `(ingest_id, chrom, pos, ref, alt)` |
| `genotypes` | sparse non-reference sample calls only |
| `samples` | one row per `(ingest_id, sample_id)` |
| `ingestions` | one row per uploaded VCF or imported dump |
| `missing_genotypes` | one row per fully missing (`./.`) sample call |
| `pedigree`, `populations` | sample relationships and population labels, loaded separately |

The most important rule: **`genotypes` is sparse**. Homozygous-reference
calls (`0/0`) are not stored; no-calls are recorded in `missing_genotypes`,
and `variants.n_called` / `an_called` / `ac_called` hold exact per-site
called counts. See [schema query patterns](docs/SCHEMA.md#common-query-patterns)
before writing allele-frequency or hom-ref queries by hand.

### Backend Choice

vcfclick can run on either backend:

- **chDB**: embedded ClickHouse engine, default when installed, best fit
  for cohort-scale local databases.
- **DuckDB**: embedded single-file backend, useful for conda/Bioconda
  packaging and lightweight environments.

Choose with:

```bash
VCFCLICK_BACKEND=chdb vcfclick db list
VCFCLICK_BACKEND=duckdb vcfclick db list
```

Backends use different on-disk formats. Move data between them with
`vcfclick db dump` and `vcfclick db ingest-parquet`; details are in
[Backends](docs/BACKENDS.md).

## Architecture

vcfclick separates sample/cohort data from reference annotations.

```text
VCF / Parquet input
        |
        v
named vcfclick database
  - variants
  - genotypes
  - samples
  - ingestions
        |
        +-- SQL CLI / TUI
        +-- MCP tools for visible generated SQL

shared annotation store
  - gene coordinates
  - ClinVar significance table
```

Sample data lives in the selected backend for each named database.
Annotation data lives in an embedded DuckDB reference store shared by
the MCP tools.

## Current Limits

- Multi-allelic sites are rejected unless `db ingest --split-multiallelic`
  is given (it splits as `bcftools norm -m -any`, without left-aligning) or
  the VCF was decomposed first: `bcftools norm -m - input.vcf.gz`.
- Pedigrees are loaded explicitly with `vcfclick db ped` (standard
  PED/FAM, or flags; several families and generations); vcfclick does not
  infer relationships from the VCF.
- Trio analysis is candidate FILTERING, not variant calling; defensible
  de-novo needs `db ingest --keep-reference` (or `--keep-reference-samples` for the parents). See [Trio](docs/TRIO.md).
- `db popgen` analyses one ingestion at a time. Autosomes by default;
  `--include-sex-chroms` adds chrX and chrY using each sample's sex for
  ploidy. Polyploid calls are not modelled.
- Every command runs on chDB and DuckDB. `db query --format` differs on
  DuckDB for type-name wrappers, `statistics`, the box-table formats and
  binary formats; [BACKENDS.md](docs/BACKENDS.md#duckdb) lists them.
- The natural-language layer is meant to produce visible SQL, not to
  hide SQL from the user.
- vcfclick computes no variant consequences. It reads the CSQ, ANN or
  BCSQ fields that VEP, SnpEff or bcftools csq write; run one of them
  before ingest ([recipe](docs/CONSEQUENCES.md)).
- ACMG/AMP classification is out of scope for this research preview.
- Structural variants are out of scope: the analyses model SNVs and indels.
- The MCP server runs over stdio only ([MCP](docs/MCP.md)).
- The interface is the CLI and its JSON output; there is no supported
  Python API ([Interfaces](docs/API.md)).

## License

Apache License 2.0. See [LICENSE](LICENSE) and [LICENSING.md](LICENSING.md).
