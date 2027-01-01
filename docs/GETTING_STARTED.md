# Getting Started

This guide gets you from a clean install to either:
- **Path A:** querying the 1000 Genomes BRCA1 demo cohort in SQL and the TUI (30 seconds, no reference downloads), or
- **Path B:** running a full rare-disease tertiary analysis (VCF + PED + HPO → ranked shortlist, ACMG evidence, ACMG SF v3.2 secondary findings, and HTML/Markdown report).

For a zero-install browser preview, try the live demo:
<https://nuin.github.io/vcfclick-demo/>.

## 1. Install The CLI

Recommended:

```bash
uv tool install vcfclick            # or: pipx install vcfclick
vcfclick --help
```

With the optional terminal UI or local browser UI:

```bash
uv tool install "vcfclick[tui]"     # terminal UI: vcfclick tui
uv tool install "vcfclick[web]"     # browser UI:  vcfclick web <db>
```

From a source checkout:

```bash
git clone https://github.com/nuin/vcfclick.git
cd vcfclick
uv sync --extra tui --extra web --extra benchmark --group dev
uv run vcfclick --help
```

---

## Path A: 30-Second Cohort SQL & TUI Demo

### Pull the public BRCA1 demo bundle

```bash
vcfclick db pull demo \
  https://github.com/nuin/vcfclick/releases/download/v0.1.0/1000g-brca1-demo.tar.gz

vcfclick db list
vcfclick db info demo
```

### Run SQL queries

Count variants:

```bash
vcfclick db query demo "SELECT count(*) AS variants FROM variants"
```

Count samples carrying a non-reference call in BRCA1:

```bash
vcfclick db query demo \
  "SELECT count(DISTINCT (ingest_id, sample_id)) AS samples
   FROM genotypes
   WHERE chrom = 'chr17' AND pos BETWEEN 43044295 AND 43170245"
```

Inspect high allele-frequency variants from typed VCF INFO fields:

```bash
vcfclick db query demo \
  "SELECT chrom, pos, ref, alt, info_AF
   FROM variants
   WHERE info_AF IS NOT NULL
   ORDER BY info_AF DESC
   LIMIT 10"
```

### Explore in the TUI or Web UI

```bash
vcfclick tui --db demo      # requires vcfclick[tui]
vcfclick web demo           # requires vcfclick[web]
```

---

## Path B: Rare-Disease Tertiary Analysis (VCF → Report)

### 1. Bootstrap the shared annotation store (once)

Preview what will be fetched or loaded locally:

```bash
vcfclick annotations setup --profile tertiary --dry-run
```

Run the open-source bootstrap (and optionally pass `--from-dir DIR` if you
have local `hp.obo`, `phenotype_to_genes.txt`, `phenotype.hpoa`,
`genes_to_disease.txt`, `hgnc_complete_set.txt`, or gnomAD constraint files):

```bash
vcfclick annotations setup --profile tertiary
vcfclick annotations sources
```

### 2. Analyze a VCF in one command

```bash
vcfclick analyze trio.vcf.gz \
  --proband CHILD \
  --ped trio.ped \
  --hpo HP:0001250,HP:0001263 \
  --secondary-findings \
  --report-out child_report.html
```

Preview the exact underlying commands without writing anything by adding
`--dry-run`. For singletons, GRCh37 liftover, carrier screening
(`--mode carrier`), curator tagging, and reanalysis, continue to
[Tertiary Variant Analysis Quickstart](WORKFLOW_TERTIARY.md).

---

## Next Steps

- [Tertiary Variant Analysis Quickstart](WORKFLOW_TERTIARY.md) — full SNV/indel analysis workflow.
- [User Guide](USER_GUIDE.md) — database lifecycle, ingest options, exports, and bundles.
- [Schema Reference](SCHEMA.md) — sparse genotype rules and common SQL patterns.
- [CLI Reference](CLI.md) — every command and option.
- [MCP Setup](MCP.md) — connect Claude Desktop or another MCP client for visible SQL.
