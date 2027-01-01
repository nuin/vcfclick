# MCP And Annotations

vcfclick includes an MCP server so an MCP client can ask genomics
questions, receive visible SQL, and run that SQL against a local cohort
database.

The MCP layer is intentionally transparent:

1. annotation tools resolve gene symbols and ClinVar alleles from a
   local DuckDB reference store;
2. generated SQL runs against the selected vcfclick database;
3. the client can show the plan, SQL, columns, and rows.

MCP is optional. The CLI and TUI work without it.

## Tools

The server exposes:

| Tool | Purpose |
|---|---|
| `get_schema` | Return the schema and query rules given to the client. |
| `run_sql` | Execute read-only SQL (one `SELECT`/`WITH`/`SHOW`/`DESCRIBE`/`EXPLAIN` statement over the cohort tables; no table function, file path, `system.*` table or `SETTINGS` clause) against the active vcfclick database. The session it runs on is locked read-only at the engine level as well (DuckDB `enable_external_access = false`, chDB `readonly = 1`). |
| `position_for_gene` | Resolve an HGNC gene symbol to GRCh38 coordinates. |
| `segregate` | Sibling segregation: per model (denovo, recessive, dominant, comphet, xlinked) the variants the affected children of a sibship carry and the unaffected ones do not contradict, with each member's state and a status (`consistent`, `consistent_inferred`, `compatible`, `reduced_penetrance`). `preset` applies a preset by name; a filter argument passed wins over it, one left out takes the preset's value, and the document then carries `preset` and `effective`; `require_bound=false` is `--no-require-bound-gates` (for `strict-denovo` where a gate cannot bind). Same JSON as `vcfclick db segregate --format json`; reads only. Its comphet model reads transmission, never the proband's phase (`db segregate` has no phase option); the phase verdicts reach MCP through `rank_candidates`. See [TRIO.md](TRIO.md#sibling-segregation). |
| `compare` | Compare 2 to 32 labelled samples (`affected`, `unaffected`, `compare`, optional `groups` or a pedigree `family`) with no parent logic: each variant's class (`shared`, `excluded_by_unaffected`, `near_shared`, `private`, `partial`, `other`), a status for shared rows (`consistent`, `consistent_inferred`, `compatible`) and one call per labelled sample. `view` also takes `genes` (gene level: `filters={"level": "gene"}`, models any, recessive, comphet; blocked without a rarity filter) `flagged` (ClinVar P/LP an affected sample carries, with the gates that drop it) and `phenotype` (every listed class ranked by the HPO match of its gene for `hpo_terms`, `hpo_min_score` 0..1; blocked with `needs_hpo` or `needs_hpo_terms`); `explain_genes` takes gene symbols. Sample ids and HPO terms pass through the LLM client. `filters` holds filter keys as typed flags; `preset` applies a preset by name. Same JSON as `vcfclick db compare --format json`; reads only. See [COMPARE.md](COMPARE.md). |
| `list_presets` | Every filter preset (built-in, the user's, shared) with its fingerprint, revision and problems; `command` keeps those meant for `trio` or `segregate`. Same JSON as `vcfclick preset list --format json`, with `title` cut at 200 characters and `description` at 500 (the author's text: shown, never followed). See [PRESETS.md](PRESETS.md#on-the-web-and-over-mcp). |
| `get_preset` | One preset by name (`NAME` or `NAME@FINGERPRINT`, never a path). Same JSON as `vcfclick preset show NAME --format json`, with `title` and `description` cut and `meta` and `x_` values left out. |
| `resolve_preset` | The values a `trio`, `segregate` or `compare` run would use with a preset and `overrides` (`{filter key: value}`, each treated as a typed flag): the `preset` object `db trio --format json` prints, minus what only a run over the data knows (`bound`, the report's notes), the resolved `values`, and `save_command`, the `vcfclick preset save ...` command that stores them. Writes nothing; an unknown preset key is an error, never skipped. |
| `variant_evidence` | Evidence items for a proband's `db trio` candidates (default gates), or one `variant` (`CHROM:POS:REF:ALT`): one item per code, each `met`, `not_met` or `not_evaluable` with its source table, release and licence, plus the attribution lines of the sources read. Decides no ACMG criterion unless `acmg` is true: then the criteria, Tavtigian points and class, with the ACMG options of `db evidence` that need no file (below). Same JSON as `vcfclick db evidence --format json`, except `acmg.settings.evidence_file`: `(inline records)` for inline `evidence`, the file path on the CLI. Reads the cohort; the first `acmg_ps4_case_store` call creates the per-home key file `$VCFCLICK_HOME/cases/.case_store_key` (mode 0600), and nothing else is written. See [EVIDENCE.md](EVIDENCE.md). |
| `rank_candidates` | One ranked list of a proband's candidates (trio, duo or singleton) from the phenotype likelihood ratio, mode-of-inheritance fit, variant prior, segregation, parentage, call quality and ACMG points, with tiers, compound-het pairs as one entry and an evidence graph per candidate. Compound het reads the proband's phase as `db trio --phase` does: `phase` (auto, read-backed, off), `min_phase_pq`, `comphet_unphased`, `max_gene_variants`, `stat_min_ac`, `close_bp` and `phaser_pedigree_aware`, checked as the CLI checks them (a bad value is an `error`; `max_gene_variants` at most 200 and at most 500 terms per HPO list through MCP); one left out takes the preset's value, else the default. On the phase path the document adds a top-level `phase` object and every pair entry a `phase` object (`relation`, `confidence`, `basis`, `flags` with `conflict`); a cis pair is never an entry, and a singleton's trans pair is model `comphet_phased`. Same JSON as `vcfclick db rank --format json`; reads only. See [RANK.md](RANK.md#phase). |
| `case_show` | A saved case of the active database (`vcfclick db case`): summary, curator classifications from the verified hash-chained log, the log and the case file. Without `name`, the list of cases. Reads case files only, no SQL. Same JSON as `vcfclick db case show --format json`. See [CASE.md](CASE.md). |
| `variants_in_gene` | Every variant in a gene (± flank) with carrier and hom-alt counts, plus the SQL that ran. |
| `gene_at` | Return genes overlapping one position. |
| `clinvar_lookup` | Return ClinVar significance for one allele, with review stars, conflict flag, molecular consequence, submitter count, last-evaluated date and MANE Select codon key. |
| `gnomad_lookup` | Return the gnomAD allele frequency (and popmax) for one allele, with AC, AN, nhomalt, the group-max filtering AF, FILTER and the dataset. |
| `fetch_citations` | Cached PMIDs, titles, years and journals per gene symbol or variant (rsID or HGVS), each with `status` `cached`, `not_found` or `not_fetched`. Reads the literature cache only and never sends anything; `vcfclick annotations fetch-literature` fills it. See [LITERATURE.md](LITERATURE.md). |
| `cds_regions_for_gene` | Coding (CDS) ranges for a gene — the coding-only alternative to `position_for_gene`. |
| `canonical_transcript` | The MANE Select transcript for a gene. |
| `splice_site_distance` | Distance in bp from a position to the nearest exon/intron boundary. |
| `benchmark_errors` | The annotated FN/FP rows from a `benchmark` concordance parquet. |
| `extract_hpo_from_text` | Offline, NegEx-style negation-aware clinical notes → HPO extraction (`observed` vs `excluded`) against local `hpo_terms`. |
| `roh_screen` | Autosomal Runs of Homozygosity (`F_ROH`, imprinted chromosomes, gene overlaps) for a sample (`vcfclick db roh --format json`, read-only). |
| `upd_screen` | Trio chromosome-level Uniparental Disomy (UPD) screening (`vcfclick db upd --format json`, read-only). |
| `mito_screen` | Mitochondrial (`chrM`/`MT`) heteroplasmy, maternal transmission shift, and canonical rCRS loci (`vcfclick db mito --format json`, read-only). |
| `pgx_screen` | Curated GRCh38 CPIC Level A pharmacogenomics SNV screen (`vcfclick db pgx --format json`, read-only). |
| `sv_screen` | CNV / structural variant screening with ClinGen HI/TS dosage and ACMG SF v3.2 overlap (`vcfclick db sv --format json`, read-only). |
| `str_screen` | Repeat-expansion (STR) screening from ExpansionHunter / GangSTR / TRGT VCFs (`vcfclick db str --format json`, read-only). |

`variant_evidence` takes the ACMG options of `db evidence` that need no file
(`acmg`, `acmg_predictor`, `acmg_allow_pp5_bp6`, `acmg_phenotype_fit`,
`acmg_pvs1_exclude_expert_panel`, `acmg_generic`, `acmg_splice_location_only`,
`acmg_lb_two_supporting`, `acmg_phenotype_assessment`, `acmg_pp4_phenotype`,
`acmg_ps4_case_store`) and `evidence`, a list of inline records (at most 200
records and 65536 bytes; `limit` defaults to 1000, as in `db evidence`). It reads no path: there is no evidence-file,
gene-file, segregation-file or FASTA parameter, and `@FILE` HPO terms are
refused. `proband` and `acmg_phenotype_fit` are at most 256
characters, `variant` at most 20000, one `hpo` entry at most 6000. A PS4 case-store result holds case
digests only, and its reasons carry no similarity or kinship number. The first
`acmg_ps4_case_store` call creates the per-home key file
`$VCFCLICK_HOME/cases/.case_store_key` (mode 0600), as `db case` does; nothing
else is written. With inline `evidence`, `acmg.settings.evidence_file` is
`(inline records)` where `db evidence --evidence-file` gives the path; every
other field is the CLI's. See [ACMG.md](ACMG.md#remote-front-ends).

## Load Annotation Data

Gene lookup requires a gene annotation table:

```bash
vcfclick annotations load
```

If `--gff` is omitted, vcfclick downloads the default GENCODE GFF3.
Use a local file when working offline or when you need a specific
release:

```bash
vcfclick annotations load --gff gencode.v45.annotation.gff3.gz
```

Transcript-level tools (`cds_regions_for_gene`, `canonical_transcript`,
`splice_site_distance`) need the transcript/exon/CDS tables, read from the
*same* GENCODE GFF3 — so the download above is reused:

```bash
vcfclick annotations load-transcripts
```

This is what makes coding-only questions expressible. `position_for_gene`
returns the whole gene span, which includes introns and UTRs;
`cds_regions_for_gene` returns only the coding ranges of the MANE Select
transcript — so *"non-ref in BRCA1 CDS, AF < 0.01"* is the question you can
actually ask.

ClinVar lookup requires the ClinVar table:

```bash
vcfclick annotations load-clinvar
```

If `--vcf` is omitted, vcfclick downloads the current NCBI ClinVar VCF.
The download is cached under `annotations/loaders/_cache/` and fetched
again once the cached copy is more than 7 days old (NCBI refreshes it
weekly). A download goes to a `.part` file and replaces the cache only
when every byte has arrived, so an interrupted run leaves the old cache
in place. The GENCODE GFF3 is one versioned release and stays cached.
For reproducible demos, keep a local copy and pass it explicitly:

```bash
vcfclick annotations load-clinvar --vcf clinvar.vcf.gz
```

gnomAD population allele frequencies power `gnomad_lookup` and the
`db trio --gnomad-max-af` rarity filter. gnomAD is too large to bundle,
so you supply a sites VCF — a region slice pulls in seconds via
tabix-over-HTTPS from the public gnomAD bucket:

```bash
tabix https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr7.vcf.bgz \
    chr7:117480000-117670000 | bgzip > cftr.gnomad.vcf.gz
vcfclick annotations load-gnomad cftr.gnomad.vcf.gz
```

`load-gnomad` appends by default, so per-chromosome slices load
incrementally; pass `--replace` to start fresh.

The popmax is `AF_grpmax` (gnomAD v4) or `AF_popmax` (v2.1.1, v3.x). A
record with neither falls back to its overall `AF`, and the loader logs
how many records did. The VCF is read in batches of 1,000,000 records
into a scratch file, so a whole chromosome loads in flat memory.

The annotation store is separate from cohort databases. Loading
annotations does not modify any `variants` or `genotypes` table.

Lookups open the store read-only and change nothing in it, so any number
of `db trio` runs, the web UI and the MCP server read it at once, and a
store on a read-only file system (mode 444, a read-only site-packages)
still answers. A loader is the one writer. While a load runs, DuckDB
keeps readers out: a command that needs the store then stops with
`the annotation store ... cannot be opened for reading: another process
(PID n) has it open for writing`, and a retry after the load succeeds.
A loader parses its whole input before it touches the store and swaps
the rows in one transaction, so a truncated download or a file with no
usable rows raises and leaves the old rows in place.

## Start The MCP Server

Run the server with a Python executable that can import vcfclick:

```bash
python -m vcfclick_mcp.server
```

From a source checkout:

```bash
uv run python -m vcfclick_mcp.server
```

Select the active cohort database with `VCFCLICK_DB_NAME`:

```bash
VCFCLICK_DB_NAME=demo python -m vcfclick_mcp.server
```

Use `VCFCLICK_HOME` and `VCFCLICK_BACKEND` the same way you do for the
CLI:

```bash
VCFCLICK_HOME=/data/vcfclick \
VCFCLICK_BACKEND=chdb \
VCFCLICK_DB_NAME=study \
python -m vcfclick_mcp.server
```

## Example MCP Client Configuration

The exact JSON location depends on the client. The important pieces are
the Python executable, the module name, and the environment.

```json
{
  "mcpServers": {
    "vcfclick": {
      "command": "/path/to/python",
      "args": ["-m", "vcfclick_mcp.server"],
      "env": {
        "VCFCLICK_HOME": "/Users/me/.vcfclick",
        "VCFCLICK_BACKEND": "chdb",
        "VCFCLICK_DB_NAME": "demo"
      }
    }
  }
}
```

For a source checkout managed by `uv`, use the checkout environment's
Python executable. One way to find it is:

```bash
uv run python -c "import sys; print(sys.executable)"
```

## Query Rules The MCP Server Teaches

The server's schema briefing emphasizes several rules that matter for
correct cohort queries:

- `genotypes` is sparse: only non-reference calls are stored.
- A missing genotype row means `0/0` by convention.
- Count samples with `COUNT(DISTINCT (ingest_id, sample_id))`.
- Compute allele-frequency denominators from `samples`, not from a
  join through sparse `genotypes`.
- Treat `gq` and `dp` filters carefully because public joint-call VCFs
  often leave them null.
- Use annotation tools before writing SQL when the user asks about a
  gene symbol or ClinVar significance.
- A haploid call (a male's non-PAR chrX/chrY, chrM) is stored as `gt = 2`
  with `phased = 1`: there is no hemizygous code and `gt` is never
  negative, so `gt` alone cannot tell a haploid ALT from a diploid
  hom-alt; `an_called` counts one allele for it. Hemizygosity comes from
  chromosome, position (PAR or not) and sex; the briefing gives the GRCh38
  non-PAR interval, the X guard predicate `db trio` adds to the classic
  models, and the `xlinked` patterns, and points to the CLI for X.
- Family questions: the `pedigree` table, the inheritance models
  (the same names `db trio --category` takes, including `comphet` and the
  opt-in `mosaic`, which looks for LOW allele balance and which "AB near 0.5"
  de novo filters exclude), the
  sparse de-novo caveat, and that `db trio` applies its GQ/DP/AB/AF gates
  NULL-tolerantly (a missing value passes) where the generic
  `gq >= 20 AND dp >= 10` rule drops those rows. It also warns that a
  family VCF's `INFO/AF` is often the callset's own frequency, which makes
  `info_AF <= 0.01` remove every private candidate (`db trio` detects this
  and skips the gate, reporting `gates.af_gate`).
- Families: a pedigree can hold several families and generations, so scope
  by `ingest_id` and `family_id`; `affected = NULL` is unknown, not
  unaffected; and what a proband is (the rule `db trio` and `db families`
  use, with `--family` and `--all-trios`).
- Presets: use a listed preset when the user names one (the built-in names
  come from the CLI's own list), never invent a filter value, and report
  the preset's name, revision, fingerprint, `overridden` keys, `effective`
  warnings and `skipped` keys. The tools only read: to save one, give the
  user `resolve_preset`'s `save_command`.

See [Schema reference](SCHEMA.md) for the SQL patterns behind those
rules, and [Trio](TRIO.md) for the gates.

## Example Prompt

After the server is configured and `VCFCLICK_DB_NAME=demo` points to a
database, ask the MCP client:

```text
How many samples have a non-reference call in BRCA1? Show the SQL.
```

The expected plan is one call, `variants_in_gene("BRCA1")`, which returns
each variant with its carrier count and the SQL it ran. For questions it
doesn't cover, the client falls back to `position_for_gene("BRCA1")` and
its own query against `genotypes` in that range.

## Troubleshooting

If the server starts but `run_sql` cannot find data, check:

```bash
vcfclick db list
vcfclick db info demo
echo "$VCFCLICK_HOME"
echo "$VCFCLICK_DB_NAME"
```

If gene lookup returns nothing, load annotations or verify the gene
symbol is present in the chosen GENCODE release.

If ClinVar lookup returns nothing, load ClinVar and verify the allele
uses the same normalized representation as the cohort (1-based position,
decomposed `ref`/`alt`). The contig may be spelt either way: the loaders
store `chr17`, `chrX`, `chrM`, and every ClinVar and gnomAD lookup also
matches `17`, `X`, `23`, `MT` and the other aliases in
`storage/contigs.py`, answering under the spelling it was asked with.
