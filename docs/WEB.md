# Web UI (`vcfclick web`)

`vcfclick web` starts a small local server and opens a browser UI over a
cohort database — a SQL explorer, a natural-language→SQL box, and trio /
combine panels. It is an optional extra; everything runs on your machine
against the embedded backend, with no hosted service.

## Install and run

```bash
uv tool install "vcfclick[web]"     # or: pipx install "vcfclick[web]"

vcfclick web epilepsy_2026
# vcfclick web → http://127.0.0.1:8765  (opens your browser)
```

Options:

| Flag | Default | Meaning |
|---|---|---|
| `--port` | `8765` | Port to bind. |
| `--host` | `127.0.0.1` | Interface to bind. Localhost only by default — there is **no authentication**, so only change this if you understand the exposure. |
| `--no-browser` | off | Don't open a browser automatically. |
| `--curate` | off | Opt-in interactive case curation from the browser (create cases, tag variants with ACMG criterion overrides, finalize cases). Localhost-only (refuses non-loopback `--host`); protected by a per-session `X-VCFClick-CSRF` token plus loopback `Host`/`Origin`/`Referer` checks. |
| `--bam-dir` | off | Opt-in directory of indexed `<sample>.bam` / `<sample>.cram` files for read-only IGV-style SVG pileup tracks in the Variant Inspector (`GET /api/pileup`). Strictly confined to the configured directory. |

Stop the server with `Ctrl-C`.

## What's in the UI

- **Schema sidebar** — the cohort's tables and columns (from the locked
  Arrow schemas), click to expand.
- **SQL** — write a query, run it, see the result table. Read-only: the
  query is parsed and only a single `SELECT`/`WITH`/`SHOW`/`DESCRIBE`/
  `EXPLAIN` statement with no write anywhere in it is run, and every `FROM` /
  `JOIN` source must be a cohort table or a CTE. A table function (`file()`,
  `url()`, `read_csv()`, `numbers()`, ...), a path in quotes, `system.*`,
  `information_schema`, another catalog, a scalar `file()` / `getenv()` and a
  `SETTINGS` clause are refused with the same `read-only` error as a write.
  The server also locks the database session it queries (DuckDB
  `enable_external_access = false` with the configuration locked, chDB
  `readonly = 1`), so a statement the parser misreads still cannot open a
  file, fetch a URL or change a setting.
- **Ask** — type a question in English; the server uses the same schema
  briefing the MCP server gives an LLM to generate SQL, shows you the
  SQL, and runs it. Bring your own API key (Gemini or Anthropic) — it
  stays in your browser and is sent only to the provider you pick.
- **Sibling segregation** — `GET /api/segregate` runs
  [`db segregate`](TRIO.md#sibling-segregation) (the CLI's main flags as
  parameters, and `preset=NAME`) and returns its JSON plus a
  `columns`/`rows` table; `/api/meta` lists the eligible `sibships` (family,
  parents and children with their phenotype).
- **Compare labelled samples** — the **Compare** tab and `POST /api/compare`
  run [`db compare`](COMPARE.md) with a JSON body (`affected`, `unaffected`,
  `compare`, `groups`, `family`, `calling`, `absent`, `view`, `classes`,
  `carrier_set`, `explain`, `explain_genes`, `limit`, `preset`, `hpo_terms`,
  `hpo_min_score` and `hpo_method` for `view: "phenotype"`, and `filters`
  with filter keys as typed flags such as `{"clinvar_exclude": true}` or
  `{"level": "gene"}`) and return its JSON. Read-only; POST only because of
  the sample lists and HPO terms. No compare file is read or written.
- **Presets** — `GET /api/presets` lists the presets (`preset list --format
  json`, a broken file listed with its problems) and `GET /api/presets/NAME`
  shows one (`preset show --format json`); `?command=trio` keeps the ones
  meant for `db trio`. `preset=NAME` (or `NAME@FINGERPRINT`) on `/api/trio`
  and `/api/segregate` applies a preset as `--preset NAME` does on the CLI. A
  filter parameter left out of the request takes the preset's value, else the
  default; one sent wins, and the response's `preset` object lists it under
  `overridden`. `require_bound=false` is `--no-require-bound-gates`, for a
  preset such as `strict-denovo` where a gate cannot bind. Names only: a
  path, a leading dot or a `.json` ending is refused before any file is read.
  A preset's title is cut at 200 characters and its description at 500;
  `meta` and `x_` values are left out. There is no route that writes a preset.
  See [PRESETS.md](PRESETS.md#on-the-web-and-over-mcp).
- **Trio** — pick a proband (the list is the probands of the loaded
  pedigree, by the rule `db trio` uses: a child with both parents declared
  who is not marked unaffected and has no children or is affected; with
  several ingestions it falls back to every child with two parents; `/api/meta`
  also returns a `families` list, see [TRIO.md](TRIO.md#probands-and-db-families)),
  an inheritance model (de-novo / recessive /
  dominant / comphet / xlinked: the list is the CLI's `--category` list, so a new
  model appears here without a page edit) and quality thresholds; reuses
  `db trio`, including its X guard on the classic models. `xlinked` adds
  `mode` and `pattern` columns and the response carries `proband_sex`; a
  blocked X model (no chrX data, sex unknown, a parent-sex or build conflict)
  says why in `note`. `mosaic` (the opt-in low allele-balance model, see
  [TRIO.md](TRIO.md#mosaic-de-novo)) adds read-count columns (`ab`,
  `alt_reads`, `depth`, parent reads, `proband_gq`, `pl_ref`, strand counts)
  and a `note` that the list holds false positives; its gates come from the
  preset or the CLI defaults, with no `mosaic_*` parameter of its own.
  De-novo / dominant / comphet show a note if the cohort lacks
  stored hom-reference rows for the trio's parents (re-ingest with `--keep-reference` or `--keep-reference-samples`). Compound
  hets are listed one row per candidate variant under its gene and need the
  gene annotations loaded. Leave *max AF* blank for the default 0.01, which
  is skipped (with a note) when the VCF's `INFO/AF` is the cohort's own
  frequency; a value you type is always applied. The response carries the
  same `af_gate` as `db trio --format json`
  (see [TRIO.md](TRIO.md#cohort-derived-infoaf)). The *preset* menu fills the
  gate inputs from a preset; the page then sends the preset and only the
  inputs you changed, so the response's `preset` object says which values came
  from you. *Download current gates as preset* builds a preset file in the
  browser (the preset's filters with your inputs on top); save it with
  `vcfclick preset import web-gates.vcfclick-preset.json --as NAME`. With a
  preset, the response also carries the `preset`, `effective` and (for a gene
  or region list) `scope` objects of `db trio --category MODEL --format json`,
  and its rows are the candidates `db trio` keeps, after its gnomAD filter and
  scope. Compound het reads the proband's phase as `db trio --phase` does
  ([PHASE.md](PHASE.md)): `/api/trio` takes `phase` (auto, read-backed, off;
  the page's *phase* menu), `min_phase_pq`, `comphet_unphased`,
  `max_gene_variants`, `stat_min_ac`, `close_bp` and
  `phaser_pedigree_aware`, checked as typed flags are (`max_gene_variants`
  at most 200 through the web; the CLI takes 1000). On the phase path
  (the proband has phase data, or a phase key is sent) a `comphet` response
  adds `phase` (the `models.comphet.phase` block), `count_by_confidence` and
  `pairs`: one entry per listed pair with `gene`, `a`, `b`, `distance`,
  `relation`, `confidence`, `basis` and `flags` (`conflict`,
  `conflict_with`, ...). The page shows them in a second table, a conflict
  as `CONFLICT with ...`. Without phase data, or with `phase=off`, the
  response has neither key.
- **Rank** — `POST /api/rank` runs [`db rank`](RANK.md) with a JSON body
  (`proband`, `hpo`, `hpo_exclude`, `mode` including `focused`, `discovery`,
  or `carrier`, `secondary_findings`, `preset`, `limit` capped at 1000, and
  the phase keys above) on a read-only session and returns the same JSON as
  `db rank --format json`. The input checks are the MCP `rank_candidates`
  tool's: HPO terms inline, never `@FILE`; a preset name, never a path; at
  most 500 terms per HPO list and `max_gene_variants` at most 200. POST so
  the HPO terms stay out of the URL. The *Rank* tab lists rank, tier, score,
  gene, model, variants, best disease, compound-het `phase` details, and
  optional ACMG SF v3.2 secondary findings, with an **Inspect** action on
  every variant that opens the **Evidence & ACMG** workbench. Research
  preview, not clinical: the tab shows the `banner` and `attribution`.
- **Evidence & ACMG** — `POST /api/evidence` runs [`db evidence`](EVIDENCE.md)
  on a read-only session and returns the same JSON as `db evidence
  --format json`, except `acmg.settings.evidence_file`: `(inline
  records)` for inline `evidence`, the file path on the CLI. Body fields: `proband`, `variant`, `hpo`, `build`,
  `limit` (capped at 10000), `acmg`, `acmg_predictor`,
  `acmg_allow_pp5_bp6`, `acmg_phenotype_fit`,
  `acmg_pvs1_exclude_expert_panel`, `acmg_generic`,
  `acmg_splice_location_only`, `acmg_lb_two_supporting`,
  `acmg_phenotype_assessment`, `acmg_pp4_phenotype`,
  `acmg_ps4_case_store` and `evidence` (inline records). The rules are
  the MCP tool's ([ACMG.md](ACMG.md#remote-front-ends)): no file is read
  (a body field `evidence_file`, `acmg_gene_file`,
  `acmg_segregation_file` or `fasta` is refused with 422), at most 500
  HPO terms, none as `@FILE`, and the PS4 case store as digests only,
  with no similarity or kinship number in its reasons. `proband` and
  `acmg_phenotype_fit` are at most 256 characters, `variant` at most
  20000, one `hpo` entry at most 6000, `acmg_phenotype_assessment` at most 200 and
  `evidence` at most 200 records: a longer field is refused with 422. A
  body whose Content-Length is over 262144 bytes is refused with 413
  before it is parsed. The first `acmg_ps4_case_store` call creates the
  per-home key file `$VCFCLICK_HOME/cases/.case_store_key` (mode 0600),
  as `db case` does; nothing else is written.
  An error is `{"error": message}`. Research preview, not clinical: show
  the ACMG `banner` and `attribution`.
  The **Evidence & ACMG** tab displays structured evidence cards, an inline
  user-evidence row builder (`PS3`/`BS3`/`PS4`/`PP4`/`PM3`/`PP1`…), a
  Tavtigian points bar, a clickable ACMG criterion pill matrix, and an
  interactive override simulator backed by read-only endpoints:
  - `GET /api/acmg/rules` — returns the engine's registered ACMG criteria,
    directions, default strengths, point weights, and case curation enums.
  - `POST /api/acmg/preview` — pure in-memory ACMG override simulation
    (accepts either `{case, variant, overrides}` or inline
    `{criteria, overrides}`); returns `before`, `after`, and the effective
    criteria with combining caps (Walker 2023, Pejaver 2022, Abou Tayoun
    2018) applied. Nothing is written to disk.
  - `GET /api/literature` — reads cached PubTator3 (gene) and LitVar2
    (variant) PMIDs from the local annotation store (`?gene=...&variant=...&limit=10`),
    never making outbound network requests.
  - `GET /api/hpo/search` — searches local HPO terms (`hpo_terms`, falling
    back to `hpo_gene_terms`) by HP ID or term name substring for HPO
    autocomplete in the Cases, Rank, Evidence, and Compare tabs.
  - `POST /api/hpo/extract` — offline, NegEx-style negation-aware clinical
    notes → HPO term extractor (separates observed and negated/excluded
    terms; also on the CLI as `vcfclick annotations extract-hpo`).
  - `GET /api/annotations/status` — reports loaded annotation sources,
    releases, licenses, and table row counts (shown in the header
    **Annotations** drawer).
- **CNV / SV, ROH & UPD, mtDNA, PGx, and Local BAM Pileup** — read-only tabs
  and JSON endpoints covering the broader Emedgene clinical workflow:
  - **CNV / SV** (`GET /api/sv`, CLI `vcfclick db sv`) — screens symbolic
    SV/CNV alleles (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `<CNV>`, `BND`),
    `INFO/SVTYPE`, and indels `>= 50` bp with trio inheritance, ClinGen
    HI/TS dosage overlap, and ACMG SF v3.2 gene hits.
  - **STR** (`GET /api/str`, CLI `vcfclick db str`) — screens repeat-expansion
    VCF calls (ExpansionHunter / GangSTR / TRGT) against curated GRCh38
    pathogenic repeat thresholds.
  - **ROH & UPD** (`GET /api/roh`, `GET /api/upd`, CLI `vcfclick db roh` /
    `db upd`) — autosomal Runs of Homozygosity (`F_ROH`, imprinted
    chromosomes, gene overlaps) and trio chromosome-level UPD screening.
  - **mtDNA** (`GET /api/mito`, CLI `vcfclick db mito`) — `chrM`/`MT`
    heteroplasmy % from `AD`/`DP`, maternal transmission shift, paternal
    QC flag, canonical rCRS pathogenic loci (MELAS, MERRF, LHON, NARP,
    aminoglycoside deafness), and local ClinVar.
  - **PGx** (`GET /api/pgx`, CLI `vcfclick db pgx`) — curated GRCh38 CPIC
    Level A pharmacogenomics SNV screen (`CYP2C19`, `CYP2C9`, `DPYD`,
    `TPMT`, `NUDT15`, `SLCO1B1`, `VKORC1`, `CYP4F2`, `UGT1A1`, `IFNL3`,
    `G6PD`).
  - **Reads / Pileup** (`GET /api/pileup`, opt-in `--bam-dir DIR`) —
    IGV-style SVG coverage histogram, stacked read alignment track, and
    strand-balance base counts inside the Case Variant Inspector (shortcut
    key `6`).
- **Cases** — the default **Cases** tab provides a split master-detail case
  interpretation workbench: case KPI summary strip, multi-run selector
  (`GET /api/cases/<case>?all_runs=true`), SVG pedigree diagram, in-browser
  reanalysis diff viewer (`POST /api/cases/<case>/reanalyze`), faceted
  candidate filters (search, Tier 1, P/LP, inheritance model, ACMG class,
  curator tag), keyboard navigation (`j`/`k` or `↑`/`↓` through the queue,
  `1`–`5` across inspector tabs, `c`/`r`/`x` quick-tag in `--curate` mode),
  secondary findings queue, an SVG **Evidence Graph** with source and
  annotation-release provenance, ranking score component bars, clickable
  ACMG pill matrix + override table, family genotype & inheritance table,
  cached PubMed/LitVar2 literature, external links (gnomAD v4, ClinVar,
  UCSC hg38, Monarch/MONDO, PubMed), report downloads
  (`GET /api/cases/<case>/report?format=md|html|json`), and the hash-chained
  audit log. Standalone print views remain at `/cases` and `/cases/<case>`
  ([CASE.md](CASE.md)); `/api/cases` and `/api/cases/<case>` return JSON.
  - **Default mode (read-only):** dry-run reanalysis previews
    (`POST /api/cases/<case>/reanalyze` with `save: false`) and ACMG
    simulations work without writes; all write routes return `403`, and the
    UI generates copy-pasteable `vcfclick db case create` / `tag` CLI
    commands.
  - **Opt-in curation mode (`vcfclick web DB --curate`):** enables
    `POST /api/cases/create`, `POST /api/cases/<case>/tag`,
    `POST /api/cases/<case>/reanalyze` (`save: true`), and
    `POST /api/cases/<case>/finalize` on localhost only. Every write passes
    loopback `Host`/`Origin`/`Referer` checks and requires the per-session
    `X-VCFClick-CSRF` header, runs through `cli.case_store.write_lock`
    (preserving the hash-chained log and refusing finalized cases with
    `409`), and never accepts local file paths (`store`, `fasta`,
    `evidence_file`, `@FILE` HPO, or preset paths).
- **Combine** — paste two call sets and run the GATK3-style
  `CombineVariants` merge with `set=` provenance.

## How it works

The server is a thin HTTP layer (FastAPI) over existing vcfclick
internals — it adds no new query logic. The SQL path is the same
`get_session(...).query(...)` used by `vcfclick db query` and the MCP
`run_sql` tool; the trio panel calls the `db trio` SQL builders; the
combine panel calls the same `combine_vcfs` engine as the CLI. The UI is
a single self-contained page served by the server.

It binds to `127.0.0.1` and is single-user with no auth — it is meant to
run on the same machine as your databases, like the TUI, not to be
exposed to a network.

## Relation to the other interfaces

| Interface | Use it for |
|---|---|
| CLI (`vcfclick db query`) | scripting, pipelines, headless servers |
| [TUI](TUI.md) (`vcfclick tui`) | a terminal cohort browser |
| Web (`vcfclick web`) | a browser UI: SQL, NL→SQL, trio, combine |
| [MCP](MCP.md) | letting an LLM client write visible SQL for you |
