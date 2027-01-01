# Changelog

All notable changes to vcfclick are documented here. Format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versioning
follows [SemVer](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.18.0] - 2027-01-01

### Added

- Opt-in **ACMG SF v3.2 secondary-findings screen** (`--secondary-findings`)
  on `db rank`, `db case create`, `db case reanalyze`, MCP `rank_candidates`
  and `POST /api/rank`: screens the proband's non-reference calls across the
  committed 81-gene list (Miller et al. 2023, *Genet Med* 25:100866;
  `annotations/acmg_sf_v3_2.csv`) with AD/XL/AR biallelic, *HFE* p.Cys282Tyr
  homozygote-only, and *TTN* truncating-only reporting rules; rendered in
  `db case report` (Markdown, HTML, JSON) when enabled (docs/RANK.md,
  docs/CASE.md). Off by default.
- **Carrier shortlist mode** (`--mode carrier`) on `db rank`, `db case create`,
  MCP `rank_candidates` and `POST /api/rank`: lists heterozygous rare ClinVar
  P/LP, ACMG P/LP or non-benign LoF variants in focused recessive / X-linked
  genes (`AR`, `SD`, `XLR`, `XL`), independent of phenotype and parental
  genotypes (docs/RANK.md).
- `db compare --clinvar-exclude` (registered filter key, available via CLI,
  presets, `POST /api/compare` and MCP `compare`): drops non-conflicting
  ClinVar Benign / Likely benign variants (>= 1 star) from `shared`,
  `different`, `genes` and `phenotype` views (and flags `clinvar_exclude` in
  `--explain`) without affecting `--view flagged`; warns `clinvar_not_loaded`
  when ClinVar is absent (docs/COMPARE.md).
- `db compare --view phenotype --hpo-method ic|resnik|disease` (CLI,
  `POST /api/compare` and MCP `compare`), matching `db trio --hpo-method`
  (docs/COMPARE.md).
- `vcfclick analyze`: one-command tertiary workflow wrapping optional
  GRCh37→GRCh38 liftover, `db create`, `db ingest` (auto-enabling
  `--keep-reference` when `--ped` is given), `db ped`, `db case create`, and
  optional `db case report`, with `--dry-run` (docs/WORKFLOW_TERTIARY.md).
- `vcfclick annotations setup`: one-command open-source annotation store
  bootstrap (`--profile minimal|tertiary|full`, `--from-dir`, `--skip`,
  `--dry-run`) running loaders in dependency order (docs/WORKFLOW_TERTIARY.md).
- Categorized `--help` sections for `vcfclick`, `vcfclick db`, and
  `vcfclick annotations` (`cli/help_groups.py`), updated `README.md` (all
  docs linked), updated `docs/GETTING_STARTED.md`, and new
  `docs/WORKFLOW_TERTIARY.md` quickstart.
- Interactive Emedgene-style ACMG & case curation workbench in `vcfclick web`
  (`vcfclick_web/curate.py`, `vcfclick_web/page.py`, `vcfclick_web/app.py`):
  - **Cases** split master-detail interpretation workbench with KPI summary
    strip, multi-run history switcher (`GET /api/cases/<case>?all_runs=true`),
    SVG pedigree diagram, in-browser case reanalysis & diff viewer
    (`POST /api/cases/<case>/reanalyze`, dry-run preview in read-only mode
    or save new run with `--curate`), faceted candidate filters (search,
    Tier 1, P/LP, model, ACMG class, curator tag), keyboard navigation
    (`j`/`k`, `1`–`5`, `c`/`r`/`x`), SVG **Evidence Graph** rendered from
    `db rank`'s provenance graph, score breakdown bars, clickable ACMG pill
    matrix, family genotype & inheritance table, cached PubTator3/LitVar2
    literature (`GET /api/literature`), HPO term autocomplete
    (`GET /api/hpo/search`), header annotation-store status drawer
    (`GET /api/annotations/status`), quick-tag buttons, report downloads
    (`GET /api/cases/<case>/report?format=md|html|json`), and hash-chained
    audit log viewer.
  - **Evidence & ACMG** tab with structured evidence cards, inline
    user-evidence row builder (`PS3`/`BS3`/`PS4`/`PP4`/`PM3`/`PP1`…),
    Tavtigian points bar, clickable ACMG pill matrix, and read-only live
    ACMG criterion override simulation (`GET /api/acmg/rules`,
    `POST /api/acmg/preview`).
  - **Compare** tab wired to `POST /api/compare` (including
    `--clinvar-exclude` and `--hpo-method ic|resnik|disease`) and **Rank**
    tab support for `carrier` mode, ACMG SF v3.2 secondary findings, and
    one-click **Inspect** into the ACMG workbench.
  - Opt-in browser writes via `vcfclick web DB --curate`
    (`POST /api/cases/create`, `POST /api/cases/<case>/tag`,
    `POST /api/cases/<case>/reanalyze` with `save: true`,
    `POST /api/cases/<case>/finalize`, localhost-only with per-session
    `X-VCFClick-CSRF` and `Host`/`Origin`/`Referer` verification; read-only
    by default; docs/WEB.md).
- **Offline clinical notes → HPO extractor** (`annotations/hpo_extract.py`,
  `vcfclick annotations extract-hpo`, `POST /api/hpo/extract`): local,
  NegEx-style negation-aware clinical text → HPO extraction (`observed` vs
  `excluded`) integrated into the **Cases** and **Rank** web panels.
- **ROH & Trio UPD screening** (`cli/roh_analysis.py`, `vcfclick db roh`,
  `vcfclick db upd`, `GET /api/roh`, `GET /api/upd`, **ROH & UPD** web
  tab): autosomal Runs of Homozygosity (`F_ROH`, imprinted-chromosome
  flags, GENCODE gene overlaps) and chromosome-level trio uniparental
  disomy (UPiD/UPD) detection.
- **Mitochondrial (`chrM`/`MT`) heteroplasmy & maternal transmission
  screen** (`cli/mito_analysis.py`, `vcfclick db mito`, `GET /api/mito`,
  **mtDNA** web tab): AD/DP heteroplasmy %, homoplasmy/heteroplasmy state,
  maternal shift (`expanded`/`contracted`/`concordant`/`de_novo_or_below_lod`),
  canonical rCRS pathogenic loci, and local ClinVar lookup.
- **Curated CPIC Level A pharmacogenomics screen** (`annotations/pgx_loci.csv`,
  `cli/pgx_analysis.py`, `vcfclick db pgx`, `GET /api/pgx`, **PGx** web
  tab): GRCh38 SNV diplotype/activity-score screening across 11 CPIC Level A
  genes (with explicit SNV-only limitations for CYP2D6 CNV/HLA).
- **CNV & Structural Variant (`SVTYPE`/`END`/`SVLEN`/`CN`) screening**
  (`cli/sv_analysis.py`, `vcfclick db sv`, `GET /api/sv`, **CNV / SV** web
  tab): screens symbolic SVs (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `<CNV>`,
  `BND`) and `>= 50` bp indels with trio inheritance, ClinGen HI/TS dosage
  sensitivity overlap, and ACMG SF v3.2 hits.
- **Opt-in local BAM/CRAM IGV-style SVG read-pileup viewer**
  (`vcfclick_web/pileup.py`, `vcfclick web DB --bam-dir DIR`,
  `GET /api/pileup`, **Reads / Pileup** sub-tab in the Case Variant
  Inspector): strictly confined to `--bam-dir`, read-only via `samtools`.
- **Short Tandem Repeat (STR) expansion screening** (`annotations/str_loci.csv`,
  `cli/str_analysis.py`, `vcfclick db str`, `GET /api/str`, **STR** web
  tab): screens ExpansionHunter / GangSTR / TRGT VCF calls against 16
  curated GRCh38 clinical repeat-expansion loci (`HTT`, `FMR1`, `C9orf72`,
  `DMPK`, `CNBP`, `FXN`, `AR`, `ATXN1/2/3/7`, `CACNA1A`, `TBP`, `RFC1`,
  `PABPN1`, `CSTB`).
- **MCP server parity** (`vcfclick_mcp/server.py`, docs/MCP.md): added
  read-only tools `extract_hpo_from_text`, `roh_screen`, `upd_screen`,
  `mito_screen`, `pgx_screen`, `sv_screen`, and `str_screen`.
- **Unified `--extended-screens` case bundling** on `vcfclick db case create`
  and `vcfclick analyze`, rendered in `db case report` (Markdown, HTML,
  JSON) when enabled.

### Changed

- `db rank` phase conflict parity (T17): compound-het pairs flagged as a
  `conflict` at `possible` confidence are now listed without
  `--comphet-unphased`, matching `db trio` (`cli/comphet.reported`;
  docs/RANK.md).
- `.github/workflows/release.yml`: install `bcftools` alongside `tabix` and
  set `VCFCLICK_REQUIRE_HTSLIB=1` and `FORCE_JAVASCRIPT_ACTIONS_TO_NODE24=true`
  to match `.github/workflows/test.yml`.

## [0.17.0] - 2026-12-30

### Highlights

- ACMG/AMP classification: `db evidence --acmg` evaluates the criteria
  (PVS1 decision tree, protein, splice, population, family, predictor
  and user-evidence criteria) with ClinGen VCEP specifications
  (`annotations load-cspec`), scored by `benchmark-acmg` against ClinVar
  expert-panel truth.
- PVS1 strengths and AF thresholds read from the ClinGen specifications
  (151 PVS1 rules from 43 specs, 34 added curated AF entries).
- Cases: `db case create|show|list|tag|finalize|report|reanalyze` save a
  run, rerun it against newer annotations and report it; `--summary`
  writes a model-drafted summary.
- `db rank`: one ranked list of a proband's candidates, with HPO
  phenotype similarity (`annotations load-hpo-ontology`, gene-disease
  sources).
- Read-backed phase for compound het, X-linked and PM3 evidence
  (docs/PHASE.md).
- Mosaic de novo model, chrX mosaic and `--lineage` for `db trio`.
- `db compare`: label 2 to 32 samples at variant, gene and phenotype
  level.
- `vcfclick liftover`: GRCh37 VCF to GRCh38.
- `benchmark-rank`, `benchmark-acmg` and `benchmark-emedgene` for ranking,
  ACMG and head-to-head comparisons on public truth.
- `db trio` presets: `--funnel`, `--near-miss`, `preset diff`, the
  `mosaic-screen` built-in, and read-only presets on the web UI and the
  MCP server.
- `db ingest --csq-gff` runs `bcftools csq` on an unannotated VCF.
- Annotation store: source and licence table (`annotations sources`),
  gnomAD and ClinVar widening, ClinGen dosage, gene constraint and
  gene-disease loaders. `db push` strips restricted annotation keys.
- `db evidence` ACMG options through the MCP `variant_evidence` tool and
  the new web route `POST /api/evidence`; inline `evidence` records, no
  path read remotely.
- Remote case views (`case_show`, `/cases/<case>`, `/api/cases/<case>`)
  give PS4 reasons without numbers.
- PP4 from the phenotype requires a margin of 6.0 over the next gene.
- Security: pyarrow 26.0.1 (Dependabot alert 26, Brotli decoder
  out-of-bounds write).

### Upgrading

- Run `vcfclick annotations load-cspec --dir SNAPSHOT` again. The curated
  CSpec rows (PVS1 strength, AF thresholds) live in the store and apply
  only after a reload.
- The PVS1 strength rules name GENCODE v45 MANE Select models. A store
  built on another GENCODE release, or rows stored before the transcript
  check, skip those rules with a warning and keep the tree's strength
  (#146).
- Back up `$VCFCLICK_HOME/cases/.case_store_key` when using
  `--acmg-ps4-case-store`. The key (32 random bytes, mode 0600) makes the
  case digests; a new key changes every digest.
- Every new ACMG option is opt-in, and output with them off is
  unchanged. The ACMG engine and `db case`, `db rank`, `db compare` and
  `liftover` are new in this release, so their defaults are new defaults.
  The default-on behaviours of the ACMG engine are:
  - #139: PVS1 takes the strength a ClinGen specification states.
  - #140: BA1, BS1 and PM2 use the curated AF cut-offs, statistics and
    operators; BS1 is `not_met` beside a met BA1 under a spec.
  - #143: a PVS1 strength rule applies only on its MANE Select model
    (GENCODE v45); the rule's spec transcript and exon numbering are
    checked.
  - An in-frame indel is no longer typed as nonsense for PVS1, and PM4 is
    not combined with a met PVS1.
  - BP4 is capped at Strong (-4).
  - `annotations load-predictor` keeps the MANE Select score of an allele
    scored on several transcripts when the store holds MANE Select
    transcripts.
- Default-on changes to commands that existed in 0.16.0:
  - `db push` removes restricted annotation keys from the bundle
    (`--include-restricted-annotations` keeps them).
  - `annotations load-gnomad` splits multi-allelic records, merges exomes
    and genomes into one table and keeps a PASS row over a filtered one.
    Reload to get the new columns and rows.
  - `BCSQ` entries on one transcript are stored as one row, and an entry
    with no transcript has `canonical` NULL.
  - `/api/trio` with a preset applies every gate the preset holds, as
    `db trio` does. Without a preset the gates are unchanged; comphet
    responses for phased probands add the phase fields.
  - Annotation stores made by an older vcfclick gain columns on the next
    load; existing rows are NULL until the source is loaded again.
- `variant_evidence` (MCP) and `POST /api/evidence` (web) are new. An
  `/api/evidence` field over its cap gets 422 and a body over 262144
  bytes gets 413. Clients that parsed PS4 case-store reasons or a
  `similarity` value from `case_show` or the case views no longer get
  them; `db case show` and `db case report` keep the numbers.
- `--acmg-pp4-phenotype` fires less often (margin 6.0 over the next
  gene): 159 held-out cases (4.3%), down from 1,399 (37.6%).
- Reinstall to get pyarrow 26.0.1.

### Added

- ACMG options through the remote front-ends: the MCP tool
  `variant_evidence` and the new web route `POST /api/evidence` take
  `acmg`, `acmg_predictor`, `acmg_allow_pp5_bp6`, `acmg_phenotype_fit`,
  `acmg_pvs1_exclude_expert_panel`, `acmg_generic`,
  `acmg_splice_location_only`, `acmg_lb_two_supporting`,
  `acmg_phenotype_assessment`, `acmg_pp4_phenotype`,
  `acmg_ps4_case_store` and `evidence` (inline records of an
  `--evidence-file`, at most 200 records and 65536 bytes) and return the
  JSON of `db evidence --format json`, except that inline `evidence`
  sets `acmg.settings.evidence_file` to `(inline records)` where the CLI
  gives the file path. No path is read remotely; a PS4
  case-store result holds case digests only (its reasons carry no
  similarity or kinship value). The first `acmg_ps4_case_store` call
  creates the per-home key file `$VCFCLICK_HOME/cases/.case_store_key`
  (mode 0600), as `db case` does; nothing else is written. `limit`
  defaults to 1000, as in `db evidence`. An unreadable annotation store
  gives a generic error with no path. At most 500 HPO terms after the
  split on commas, 256 characters for `proband` and
  `acmg_phenotype_fit`, 20000 for `variant` and 6000 for one HPO entry. The web route refuses
  an over-long field with 422 and a body whose Content-Length is over
  262144 bytes with 413, before parsing it.
  `db evidence` builds its
  settings through the same code (`cli/evidence_request.py`); its output
  is unchanged.

- `db case report` prints each case-store PS4 digest that this home's
  key resolves as its `<db>/<case>` id; `--case-digests` keeps the
  digests. Only the terminal copy names cases: the case file, a `-o` or
  `--save` file, the summary record and the MCP and web views keep the
  digests (docs/CASE.md).
- `--acmg-ps4-case-store` (opt-in) on `db evidence --acmg`, `db case
  create` and `db case reanalyze`: PS4 counts the other cases under
  `$VCFCLICK_HOME/cases` whose affected, unrelated proband carries the
  variant with a genotype that fits the mode of inheritance and HPO terms
  at a normalised Resnik best-match average of 0.6 or more, one count per
  individual and variant. A case of another database counts as unrelated
  unless both cases declare the same family id; on this database
  unrelatedness must be established (declared family ids that differ,
  PED family ids read for parentless samples, or KING on the same
  cohort); a KING refusal excludes the cohort's cases.
  Points only from a CSpec `probands` rule (a curated entry may require
  PM2, and an internal frequency that withdraws PM2 withdraws PS4);
  without one PS4 is `not_evaluable` with the count. An evidence-file
  PS4 row wins. `db evidence` lists counted and excluded case ids with
  reasons, never sample ids. A `db case` run names each other case by an
  HMAC-SHA256 digest under a per-home key
  (`$VCFCLICK_HOME/cases/.case_store_key`, mode 0600) and keeps only the
  eligible cases and the carriers of its own variants, with a state
  digest, plus counts; no other case id, database name or genotype is
  written. MCP `case_show` and the web case views drop the per-case block
  and show digests. `reanalyze` traces a PS4 change, including a stored
  case that gains or loses the variant, to `ps4_case_store`
  (docs/ACMG.md, docs/CASE.md). Off, output is byte-identical.
- PP4 from the proband's phenotype, opt-in: `--acmg-pp4-phenotype` on
  `db evidence --acmg`, `db case create` and `db case reanalyze`
  (benchmark `VCFCLICK_ACMG_PP4_PHENOTYPE=1`; settings key
  `pp4_phenotype`). PP4_Supporting when the gene's best disease, by the
  `db rank` disease similarity, tops every gene at log10 LR >= 2.0, no
  other gene scores within 6.0, the gene-disease link has validity
  Moderate or better where loaded, and the inheritance fits the
  disease's mode (rule `pp4-phenotype-2`, docs/ACMG.md). On held-out
  Phenopacket Store cases the gene PP4 fires on is the causal gene in
  34.0% of fires, up from 15.1% at margin 1.0, and fires on 159 of the
  held-out cases (4.3%), down from 1,399 (37.6%) (docs/BENCHMARK.md, "PP4
  from the phenotype"). An
  evidence-file PP4 row wins; a CSpec that does not use PP4 makes it
  not_met, one that uses it makes the computed PP4 not_evaluable; PS2 or
  PM6 scaled by the phenotype fit blocks it. Off, output is unchanged.
- `db case create` and `db case reanalyze` take `--evidence-file` (the
  `db evidence` format and validation, `strength` column included). The
  run stores the file name (no directory), sha256 and rows; `reanalyze`
  reuses the stored rows
  and says so, or compares a new file and lists the criteria that
  changed (`evidence_file` block, traced to `evidence_file`). The report
  lists the rows as asserted (docs/CASE.md). Without the option the case
  file, report and reanalysis are unchanged.
- ORACLE arm of the ACMG benchmark, an upper bound and never a result:
  `benchmark-acmg run --classifier vcfclick-acmg --case-evidence-oracle`
  gives each ERepo record its curated PP4, PM3, PS4, PS3, PP1, PS2, PM6,
  BS4, BS3, BP2 and BP5 as user evidence at the curated strength, through
  the `--evidence-file` validation and rules. `records.json`,
  `predictions.json` and `report.json` say `case_evidence: "oracle
  (curated truth)"` and the console prints ORACLE. `run-cspec` takes
  `oracle` as an eighth argument. ERepo 3-class agreement: dev 0.5909
  default, 0.8213 ORACLE; held-out 0.5621 default, 0.7943 ORACLE
  (docs/BENCHMARK.md). Off, output is byte-identical.
- `--evidence-file` takes an optional `strength` column: a PS3, BS3 or
  PS4 row asserts a strength in place of its values, a PP4 row beside its
  assessment (over a CSpec PP4 strength), and rows of PM3, PS2, PM6, PP1,
  BS4, BP2 and BP5 apply where the run leaves them `not_evaluable`
  (docs/ACMG.md). A file without the column reads as before.

- Dated expert-panel comparators in the leak-free benchmark
  (`VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=dated`, docs/BENCHMARK.md):
  a ClinVar expert-panel PS1 / PM5 comparator stays when its
  `last_evaluated` is before the truth record's approval date, which
  `benchmark-acmg run` passes per record. A record without a date keeps
  the `=1` exclusion. `run-cspec` takes `dated` as a seventh argument.
  Opt-in splice-site PS1_Supporting (`VCFCLICK_ACMG_SPLICE_PS1=1`; low
  precision, labelled): an intronic SNV at donor +1..+6 or acceptor
  -1..-20 with a 2-star P/LP ClinVar SNV of another ALT at the position.
  Dev 3-class agreement 0.5376 (`=1`) to 0.5412 (dated) and 0.5442
  (dated plus splice). Off, output is unchanged.
- Two opt-in ACMG departures, off by default (docs/ACMG.md#opt-in-departures;
  output unchanged without them). `db evidence --acmg
  --acmg-splice-location-only` (benchmark: `VCFCLICK_ACMG_SPLICE_LOCATION_ONLY=1`)
  applies BP7_Supporting from the BP7 location alone when no SpliceAI score
  exists, and BP4_Supporting for such a variant that is not missense and
  changes no protein; a SpliceAI score still decides when loaded (departs
  from Walker 2023). `--acmg-lb-two-supporting`
  (`VCFCLICK_ACMG_LB_TWO_SUPPORTING=1`) needs a sum of -2 or less for LB,
  so a lone -1 is VUS and `acmg.classes` shows those bounds (Richards
  2015; departs from Tavtigian 2020). ERepo
  3-class agreement, dev, open-only CSpec arm: 0.5376 default, 0.5633
  location route, 0.5431 LB rule, 0.5602 both (docs/BENCHMARK.md).
- CSpec AF cut-offs read from free text for nine specifications, eight
  new (GN013, GN014, GN024, GN081, GN090, GN125, GN134, GN163; GN011
  gained PM2; 34 entries in `annotations/cspec_curated.json`), each with
  its quote and text sha256. A curated AF entry may name its gnomAD
  `statistic` (`faf95_grpmax`, `af_grpmax`, `af`,
  `faf95_grpmax/af_grpmax`; `cspec_rules.population_scope`), read by BA1,
  BS1 and PM2; a FAF cut-off reads a missing FAF as 0 on a store with FAF
  (gnomAD v4). The PM2 entries of 18 specs whose text names the group-max
  FAF now name it; the 8 cardiomyopathy PM2 cut-offs (upper bound of the
  95% CI) keep the largest of the three. BA1, BS1 and PM2 compare with
  the entry's own `op` (`>=` meets a value at the cut-off, `>` does not).
  23 BS1 bands carry their range's upper bound (`threshold_hi`, 9 of them
  exclusive: `threshold_hi_op` `<`), GN014 POLG BS1 is AR only, and BS1
  is `not_met` beside a met BA1 under a spec (docs/ACMG.md#clingen-vcep-specifications-cspec).
  Default on: `db acmg`, `db evidence --acmg` and `benchmark-acmg` output
  changes for variants of those specs once `annotations load-cspec` is
  rerun. ERepo dev 3-class agreement 0.5376 to 0.5472 (n 3,620).
- PVS1 strengths from the ClinGen specifications
  (docs/ACMG.md#clingen-vcep-specifications-cspec). 151 hand-read
  `pvs1_strength` entries of `annotations/cspec_curated.json`, from 43
  specifications, give the strength a spec states for a tree leaf, exon,
  codon range or stop read-through on the MANE Select transcript (RPGR
  ORF15 NF3: Strong to full PVS1; HNF1A IC2 and its start-codon exon;
  CDKL5 read-through frameshifts full PVS1; PIK3R1 exons 1-7 no PVS1;
  RPE65, IDUA, ...); each carries its quote and text sha256 like the other
  curated rows. Rules are tried most specific first, then by rule id; the
  loader refuses two equal-rank rules of one spec that can meet with
  different outcomes. Where the tree stopped for a missing ClinVar or
  gnomAD table, the spec's outcome applies when every leaf it could still
  reach gets a rule with that one outcome.
  The PVS1 record keeps the tree's leaf and adds `inputs.cspec_pvs1`
  (spec, rule, matched leaf / exon / codons / read-through, outcome, the
  tree's own met and strength); the registry's strength fields do not cap
  it again. `annotations load-cspec` again loads them. Dev ERepo 3-class
  agreement 0.5376 to 0.5812 (BENCHMARK.md).
- PM3 from read-backed phase (docs/ACMG.md#pm3-and-phase). On the
  compound-het phase path PM3's partners are the `cli/comphet.py` pair
  verdicts `db trio --phase` prints, cis pairs included: trans by
  transmission or by read-backed phase is confirmed in trans (a read-backed
  pair an affected or unknown-affection parent carries whole, capped at
  `probable`, too), statistical trans is phase unknown (points in a
  singleton only), and a cis pair (read-backed or statistical), a conflict
  and a pair an unaffected parent carries whole (`segregation_conflict`,
  T04) are listed with 0 points. Pairs only phase proves (T18: a variant
  both parents carry, an affected mother; T06: a de novo partner; T14: a
  parental call that fails GQ) now earn PM3; a daughter's non-PAR chrX
  pairs count too. Partner readings gain `basis`, `confidence` and
  `phase_flags`, and their `phase` takes five values on the phase path
  (`trans_confirmed`, `unknown`, `cis`, `conflict`,
  `segregation_conflict`; two before); the PM3 `rule` gains a
  phase-path sentence. SVI points, caps and the PM2 condition do
  not change. `db evidence` takes the `db trio` phase options (`--phase`,
  `--min-phase-pq`, ...); `db rank` prints each pair candidate's PM3
  record as `variants[].pm3`, outside the score; `db case` reads the pairs
  its rank judged, so a singleton case now scores PM3 from phase. A store
  without phase data, and `--phase off`, print what they printed before,
  byte for byte.
- `db trio --mosaic-chrx` extends the mosaic model to chrX
  (docs/TRIO.md#chrx---mosaic-chrx). PAR, and a female proband's non-PAR X,
  read as the autosomes. A male proband's non-PAR X reads a hemizygous
  call: stored gt 1 or 2, AB from `--mosaic-min-ab` to the new
  `--mosaic-male-max-ab` (0.8), the mother's 0/0 as the only parent
  evidence, the father annotated (`father_flag`). Under `--no-x-guard` a
  male gt 1 call is read below the ceiling, so it is listed by de novo or
  mosaic, never both. Non-PAR X of a proband of
  unknown or conflicting sex is skipped and counted (`sex_unknown`). Each
  candidate gains `region`, `ploidy_model` and `father_flag`; the model
  block gains `chrx` (build, proband sex, per-region counts, skipped
  counts). Off by default: a run without it and without a preset prints
  what it printed before, byte for byte. New preset keys `mosaic_chrx` and
  `mosaic_male_max_ab`, which a preset run's `preset.resolved` now lists.
  `mosaic-screen` is unchanged (revision 1, autosomes only).
- Read-backed phase on chrX (docs/PHASE.md#chromosome-x). On the phase
  path of `db trio` a daughter's non-PAR X compound-het pairs get the
  autosomal verdict under the X model's gates (the father's hemizygous X
  as the transmission witness): `models.xlinked.genes` entries gain the
  keys of a `models.comphet` gene (`relation`, `confidence`, `basis`,
  `pairs`, ...), and a gene only phase finds is listed with empty halves.
  PAR pairs, son or daughter, are judged with the autosomes under
  `models.comphet`. `db rank` reads `xlinked_comphet` pairs under the
  `comphet` rule (a cis or unknown pair is no pair; the `phase` object is
  filled in place of null) and judges a female singleton's non-PAR X hets
  (`comphet_phased`). On a store with phase data `models.comphet` lists
  PAR pairs and drops the `non_autosomal_skipped` note when every
  non-autosomal candidate is a PAR call. A son's non-PAR X, `--phase
  off`, and a run on a store without phase and with no typed phase option
  print what they printed before; a typed phase option on such a store
  adds the keys.
- `db rank` reads the proband's read-backed phase for compound het
  (docs/RANK.md#phase), with the verdict of `db trio --phase`
  (cli/comphet.py) and its options (`--phase auto|read-backed|off`,
  `--min-phase-pq`, `--comphet-unphased`, `--max-gene-variants`,
  `--stat-min-ac`, `--close-bp`, `--phaser-pedigree-aware`; registered as
  `RANK_KEYS` in cli/filter_registry.py, typed > preset > default). Trio: a
  pair the verdict calls cis is never ranked as a pair, a pair only phase
  resolves (a variant both parents carry, a de novo partner) is, and a
  conflict keeps its flag. Singleton: a pair in trans at confirmed or
  probable is the new model `comphet_phased` (it reads the
  `seg_comphet_unphased` weight; rank_weights_v1 is unchanged), a cis pair
  is dropped, the rest stays `comphet_unphased`. On the phase path the JSON
  adds a top-level `phase` block and a `phase` object (relation,
  confidence, basis, flags) on every pair entry, and the TSV a last `phase`
  column. A store without phase data, or `--phase off`, prints what `db
  rank` printed before, byte for byte. `db case create` and `db case
  reanalyze` run that rank, so a case on a phased store stores the
  `phase` block and the phased pairs; the first reanalysis of an older
  case over a phased store lists those pairs as changes (docs/CASE.md).
  A singleton gene with a pair proven in trans is one `comphet_phased`
  entry, with no second `comphet_unphased` entry for its other hets. A
  trio gene whose pair list `db trio` cut at `--max-gene-variants` gets a
  note. Through the web and MCP, `max_gene_variants` is capped at 200 and
  an HPO list at 500 terms.
- Web: `/api/trio?category=comphet` takes the phase keys and, on the phase
  path, returns the `phase` block, `count_by_confidence` and one `pairs`
  row per listed pair; the Trio tab has a *phase* menu and a pair table.
  New `POST /api/rank` (the `db rank` JSON on a read-only session, the MCP
  tool's input checks) and a *Rank* tab with a phase column
  (docs/WEB.md).
- MCP: `rank_candidates` takes the phase parameters, checked as the CLI
  checks them (docs/MCP.md).

- `vcfclick liftover` (docs/LIFTOVER.md): a GRCh37 (hg19, b37) VCF to
  GRCh38 offline, through a UCSC chain file the user supplies (plain or
  gzip, parsed in pure Python, errors name the line, sha256 recorded) and
  an indexed GRCh38 FASTA. A record lifts only when every base it needs
  (core REF, an indel's junction bases) lies in one ungapped block of one
  chain and its REF equals the FASTA; minus-strand records are
  reverse-complemented and indels re-anchored from the FASTA. Rejections
  carry one of ten reason codes (`unmapped`, `spans_gap`, `ambiguous`,
  `ref_mismatch`, `ref_alt_swap`, ...); stdout prints totals per reason
  only, rejected records go only to `--reject`. The output is sorted
  (`bcftools sort`), bgzipped and tabix-indexed with GRCh38 `##contig`
  lines and a `##vcfclick_liftover` line; files are owner-only and refused
  inside a git checkout without `--force`. A GRCh38 header and
  multi-allelic input are refused; an undetected build needs
  `--assume-grch37`. `--format json` prints a byte-stable summary. The
  work directory beside `-o` (a plaintext copy of the case) is removed on
  SIGTERM and SIGHUP too, and a killed run's directory is removed by the
  next run; a body that does not decode stops with the line number only.
- `benchmark-emedgene run --chain FILE --fasta GRCh38.fa` lifts GRCh37
  cases to GRCh38 (docs/BENCHMARK.md#grch37-hg19-cases): column maps with
  `build = "GRCh37"`, a manifest `build` field (or the VCF header's
  contig lengths), VCF cases lifted before ingest, truth variants and
  export rows lifted with the same rule. An export row that does not lift
  keeps its Emedgene rank and its place; a truth that does not lift, or
  whose VCF record the liftover rejects, makes the case `truth_unlifted`
  for both tools. More than 10% of a VCF's records or an export's rows
  not lifted (a wrong chain, FASTA or build) excludes the case from both
  tools (`vcf_unlifted_share`, `export_unlifted_share`); a GRCh37 case
  with a non-GRCh37 column map is counted in `warnings.build_mismatch`.
  A `db` case must be GRCh38. The report's `liftover` block records the
  chain sha256 and the totals per side.
- `vcfclick benchmark-emedgene` (docs/BENCHMARK.md#head-to-head-with-emedgene):
  `db rank` against an Emedgene export on the same solved cases. A manifest
  (TSV or JSON) names each case's database + proband or VCF (+ PED), HPO
  terms, causal variants and/or genes, and export; a TOML column map
  (`examples/emedgene-column-map.example.toml`) names the export's columns
  (split chrom/pos/ref/alt or one variant column, rank or row order).
  Variants match after chr-prefix normalisation and trimming (left-aligned
  with `--fasta`), genes through the HGNC aliases. The report gives
  top-1/5/10/20 and the median rank for both tools at variant and gene
  level, the paired top-10 table with an exact McNemar p, Wilson 95%
  intervals, by family kind, pessimistic ties, and the cases a tool could
  not run by reason; it records the vcfclick version, the preset
  fingerprint and the annotation releases, and its JSON is byte-stable.
  Stdout and the report carry totals only; case ids, genes and variants go
  only to `--per-case`. `inspect` prints column names and the row count.
  No network call. A report inside a git checkout is refused without
  `--force`. GRCh37 exports are lifted with `--chain` (below), refused
  without it; XLSX is
  refused (openpyxl is not a dependency; save as CSV or TSV). A VCF case
  with a PED is ingested with `--keep-reference`; the report counts the
  `db rank` models that could not run and the cases whose HPO terms were
  dropped. One counting rule for both tools: an item on the truth's own
  export row or `db rank` candidate (a co-listed gene, a compound-het
  partner) is no competitor; gene cells split on `,;|` and keep HGNC-like
  words; vcfclick ties only on equal unrounded scores. More than 5%
  unparsed ranks or variants fail a case (`export_rank_unreadable`,
  `export_variant_unreadable`); a comma rank does not parse; a
  multi-allelic alt lists each allele; stdout prints the unparsed counts
  and warns on a rank against the row order and on no export variant among
  the `db rank` candidates. Medians cap both tools at `--rank-limit`. The
  report adds the git commit, the weights record, one digest of every
  case's inputs (per-file hashes in `--per-case`) and
  `not_run.by_declared_family`. The checkout guard resolves symlinks;
  SIGTERM and SIGHUP remove the temporary scratch home.
- `db rank --format json`: each candidate has `tie_group`, the rank of the
  first candidate with the same unrounded score.

- `db compare` (docs/COMPARE.md): label 2 to 32 samples of one ingestion
  affected / unaffected / compare, optionally in up to 8 groups, and get
  each variant's class (`shared`, `excluded_by_unaffected`, `near_shared`,
  `private`, `partial`, `other`), a status for shared rows (`consistent`,
  `consistent_inferred`, `compatible`), one call per labelled sample, the
  filter funnel, the carrier-pattern table, callability QC, identity
  against the pedigree and `--explain` per locus. Reference is read from
  absence only with `--calling joint` (or `--absent called`). Filter
  options come from the preset registry (`--preset` works); new preset keys
  `model`, `min_affected`, `min_groups`, `group_by`, `max_other_alleles`,
  `panel_mode`, `min_status`. `--write-compare-file` / `--compare-file`
  keep a run's labels and options (`$VCFCLICK_HOME/compare/<db>/`), with
  unknown keys kept on a round trip. `POST /api/compare` and the MCP
  `compare` tool return the same JSON, read-only. In a cohort under 50
  samples whose INFO/AF cannot be checked, the default `--max-af` is not
  applied (`af_unverified_small_cohort`).
- `db compare` gene level and reporting (docs/COMPARE.md): `--level gene`
  with `--model any|recessive|comphet` and the `genes` view (gene length,
  variants per kb, qualifying groups and samples; blocked with the new
  `needs_rarity_filter` reason when no rarity filter ran); comphet needs the
  same pair in each qualifying sample of a group and reads read-backed
  phase (`genotypes.alt_hap`) when the database has it. `--view flagged`
  lists ClinVar P/LP variants (2 review stars, `--rescue-min-stars`) an
  affected sample carries, whatever gate dropped them (`needs_clinvar`
  without ClinVar; `too_many_variants` on a web or MCP session past
  `--max-sql-rows`, the other views still returned). `--explain-gene`,
  `--since` (against the run a compare file saves), `--tag` / `--untag`
  (the compare file's shortlist) and `--format html`. New preset keys `level`, `rescue_min_stars`; new
  built-ins `compare-gene-level-unrelated`, `compare-comphet-gene`,
  `compare-known-pathogenic` (`db compare` only).
- `db compare --view phenotype` (docs/COMPARE.md#phenotype-view-phenotype):
  every listed class ranked by the HPO match of its gene, with the
  `db trio --hpo` scorer (ic) and term check. `--hpo`, `--hpo-file`,
  `--hpo-min` (alias `--hpo-min-score`); without them the affected
  samples' `hpo_terms` of the compare file are the query, and each such
  sample gets its own score (`per_sample`). `moi_compatible` reads the
  gene's modes in `gene_disease`: a single het in a recessive-only gene
  ranks after the compatible matches, never dropped. New blocked reasons `needs_hpo` and
  `needs_hpo_terms`; past `--max-sql-rows` the view is blocked as
  `too_many_variants` when it runs beside another view, and refuses only
  `--view phenotype`. A row no affected sample carries is
  `no_affected_carrier` (null). `POST /api/compare` and the MCP `compare` tool take
  `hpo_terms` and `hpo_min_score`.
- Read-backed phase for compound het (docs/PHASE.md). A nullable
  `genotypes.alt_hap` column (1 or 2: the haplotype carrying the ALT of
  a phased diploid het) is filled at ingest by `db ingest --phasing
  auto|statistical|off` (default `auto`: calls with a FORMAT/PS phase set;
  nothing when the header declares GATK PGT/PID/HP); older databases gain
  it on their next ingest, old rows NULL. `db trio --phase
  auto|read-backed|off` gives each compound-het pair a relation (`trans`,
  `cis`, `unknown`), a confidence (`confirmed`, `probable`, `possible`), a
  basis, and `conflict` / `parent_carries_pair` / `segregation_conflict`
  flags; every gene the transmission-only model lists stays listed. New
  registered keys (owner Ph): `phase`, `min_phase_pq`, `comphet_unphased`,
  `max_gene_variants`, `stat_min_ac`, `close_bp`, `phaser_pedigree_aware`
  (not presettable). Without phase data in the proband, or with
  `--phase off`, `db trio` output is unchanged. `db phase` summarises the
  phase per sample and the block-parity concordance per trio child.
  Dumps and bundles carry `alt_hap`; an older vcfclick refuses them.
  `db evidence` / `db acmg` run the phase path for a phased proband, and
  PM3 drops an in-trans partner whose pair phase reports as cis or a
  conflict. `db ingest-batch --phasing` sets the policy for every file.
  Under `--funnel`, the comphet count is the phase path's, with a `note`.
- Mosaic de novo model (docs/TRIO.md#mosaic-de-novo): `db trio --category
  mosaic` lists proband het calls with a low allele balance
  (`--mosaic-min-ab` 0.05 up to, not including, `--min-ab`) whose parents'
  0/0 calls show no alt read, on autosomes, with read counts, a
  Clopper-Pearson bound on parental alt fraction, a germline-het binomial
  score (`p_het`), sibling carriers, warnings (`low_gq`, `strand_bias`,
  `weak_parent_evidence`, `sibling_germline`, ...) and a `qc` block with a
  contamination flag. It never overlaps the de novo list. Opt-in:
  `--category all` runs it only with `--mosaic`, which also adds `ab`,
  `p_het`, `siblings` and `warnings` (`skewed_het`, `shared_with_sibling`)
  to de novo candidates; a run without either is byte-identical. New gates
  `--mosaic-min-ab`, `--mosaic-max-ab`, `--mosaic-min-dp`,
  `--mosaic-min-alt`, `--mosaic-min-gq`, `--mosaic-parent-max-alt`,
  `--mosaic-parent-min-dp`, `--mosaic-parent-evidence ad|any`, all
  presettable. A model that cannot run says why (`blocked_reason`:
  `needs_parents`, `needs_keep_reference`, `needs_ad`, `needs_parent_ad`,
  `no_autosomes`). `/api/trio?category=mosaic` on the web UI and the MCP
  briefing name the model. The gate report of a mosaic-only run marks
  `--min-dp` and `--max-ab` `gate_not_applicable` (the model reads
  `--mosaic-min-dp` and uses `--min-ab` as its ceiling). Expect false
  positives; confirm orthogonally.
- New built-in preset `mosaic-screen` (revision 1, fingerprint
  2373e453910b): the mosaic model alone, with `pass_only`, `max_af` 0.001,
  `gnomad_max_af` 0.0001 and the mosaic gates at their defaults. The four
  existing built-ins are unchanged.
- `db trio --lineage` (docs/TRIO.md#grandparent-lineage): each dominant
  candidate and compound-het allele gains a `lineage` object naming the
  grandparent it came through (`confirmed`, `ambiguous`,
  `arose_in_parent_candidate`, `inconsistent`, `unknown`) when the pedigree
  declares sequenced grandparents. A grandparent 0/0 counts only with GQ >=
  `--lineage-min-gq` (30), DP >= `--lineage-min-dp` (20) and no alt read. A
  Mendelian-error check of the proband's and each parent's trio turns a
  `suspect` link's labels to `unknown`; a duo's labels are `unknown`
  (`other_parent_absent`). Candidate labels only: never PS2/PM6
  or PM3 evidence, and `db evidence` / `db rank` do not read them. Off by
  default; a run without the flag and without a preset is byte-identical.
  New preset keys `lineage`, `lineage_min_gq`, `lineage_min_dp`, which a
  preset run's `preset.resolved` now lists; the web and MCP trio routes do
  not compute lineage and add a `note` when a preset sets it.
- `db trio --funnel` and `db trio --near-miss N` (docs/PRESETS.md,
  "Diagnostics"): per model, the candidates left after each gate in the
  order the query applies them, ending at the model's count, plus the count
  of each model the category left out (`models_not_run`, also filled into
  `preset.models_not_run` under a preset); and up to N variants per row
  model and gate that fail that gate alone, SQL and gnomAD / scope gates
  together, with the observed and required value. New top-level `funnel`
  and `near_miss` JSON objects and a text block after the summary; a run
  without the flags is byte-identical. One statement per model for the
  funnel and one per row model for the near misses (cli/funnel.py), the
  same numbers on chDB and DuckDB.
- `vcfclick preset diff A B DBNAME --proband P | --family F [--format
  text|json] [--no-require-bound-gates]`: runs both presets on one
  database as `db trio --preset` runs each and lists, per model, the
  candidates only one keeps with the gates of the other preset that remove
  each (`model_not_run`, `comphet_partner` and `xlinked_gates` where no
  single gate does).
- Presets on the web UI and the MCP server, read-only
  (docs/PRESETS.md#on-the-web-and-over-mcp). Web: `GET /api/presets`
  (with problems) and `GET /api/presets/NAME`; `preset=NAME` on
  `/api/trio` and `/api/segregate`, whose response then carries the
  `preset`, `effective` and `scope` objects of `db trio --category MODEL`
  / `db segregate --format json`. The trio page gains a preset menu that
  fills the gate inputs, min / max allele-balance inputs, and *Download
  current gates as preset* (a file for `preset import`, built in the
  browser); it sends only the inputs you changed. MCP: `list_presets`,
  `get_preset`, `resolve_preset` (the `preset` object without data, the
  resolved values and a `vcfclick preset save` command line) and
  `preset` on `segregate`; the briefing tells the model to use a named
  preset, never invent a value and report name, revision, fingerprint,
  overridden keys, warnings and skipped keys. Names only (a path is
  refused before any file is read), the CLI's resolver, no
  `--preset-skip-unavailable`, no write route or tool. A preset's title
  (200 characters) and description (500) are cut, and `meta` and `x_`
  values left out, in the web and MCP list and show; the MCP tools mark
  that text as the author's. `require_bound=false` on `/api/trio`,
  `/api/segregate` and the MCP `segregate` tool is
  `--no-require-bound-gates`, so `strict-denovo` runs where a gate cannot
  bind; the page has a checkbox for it. An override outside the
  registry's range (`gene_flank`, `gnomad_max_af`, the X and posterior
  keys) is refused.

- The `preset` echo's `meta.approved_by` and `approved_on` are cut at 200
  characters (CLI, web and MCP).

- `/api/trio` and `/api/segregate` refuse a NaN or infinite filter value
  (`max_af: must be a finite number`); before, `/api/trio` failed with a
  generic error and `/api/segregate` ran with it.

- `db case report --summary [--endpoint URL] [--model NAME]
  [--allow-remote-endpoint]` (docs/CASE.md): a short summary block from a
  local model on an OpenAI-compatible endpoint (default Ollama at
  `http://localhost:11434/v1`, `VCFCLICK_LLM_ENDPOINT` /
  `VCFCLICK_LLM_MODEL`). Loopback only unless `--allow-remote-endpoint`
  (warns); no hosted fallback, no API key, proxies ignored. The model
  writes from a facts sheet (ranked candidates, evidence items, ACMG
  results, curator classifications, cached PMIDs) and cites fact IDs; a
  verifier drops a sentence that is uncited, cites an unknown ID or PMID,
  or states a number, date, gene, HGVS name, rsID, ACMG criterion or
  criterion status its cited facts do not hold (a claimed 0 needs an
  exact 0; a rank needs a cited rank), and a second, separate pass
  rechecks what ships. The prompt, model id, model digest (Ollama
  `/api/tags`), endpoint, raw response and verifier result are stored
  beside the report, mode 0600 (`summary.json` in the case directory,
  refused on a finalized case, or `FILE.summary.json` with `-o`). The rest of the report, the case file
  and `db rank` / `db evidence` JSON are byte-identical with and without
  it. Refused when the database, case directory or `VCFCLICK_HOME`
  resolves under a clinical root (`VCFCLICK_CLINICAL_ROOTS`, or
  `clinical_roots` in `~/.vcfclick/config.toml`,
  `$VCFCLICK_HOME/config.toml` or `VCFCLICK_CONFIG`; a missing
  `VCFCLICK_CONFIG` file or a relative root stops the run).
  `chat_completion` refuses a host that is not loopback unless its caller
  passes `allow_remote`.
  `vcfclick_web/llm.py` gains the local-model adapter, separate from the
  NL-to-SQL path.

- `annotations fetch-literature` (docs/LITERATURE.md): PMIDs, titles,
  years and journals per gene symbol (NCBI PubTator3) or rsID / HGVS
  (NCBI LitVar2) into new annotation store tables `literature_cache` and
  `literature_queries`; no abstracts. Off by default. It prints every
  identifier before it is sent, refuses anything that is not a gene
  symbol, rsID or HGVS string, and never sends sample ids, case names,
  HPO terms or genotypes. Gene symbols (and HGVS genes) must be in the
  store's gene table when one is loaded; without one an `@FILE` needs
  `--allow-unchecked-genes`. An HGVS string needs a gene or an accession,
  and a LitVar2 hit must name the gene and spell the same change.
  Redirects are followed only to https on www.ncbi.nlm.nih.gov.
  `--from-case DB NAME` sends the gene symbols of a case's top
  candidates, and their HGVS only with `--case-variants`. 3
  requests per second, retries on 429 and 5xx, cache hits skip the
  network unless `--refresh`, `--offline` and `--dry-run` send nothing.
  Each fetch writes `pubtator3` / `litvar2` annotation_sources rows
  (release = fetch date); `db rank`, `db evidence` and case runs leave
  those rows out of their source lists, so a fetch changes none of their
  JSON. MCP tool `fetch_citations` reads the cache only.
- `db case create|show|list|tag|finalize|report` (docs/CASE.md): a saved
  case per proband under `$VCFCLICK_HOME/cases/<db>/<case>/`, outside the
  cohort tables. A run stores the `db rank` list, the evidence and ACMG
  criteria of every ranked variant, the resolved HPO terms with weights and
  term check, the preset name and fingerprint, an annotation_sources
  snapshot and the versions; a rerun adds a run. An append-only,
  hash-chained classification log records tags, curator classes, criterion
  overrides (points and class recomputed, before and after) and notes;
  `finalize` makes the case read-only. `report --format md|html|json` is
  template text, byte-stable for a given case. Read-only case pages in
  `vcfclick web` and the MCP tool `case_show`.
- `db case reanalyze` (docs/CASE.md): reruns a case's latest run on the
  current annotation store and lists new top-10 entries, rank moves of
  more than 5 places, top-10 candidates the rerun no longer lists, ACMG
  points or class changes and ClinVar assertion changes. Each change is traced to the source releases that differ
  between the two runs' annotation_sources snapshots; a change none
  explains is reported as untraced. `--save` appends a run and refuses
  on a finalized case. Every run now saves the proband's calls with a P/LP
  ClinVar record (`clinvar_plp`), matched in any contig spelling.
- `--internal-frequency` on `db case create` and `reanalyze`: the allele
  frequency across the database's own ingestions, family left out, for
  BA1 and BS1 at 1,000 or more individuals; below that it is reported as
  not evaluable with the count.
- `db rank` (docs/RANK.md): one ranked list of a proband's candidates
  from a plain VCF, singleton or trio, with HPO terms. Seven components
  (phenotype likelihood ratio, mode-of-inheritance fit, variant prior,
  segregation, parentage, call quality, ACMG points) combined with the
  shipped open-source weights `cli/rank_weights_v1.json`, fit on the
  train split of the rank benchmark. Tiers (1-10 `most_likely`, 11-50
  `candidates`), `--mode focused|discovery`, compound-het pairs as one
  entry, and an evidence graph per candidate with source and release on
  each edge. MCP tool `rank_candidates`. `benchmark-rank collect`,
  `features`, `fit` and `score` run its benchmark (docs/BENCHMARK.md
  "db rank (M11)"): held-out top-10 88.9% singleton and 99.3% trio
  against 35.8% / 36.2% for the M4 gene-level Resnik baseline (1,000
  gene-stratified cases, leave-publication-out with exactMatch twins on
  the phenotype and the gene-disease features; public literature cases,
  not diagnostic yield). The X-linked model's female compound hets rank
  as `xlinked_comphet` against the X-linked modes. Evidence-graph edges
  always carry a string release, and a disease reached through an
  exactMatch twin keeps its gene edge (`via`).
- `Corpus.patched_many` and `World.twins`: the leave-out can also drop
  the MONDO and ORPHA exactMatch twins of the case disease.
- HPO term check (`annotations/hpo_check.py`, docs/PHENOTYPE.md section 6).
  `annotations load-hpo-ontology` also stores hp.obo's alt_id, obsolete,
  replaced_by and consider ids in the new `hpo_term_map` table (additive;
  same `hpo_ontology` provenance row; reload hp.obo to fill it in an older
  store). `annotations hpo-check TERMS|@FILE [--format tsv|json]` gives each
  term a status (current, alt_id, replaced, obsolete, unknown,
  not_phenotype, invalid, unchecked), the id it is scored as, its name and a
  summary; names may follow the ids; exit 0 always. `db trio --hpo` (every
  method, with `--hpo-exclude` and `--hpo-weight`), `annotations
  hpo-diseases` and `benchmark-rank hpo-only` map alt_id and replaced ids to
  the live id and drop obsolete-without-replacement, unknown and
  non-phenotype terms (mode of inheritance, onset), one stderr warning per
  term; a `term_check` key appears in their JSON only when a term changed,
  so the JSON of a query of current terms is byte-identical.
  `benchmark-rank hpo-only --no-map-terms` turns the mapping off.
- Disease-level phenotype similarity (`annotations/phenosim.py`,
  docs/PHENOTYPE.md section 5): information content over the diseases of
  `disease_terms`, a frequency-weighted Resnik best-match average and a
  LIRICAL-style likelihood ratio per disease (Robinson et al. 2020; the
  constants of LIRICAL v2.4.2 and phenol v2.1.6), with negated terms and
  per-term weights. `annotations build-disease-ic` stores IC and background
  frequency in the new `disease_ic` table with a provenance row that goes
  stale when an input is reloaded. `annotations hpo-diseases TERMS` ranks
  diseases (LR, BMA, matched and unmatched terms, genes). `db trio
  --hpo-method disease` scores a gene by its best disease and adds
  `best_disease`, `matched_terms` and `unmatched_terms`; `--hpo-weight
  HP:x=W` and `--hpo-exclude HP:x` go with it and are never preset. The
  `ic` and `resnik` JSON is unchanged. The new commands print the HPO
  attribution line.
- `benchmark-rank hpo-only`: HPO-only gene ranking of the rank-benchmark
  cases among every gene with a gene_disease row, gene-level `ic` /
  `resnik` against disease-level `bma` / `lr`, with leave-publication-out
  (docs/BENCHMARK.md "HPO-only ranking").
- `benchmark/rank/phenosim_oracle.py`: loads a synthetic ontology,
  disease_terms and gene_disease TSVs into a scratch store and prints
  every disease's and gene's scores as JSON, for independent checks.

- `annotations load-cspec` loads the Released ClinGen VCEP specifications
  of the CSpec registry (cspec.genome.network; CC0 1.0) into `cspec_specs`
  and `cspec_rules`: applicability and strengths from the registry's
  fields, and 655 hand-read thresholds of 122 specifications from
  `annotations/cspec_curated.json` (BA1 / BS1 / PM2 cut-offs, PP3 / BP4
  predictor bands, SpliceAI cut-offs, PM1 residues, PP2 / BP1), each with
  its quote and the sha256 of the text it was read from; an entry whose
  text changed loads as `auto` and drives nothing, and such a snapshot is
  refused (the store unchanged) unless `--allow-stale`. `--dir` loads a
  saved snapshot, `--save` keeps a fetched one. An evidence document in
  which a spec was applied lists the `cspec` source and its attribution
  line; benchmark predictions record `predictor_columns` (rows with a
  score per predictor column of the store).
- `db evidence --acmg` applies the specification of a variant's gene
  (docs/ACMG.md "ClinGen VCEP specifications"): spec cut-offs for BA1,
  BS1 (with BS1 Supporting) and PM2 (its own cut-off and allowed allele
  count), the strengths the spec lists for every criterion (PVS1
  included), criteria it does not use set `not_met`, PM1 residues, PP2 /
  BP1, per-gene SpliceAI cut-offs, predictor bands for the run's primary
  predictor, and PP4 at the spec's strength. `--acmg-generic` (benchmark:
  `VCFCLICK_ACMG_GENERIC=1`) applies the generic rules only. Evidence
  schema 1.7 adds `acmg.cspec`, `inputs.cspec`, and `acmg_generic` /
  `cspec` in `acmg.settings`.

- `db evidence --acmg-predictor alphamissense|revel|bayesdel|cadd`
  (default alphamissense) names the one primary predictor of PP3 and BP4;
  it sets `--predictor` and a different `--predictor` is refused. The
  benchmark classifier reads `VCFCLICK_ACMG_PREDICTOR`.
- Splice criteria after Walker 2023 (Am J Hum Genet 110:1046): PP3 from
  SpliceAI >= 0.2 and BP4 from SpliceAI <= 0.1 for variants that are not
  missense; PP3 takes the missense band or SpliceAI, never both; a missense
  BP4 is withdrawn when SpliceAI is above 0.1; new BP7 for synonymous
  variants away from exon edges and intronic variants at or beyond +7/-21
  with SpliceAI <= 0.1. Without a SpliceAI score these routes are
  `not_evaluable`; missense records without SpliceAI are unchanged.
  BP7 reads a transcript of the variant's own gene (`not_evaluable` when
  overlapping genes remain and no canonical consequence entry picks one),
  and a synonymous term after `splice_region_variant` still counts.
- `apply_caps` withdraws a splice-route PP3 when PVS1 is met on a +/-1,2
  splice leaf (Walker 2023), and caps PP3 plus PM1 at 4 points (Pejaver
  2022), keyed on the code names. Evidence schema 1.6.
- The `vcfclick-acmg` benchmark classifier passes each allele's missense
  status from the consequence-step rows to the INSILICO items, so a
  non-missense allele gets no missense band.
- `db evidence --acmg` evaluates the protein criteria (`cli/acmg_protein.py`,
  docs/ACMG.md "Protein criteria"): PS1 and PM5 compare the variant's
  amino acid change, translated from `--fasta` on the MANE Select codon,
  with the >= 2-star P/LP ClinVar SNVs of the same M2 codon key (Strong /
  Moderate for a Pathogenic comparator, Moderate / Supporting for a Likely
  pathogenic one; SpliceAI >= 0.2 checked when loaded); PM4 (stop_lost, or
  an in-frame indel outside the repeat mask) and BP3 (an in-frame indel in
  a repeat, outside a domain); PM1 from a CSpec hotspot or the user's
  domain BED only, with PP3 plus PM1 capped at 4 points; PP2 and BP1 off
  unless a CSpec enables them. Evidence schema 1.6.
- `annotations load-repeats` (UCSC simpleRepeat or RepeatMasker table, or
  a BED; research use, redistribution `no`) and `annotations load-domains`
  (the user's domain BED) fill the new tables `repeat_regions` and
  `protein_domains`.
- `VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=1` leaves ClinVar
  expert-panel records out of the benchmark's PS1 / PM5 comparators.
- `VCFCLICK_ACMG_SKIP_CRITERIA` (codes, or `m9b`) leaves criteria out of a
  `benchmark-acmg` run (`settings.skip_criteria` in predictions.json): the
  baseline of the "without" agreement figures in docs/BENCHMARK.md. The
  real-data golden test now pins the PS1 / PM5 / PM4 / BP3 blocks and the
  ERepo 3-class agreement as well as PVS1.
- Protein-criteria review fixes: PM5 counts beside a same-change
  comparator when a CSpec switches PS1 off; PM5, like PS1, is not met at
  SpliceAI >= 0.2 (the Richards 2015 caveat of both codes); PM4, BP3, PM1,
  PP2 and BP1 read a consequence term only on the MANE transcript
  (`not_evaluable` when the term is on another transcript only); an
  insertion anchored on a repeat's last base is outside the repeat; a
  BED12 with numeric contigs is no longer read as RepeatMasker, and
  `load-domains` reads BED rows only. Held-out PM4: 37 false positives
  (38 before). The held-out PVS1 figures are labelled post-fix in
  docs/BENCHMARK.md: the in-frame fix followed the held-out error list.
- `db evidence --acmg --evidence-file TSV`: user-asserted PS3, BS3, PS4
  and PP4, one row per observation with PMIDs (required; a row without one
  is refused with its line number), assessor and date. PS3/BS3 strength
  from the OddsPath (Brnich 2020 Table 3; BS3 at most Strong), PS4 from a
  case-control OR > 5 with CI above 1 (Strong) or >= 2 probands absent
  from controls (Moderate, Richards 2015), PP4 Supporting. PP4 is not
  applied when PS2/PM6 used the same phenotype assessment
  (`--acmg-phenotype-assessment` names the fit's). Biesecker 2024 Table 2
  points are recorded as context, never scored. Two rows of one PMID with
  different values are two observations; only a row with the same values
  is a repeat. File variants that match no variant of the run are listed
  in `acmg.unmatched_evidence` and warned. Evidence schema 1.6.

- Gene-file column `reduced_penetrance`: PP1 counts affected carriers'
  meioses only (Jarvik and Browning 2016 affected-only counting) and reads
  each sibship again with `db segregate` tolerating unaffected carriers
  (`inputs.sibships[].hits_rp`). Unaffected relatives are not informative.
  BS4 never counts an unaffected carrier against the variant (it reads
  affected relatives only, with or without the flag). Without the column
  PP1 is unchanged.
- `db evidence --acmg-pvs1-exclude-expert-panel` (off by default) leaves
  ClinVar records reviewed by an expert panel or a practice guideline out
  of PVS1's >= 2 ClinVar LoF mechanism count, its critical-region proxy
  and the IC2 upstream check. The benchmark sets it with
  `VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1`; `VCFCLICK_ACMG_PVS1_CRITICAL_MIN`
  sets the critical-region count for an evaluation run.
- `db segregate --format json` candidates gain `n_informative_affected`
  (the affected children among the informative meioses).
- `predictor_scores.score_rule` ({source: `mane` | `max`}) for alleles a
  file scores more than once; added to an existing store by the usual
  `ALTER TABLE ADD COLUMN`. `annotations load-predictor` reports how many
  duplicate alleles kept the MANE Select row and how many of those differ
  from the highest score.
- docs/ACMG.md "Decisions" records the choices of 2026-12-17 (PM2 at
  BS1/10 until M9, `lof_mechanism` false as `not_met`, the one-sided M6
  calibration check, AlphaMissense recorded as CC BY 4.0, the bundle strip
  failing closed).

- `db evidence --acmg` evaluates PVS1 with the Abou Tayoun 2018 decision
  tree (leaves NF1-NF6, SS1-SS10, IC1-IC3) on the MANE Select transcript,
  else the transcript bcftools csq reported, and stores the evidence path
  (each node, its question, answer and inputs) in the record. LoF
  mechanism: ClinGen HI 3 or 30, a new gene-file column `lof_mechanism`,
  or two ClinVar 2-star P/LP LoF variants in the gene; without one PVS1 is
  `not_evaluable`, never stepped down; LOEUF is context only. New
  `--fasta` (indexed FASTA, plain or bgzip) gives a frameshift's or a
  skipped exon's new stop codon and a start-lost variant's next in-frame
  Met; without it those nodes are `not_evaluable`. Single- and multi-exon
  deletions are `not_evaluable` (out of scope). The transcript lookup
  matches `17` and `chr17` alike; a contig with no transcripts, or one the
  FASTA lacks, makes that variant `not_evaluable` without stopping the
  run. IC1 reads only the gene's own MANE transcripts.
  Evidence schema 1.4: `acmg.settings.fasta`,
  `acmg.settings.pvs1_clinvar_mechanism` and the PVS1 record.
- `annotations/transcripts.py`: `transcript_models` and
  `positions_on_transcripts` give, in one batched join, each transcript's
  exons and CDS and a position's signed intronic distance, exon number and
  count, CDS position, CDS length and phase. `splice_site_distance` (and
  the MCP tool) keep their answers through the batched
  `splice_site_distances`.
- `benchmark-acmg run --classifier vcfclick-acmg` passes the run's
  `--fasta` and the consequence-step database to the engine; predictions
  gain `strengths` and a `pvs1` summary (leaf, transcript and how it was
  chosen, mechanism and its `mechanism_basis`), and the report gains
  `strength_agreement` (exact strength where truth and prediction are both
  met; an ERepo code without a suffix carries its default strength).
  `benchmark-acmg pvs1-cases` runs single PVS1 cases (GFF3, FASTA,
  variant, gene facts) through the engine and prints leaf, state and
  strength. `scripts/acmg_benchmark_store.sh` gains `load-pvs1` and
  `run-pvs1`. `VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0` closes PVS1's
  ClinVar mechanism route for an ablation run. A consequence-step
  database without exactly one truth ingest is refused.
- `db evidence --acmg` adds ACMG criterion records (BA1, BS1, PM2, BS2,
  PP3, BP4; PP5 and BP6 only with `--acmg-allow-pp5-bp6`), each `met`,
  `not_met` or `not_evaluable` with strength, points, inputs, missing
  input and its rule source; the Tavtigian 2020 point sum (not clamped)
  and class P / LP / VUS / LB / B, BA1 forcing B; and the ACMG 2015
  combining table as a cross-check with disagreements flagged. Every table
  and JSON output carries a research-preview banner. `--acmg-gene-file`
  takes per-gene BS1 (CSpec value or Whiffin 2017 inputs), BA1 and BS2
  parameters. PM2 needs gnomAD median depth >= 20 for an absent variant
  and its threshold is BS1's / 10, so PM2 and BS1 never both fire. New
  annotation table `acmg_ba1_exceptions` (Ghosh 2018 Table 1). Evidence
  schema 1.2: the `acmg` keys, written only with `--acmg`.
  `cli/acmg_criteria.py` is the criterion registry later rules extend.
  See `docs/ACMG.md`.
- `db evidence --acmg` evaluates the family criteria PS2 and PM6 (ClinGen
  SVI de novo v1.1 points: confirmed parentage from M3, both parents
  unaffected in the PED), PM3 (SVI PM3 v1.0 points: in trans from the
  `db trio` comphet pair, partner class from ClinVar or the cohort's
  INFO/CLNSIG, both variants meeting PM2), and PP1 and BS4 (Jarvik and
  Browning 2016 cut-offs on `db segregate` meioses over every sibship of
  the family; BS4 from a stored hom-ref call of an affected blood
  relative). New options `--acmg-phenotype-fit` (the phenotype fit the
  de novo points need) and `--acmg-segregation-file` (external
  segregation counts). Evidence schema 1.3: three keys added to
  `acmg.settings`. BS4 and PP1 count a carrier parent only where it could
  pass the variant on: any parent on autosomes and the chrX PAR, the
  mother (or the father to a daughter) on non-PAR chrX, the mother on
  chrM; chrY and ambiguous chrX bands are `not_evaluable`. PM3 scores a
  homozygous call only when it is diploid (a haploid ALT is stored as
  gt=2 too) and is `not_met` in a dominant gene. PP1 without a mode of
  inheritance reports the weaker of the dominant and recessive readings.
- `benchmark-acmg predict-families` runs `db evidence --acmg` on every
  synthetic family and scores PS2, PM6, PM3, PP1 and BS4; a family that
  crashed or timed out is counted under `errors`, not as TN or FN, and
  makes the command exit 1. The synthetic
  pedigrees now carry 2,000 background sites on chr1 to chr22, so M3
  parentage can confirm, and het calls inside the default AB gate.
- `benchmark-acmg run --classifier vcfclick-acmg` runs the ACMG engine on
  the ERepo truth set; the report gains `co_fires` (PM2+BS1, PM2+BA1),
  and `banner` when the predictions carry one (printed first, also by
  `score`). `scripts/acmg_benchmark_store.sh` builds the documented
  annotation store; an opt-in test pins the dev and held-out reports.
- A variant in several genes of `--acmg-gene-file` uses the gene with the
  highest BS1 threshold for BA1, BS1, PM2 and BS2 and lists every gene in
  the record inputs; a gene BA1 is never below its BS1 threshold.
- `vcfclick annotations load-predictor --source alphamissense|revel|
  bayesdel|cadd|spliceai [--file PATH] [--regions BED | --genes SYMBOLS]
  [--append]` loads predictor scores into the annotation store table
  `predictor_scores`, one column per source; a load leaves the other
  sources' columns alone. AlphaMissense (CC BY 4.0) downloads from Zenodo
  10813168 with a pinned sha256 (a `--file` with another hash records
  licence `LicenseRef-AlphaMissense-unverified`, redistribution `no`);
  REVEL, BayesDel, CADD and SpliceAI are
  read from your own file, print a non-commercial notice and record
  redistribution `no`. Indexed files read only the requested regions
  through tabix. The 71M AlphaMissense rows load in about 60 s in bounded
  memory. The store is GRCh38: a file whose name or header names GRCh37 /
  hg19, or a REVEL file with no `grch38_pos` column, is refused unless
  `--assume-grch38`. NaN and infinite cells are skipped. See
  `docs/PREDICTORS.md`.
- `db evidence` gains `INSILICO_PATHOGENIC` and `INSILICO_BENIGN` (schema
  1.1) and `--predictor` (default AlphaMissense): the primary predictor's
  score from `predictor_scores`, else from the cohort's dbNSFP-style INFO
  keys or CSQ / ANN fields, with its calibrated band (Pejaver 2022 for
  REVEL, BayesDel and CADD; Bergquist 2025 for AlphaMissense). No
  strength or points are set. A CADD score on an allele with no
  consequence entry is `not_evaluable` (missense status unknown). An
  AlphaMissense score read from the cohort is licensed
  `LicenseRef-cohort-annotation`, not CC BY 4.0.
- `python -m benchmark.predictor_calibration` checks the bands against
  ClinVar variants first submitted after 2020 (LR+ with a bootstrap
  interval) and spot-checks a loaded source against its file with a parser
  that shares no code with the loader.
- `vcfclick db evidence --proband ID [--variant CHROM:POS:REF:ALT]
  --format json|table` and the MCP tool `variant_evidence` list the
  evidence of each `db trio` candidate (default gates): one item per code
  (`INH_*`, `CALL_*`, `DENOVO_POSTERIOR`, `PARENTAGE`, `SEGREGATION`,
  `CSQ_*`, `POP_*`, `CLINVAR`, `GENE_*`, `PHENOTYPE`), each `met`,
  `not_met` or `not_evaluable` with the missing input named, and each with
  its source table, release and licence. The document has its own
  `schema_version` (1.0) and an `attribution` list (HPO, Orphanet, MONDO,
  GenCC, ClinGen, gnomAD, ClinVar, GENCODE). No ACMG criterion is decided.
  `db trio` output is unchanged. See `docs/EVIDENCE.md`.
- `vcfclick benchmark-acmg` scores ACMG criteria against public truth.
  `truth` builds a truth set from a ClinGen Evidence Repository export
  (CC0 1.0) and ClinVar 3- and 4-star records on a `bcftools norm`
  GRCh38 VCF, with a frozen 30% dev / 70% held-out split by gene (sha256
  of the symbol). `run` cuts the truth VCF to the chosen split, ingests it
  through `db ingest --csq-gff --fasta` into `acmg-<version>-<split>`,
  runs a classifier (built-in `echo-erepo` and `all-vus` stubs, a Python
  callable or any command writing `vcfclick.acmg-predictions/1` JSON) and
  reports precision and recall for BA1, BS1, PM2, PVS1, PP3, BP4, BP7,
  PM4, BP3, PM5 and PS1, by curation date before and after 2023-11-01,
  with frequency-driven disagreements counted apart. Counts are per
  record; the report gives distinct variants beside them. PP5 and BP6 are
  off.
  `families` writes 50 met and 50 not-met synthetic pedigrees each for
  PS2, PM6, PM3, PP1 and BS4; `score-families` scores them. See
  `docs/BENCHMARK.md`.
- `vcfclick benchmark-rank` measures how high `db trio` broad-first-pass,
  ordered by the `--hpo` gene score (ic and resnik), ranks the causal gene of
  Phenopacket Store cases (GRCh38 SNV/indel, split 70/30 by gene, held-out
  capped at 500) spiked by mode of inheritance into rotated 1000 Genomes
  exome backgrounds, as a trio and as a singleton. It reports top-1/5/10 by
  mode, method and MOI, and the cases whose background protein-altering rare
  count falls outside 100..500. Background INFO/AF is the highest 1000
  Genomes superpopulation AF (`--af-source popmax`, like a gnomAD grpmax
  gate). `pool`, `exome-bed`, `cases` and
  `background-csq` prepare the inputs; `scripts/fetch_1kgp_exome_background.sh`
  fetches the background; an Exomiser jar can be ranked on the same trios. A
  50-case chr22 smoke set runs on both backends against a golden file. The
  case's own gene is ranked, with the other genes at the causal site as
  competitors (`causal_gene_source` says when a symbol not in the gene
  table fell back to the site); each result names the `db trio` models that
  list every causal variant (`trio_causal_models`); a proband of unknown
  sex is written diploid on chrX, matching its PED sex 0. AD is spiked de
  novo only. See `docs/BENCHMARK.md#rank-benchmark`.
- `annotations load-gene-disease --source hpoa|gencc|clingen|orphanet` fills
  `gene_disease` (gene, disease id, mode of inheritance as AD, AR, XL, XLD,
  XLR, MT, SD, other or unknown, ClinGen validity class, raw values) and
  `disease_terms` (HPO term, frequency, onset, NOT) from HPO phenotype.hpoa
  and genes_to_disease.txt (user files), GenCC and ClinGen validity (CC0,
  downloaded) and Orphadata Science products 4 and 6 (CC BY 4.0,
  downloaded; a file without the CC-BY-4.0 licence element is refused).
  `--exclude-omim-derived` drops `OMIM:` disease rows. `annotations
  load-mondo-xref` loads the MONDO SSSOM mappings into `disease_xref`. Each
  file writes its own `annotation_sources` row. See `docs/SOURCES.md`.
- `db trio --parentage check|require` tests each declared parent against
  the proband with KING-robust kinship and IBS0 over the `db relatedness`
  markers (autosomal SNVs, PASS, cohort MAF >= 0.01), counted in one SQL
  query per trio. Each edge is `ok`, `fail` or `not_evaluable`, in a new
  top-level `parentage` object of the JSON (absent without the flag) and a
  `parentage:` text line; `require` exits with an error unless every edge
  is `ok`. Counts are cached per ingestion in `<db>/cache/parentage.json`.
  An edge is `ok` for IBS0 below 0.005 and kinship in (0.0884, 0.354]
  over markers from 10 or more autosomes; over fewer it is
  `not_evaluable`, and `parent_rule` keeps the rule's verdict.
  `scripts/validate_parentage.py` checks true and swapped parents on the
  20 1000 Genomes trios of `docs/VALIDATION.md` section 4 (chr22): 39 of
  40 true parents meet the rule, 0 of 760 swapped parents do, the numbers
  agree across backends, storage modes and `db relatedness`, at most
  0.27 s per check.
- `annotations load-dosage [--file PATH]` loads the ClinGen dosage
  sensitivity gene list into `gene_dosage` (HI and TS scores as ClinGen
  numbers them, 30 and 40 included; disease ids, PMIDs). ClinGen data are
  CC0, so the GRCh38 list is downloaded when `--file` is omitted.
  `annotations load-constraint --file PATH` loads gnomAD gene constraint
  (LOEUF, pLI, missense Z) into `gene_constraint`, one row per Ensembl gene
  from its MANE Select transcript, else its canonical one; v4.1.2 (with
  chrX and chrY) is the documented default, and the v4.1 file still loads. Nothing is fetched for constraint: the gnomAD terms name
  no licence for derived data. Both write an `annotation_sources` row. See
  `docs/SOURCES.md`.
- Annotation downloads check certificates against certifi's bundle when it
  is installed (`SSL_CERT_FILE` / `SSL_CERT_DIR` still win), so a Python
  whose OpenSSL bundle lacks GlobalSign Root R46 can reach the ClinGen FTP
  site.
- `db ingest --csq-gff FILE --fasta FILE` runs `bcftools csq` on the input
  before parsing, so the `consequences` table fills from `BCSQ` for an
  unannotated VCF, on the serial and parallel loaders. A GENCODE GFF3 is
  given the `biotype=` and gene `Name=` bcftools needs; a `chr` prefix that
  differs between VCF, GFF3 and FASTA is reconciled; MANE Select
  transcripts get `canonical = 1`. A VCF that already carries CSQ, ANN or
  BCSQ is refused. See `docs/CONSEQUENCES.md`.
- `python -m benchmark.csq_vep` compares the `--csq-gff` consequences with
  a VEP truth TSV on the MANE Select transcript (worst SO term and protein
  change, paths from `CSQ_VEP_*` environment variables). A 70-record HG002
  chr22 subset with VEP 113 truth is committed in `tests/fixtures/csq_vep`.
  The 98% term gate counts only pairs whose VEP term bcftools csq also
  defines; pairs with a VEP-only term (`splice_polypyrimidine_tract_variant`,
  `splice_donor_region_variant`, `splice_donor_5th_base_variant`,
  `incomplete_terminal_codon_variant`) are listed by term. HG002 chr22:
  480 / 480 terms, 441 / 447 protein changes.
- `db ingest --csq-gff` stops with an error when no VCF contig is in the
  GFF3 (checked before bcftools runs) or no record gets a `BCSQ` entry
  (other build, renamed contigs). Contigs the GFF3 lacks get a placeholder
  line in the GFF3 copy, so their records pass through unannotated on
  bcftools builds without `--allow mig` (1.22), and are named in one
  warning. A GFF3 whose seqids differ from the VCF's in a `chr` prefix is
  renamed to the VCF's style.
- `gnomad_af` gains `ac`, `an`, `nhomalt`, `faf95_grpmax` (v4
  `fafmax_faf95_max`), `filters` and `dataset`, read through an explicit
  INFO allowlist; SpliceAI, CADD, REVEL, Pangolin and phyloP INFO fields are
  never read. Multi-allelic records are split (they were skipped). Exomes
  and genomes load into one table: an allele in both keeps one whole row. A
  PASS row beats a row that fails a gnomAD filter, whatever the AF; between
  rows of the same filter status the higher AF wins, then the larger AN.
  `annotations load-gnomad --dataset`.
- `annotations load-coverage --file` loads a gnomAD coverage summary into
  `gnomad_coverage`, in 100-base bins (`--bin-size`) holding the lowest
  per-base median depth; `annotations.db.coverage_at` reads it.
- `clinvar_variants` gains `stars` (from `CLNREVSTAT`), `conflict`, `mc`,
  `n_submitters`, `last_evaluated` and a MANE Select `codon_key` for SNVs.
  `annotations load-clinvar --summary variant_summary.txt.gz` fills the
  submitter count and date. The MCP `clinvar_lookup` and `gnomad_lookup`
  tools return the new fields. Columns are NULL in an older store until the
  source is loaded again. See `docs/SOURCES.md`.

### Fixed

- A CSpec PVS1 strength rule that is not on the store's MANE Select model
  no longer falls back to the tree's strength without a sign. Two causes:
  rows stored before the transcript check (no `mane_select`), and a store
  whose GENCODE release is not v45 (another model version). The PVS1
  record adds `inputs.cspec_pvs1_skipped` (`kind`, `reason`). `db evidence
  --acmg` adds one note with counts and the reload command, plus
  `acmg.cspec_pvs1_skipped`. The `vcfclick-acmg` benchmark classifier
  adds `warnings`, which `benchmark-acmg run` / `score` print to stderr
  and keep in `report.json`. `annotations load-cspec` prints how many
  PVS1 strength rules are on a MANE Select model of the store and warns
  on the others. A run with nothing skipped is unchanged
  (docs/ACMG.md#clingen-vcep-specifications-cspec).
- CSpec PVS1 strength rules now carry the transcript their spec numbers
  on (`spec_transcript`) and the MANE Select model they run on
  (`mane_select`, `mane_refseq`; docs/ACMG.md#clingen-vcep-specifications-cspec).
  Their exons and codons had been guarded only by the MANE model's exon
  count and protein length. Of 152 rules from 43 specs, 141 stand (31
  specs on MANE Select, 9 on another version with the same exons and
  coding sequence, NF1's numberless start-codon rule), 8 are renumbered
  onto MANE Select (SLC9A6 GN033: exons 3, 10 to 4, 11, codons +10;
  UBE3A GN037: codons +20, exons 7, 8 to 9, 10) and 3 are dropped (GN033
  "up to p.A563" and its initiation-codon rule, GN037's initiation-codon
  rule). Two read-through rules the specs state are added (GN033
  Moderate, GN037 Very Strong): 151 rules ship. The loader refuses a
  rule without the transcript keys, or on
  another transcript without a `transcript_note`; a rule whose spec
  transcript the snapshot no longer names loads stale; a store whose MANE
  Select id or version differs applies none. Reload with `annotations
  load-cspec`. docs/BENCHMARK.md's CSpec table and its golden
  (`vcfclick_acmg_cspec_aac5c4c1ddb6.json`) move to truth aac5c4c1ddb6
  with default settings: ERepo 3-class held-out 0.5621, dev 0.5912
  (was 0.5516 / 0.5376 before the curated rules); every opt-in on is a
  separate labelled row (0.5851 / 0.6182).

- PVS1: an insertion between an exon's edge base and the intron next to
  it is read in the exon (a frameshift), no longer `not_evaluable` for a
  REF mismatch. On chrM the stop codons follow translation table 2 (TGA
  reads Trp, AGA / AGG stop), a CDS that polyadenylation completes is
  evaluated, and a gene with no MANE Select and no csq entry uses its one
  transcript at the position.
- `db trio --mosaic-chrx` lists a male proband's non-PAR X candidate whose
  father has no stored row at the site (a no-call or no row). The father
  was inner-joined, so such a site was dropped. The candidate reads
  `father_gt` -1 and `father_flag` `no_call`, and `models.mosaic.chrx`
  gains `father_no_call` (their count). Autosomes, PAR and a female
  proband's non-PAR X still need both parents' rows. A run without
  `--mosaic-chrx` is unchanged.

- `/api/trio` with a preset applies every gate the preset holds through
  the same `TrioAnalysis` as `db trio`: the gnomAD filter (the comphet
  path passed `gnomad_max_af=None`), a gene or region scope (the row
  models ran plain SQL with no Python post-filter) and the strictness
  gates, so the web keeps the candidates the CLI keeps. The X-linked
  model's `sql` field holds the scope its rows were found with.

- PVS1 no longer types an in-frame deletion or insertion as nonsense: the
  reference stop moves by length / 3 codons. Held-out PVS1 false positives
  70 -> 45, dev 15 -> 9 (docs/BENCHMARK.md tables rerun). PM4 is not
  combined with a met PVS1 (Abou Tayoun 2018).

- `annotations load-clinvar --keep-existing` skips alleles already stored
  instead of failing on the primary key.

- `annotations load-hpo-ontology` reads `is_a` lines with trailing OBO
  qualifiers (`is_a: HP:0030991 {xref="PMID:3972225"} ! ...`); hp.obo
  v2026-06-06 has 46 of them and was refused.
- `BCSQ` entries on the same transcript are stored as one row. bcftools
  csq writes a `splice_region` hit and the coding change of a transcript
  as two entries, so a MANE Select query returned two rows for the site and
  `worst_consequence` of one of them was `synonymous_variant` where VEP
  gives `splice_region_variant`. A `BCSQ` entry with no transcript
  (bcftools' intron and non-coding entries) now has `canonical` NULL, not 0.
- `annotation_sources` table in the annotation store: each of the 7
  loaders records its source's release, SPDX licence, redistribution flag
  (`allowed`, `attribution`, `no`), the sha256 of the file loaded, the load
  time and the vcfclick version. `vcfclick annotations sources [--format
  json]` lists the rows. Licences and their pages are in `docs/SOURCES.md`.
- An annotation store made by an older vcfclick gains declared columns it
  lacks: a loader adds them (`ALTER TABLE ... ADD COLUMN`, existing rows
  NULL), and a read-only lookup sees them as NULL without writing the file.

### Changed

- The `db segregate` member-state SQL now lives in `cli/sample_states.py`
  and `cli/sample_verdict.py`, shared with `db compare`; its SQL text is
  unchanged. A preset whose `applies_to` names `case` reads as `compare`,
  with a `renamed_command` warning from `preset validate`.
- `/api/trio` and `/api/segregate` filter parameters (`min_gq`, `min_dp`,
  `min_ab`, `max_ab`, `category`, `allow_unresolved`) and the MCP
  `segregate` tool's `min_gq`, `min_dp`, `category`, `allow_unresolved`
  default to null (not sent) and take the registry defaults: a request
  without a preset returns what it did, and a bad value the same 422.
  `/api/trio` without `category` still runs `denovo`.

- BP4 is applied at Strong (-4) at most. A Very Strong benign band (REVEL
  <= 0.003) gives BP4_Strong; the record keeps `inputs.band` and names the
  cap in `inputs.capped_from` and its reason, so one predictor alone cannot
  classify a variant B. PP3 is unchanged.
- `annotations load-predictor`: an allele the file scores on several
  transcripts (AlphaMissense `transcript_id`, REVEL `Ensembl_transcriptid`)
  keeps the score of its MANE Select row when the store holds MANE Select
  transcripts (`load-transcripts`), else the highest score as before.
- Evidence schema 1.5: `acmg.settings` gains `pvs1_exclude_expert_panel`
  and `pvs1_critical_min_clinvar`.
- docs/BENCHMARK.md headlines PVS1 with expert-panel ClinVar records
  excluded (the leak-free run), next to the route on and closed.

- `db push` keeps only open keys in the bundle's `variants.info_extra`
  (an allowlist, `OPEN_INFO` in `ingest/routing.py`: caller site
  annotations, ClinVar, AlphaMissense, gnomAD frequencies). Every other
  key is removed and reported under its family (REVEL, CADD, SpliceAI,
  BayesDel, Pangolin, dbNSFP, gnomAD-embedded copies included) or as
  `undeclared`. A raw `CSQ`, `ANN` or other `Format: a|b` string keeps
  its open subfields (`OPEN_SUBFIELDS`) and has the rest blanked, using
  the layout of each ingest's source VCF; one whose layout cannot be read,
  or with an entry off its layout, is removed whole. Every push prints
  the list per source and licence. `--include-restricted-annotations`
  keeps everything. The database is not changed and `db pull` reads a
  stripped bundle. See `docs/BUNDLES.md`.

- `db trio` with a preset or an opt-in gate counts the whole-sample rows
  (and the variants) only when a report field reads them. A text run whose
  selected models all have candidate rows, with no `min_dp` gate and no
  INFO/AF gate, runs neither statement. The `min_dp` thin-coverage check
  counts the proband's rows alone. `--format json` counts all three samples
  because the `effective` object reports `rows`, the shares and `median_dp`.
  Output is unchanged, text and JSON, on both backends. Only text runs gain
  speed (about 0.05 s on a 200k-site store); `--format json` runs, including
  the scoped-preset timing case, take the same time as before.

- The MCP `case_show` tool and the web case views (`/cases/<case>`,
  `/api/cases/<case>`) give PS4 case-store reasons without numbers
  (`HPO similarity below the floor`, `KING kinship: second degree or
  closer`, `family ids differ; KING kinship on this cohort`) and drop
  each row's `similarity`, as the remote evidence call does. The case
  file, `db case show` and `db case report` keep the numbers.

### Security

- pyarrow 24.0.0 to 26.0.1 in `uv.lock` (#150). It fixes Dependabot
  alert 26, an out-of-bounds write in the Brotli decoder. Reinstall to
  pick it up; the `pyarrow>=15.0.0` requirement is unchanged.

## [0.16.0]

### Fixed

- With `--region` or a gene list, the effective-gate report for compound
  het judges GQ / DP / AD on the partners the run keeps just outside the
  region (`in_scope: false`) as well as the rows inside it. A gate whose
  field is missing on such a partner now reports as unbound. The partner
  check reuses the dominant model's candidate rows, so it adds one scan.
- `db query --format CSVWithNames` on DuckDB printed one header for a
  Tuple column; it now prints `t.a`, `t.b` as chDB does.

- The TUI locus summary counted 0/0 rows as carriers and non-reference
  genotype rows on a `--keep-reference` database; both now count `gt > 0`.
- A chDB session open no longer hangs for about 304 s and then dies
  with SIGABRT. chDB 26.5's parallel table loader crashed at open (9 of
  600 bare opens, 3 of 400 CLI runs), and its signal handler parked the
  crashed thread for 300 s. Sessions now load tables on one thread (0 of
  1,400 bare opens, 0 of 400 CLI runs). A session open that takes over
  60 s is stopped with a message and SIGKILL (`VCFCLICK_CHDB_OPEN_TIMEOUT`,
  `VCFCLICK_CHDB_SERIAL_LOAD`; docs/BACKENDS.md, "Stuck chDB processes").
  Sessions are also closed at exit, a precaution against a chDB exit
  crash that was reproduced only with a live Python daemon thread.

- `db ingest` stores `FILTER=PASS` as `'PASS'`. It stored `NULL` for both
  `PASS` and `.`, so `db export` wrote `.` where the input said `PASS`.
  `.` stays `NULL`. Stores ingested earlier keep `NULL` for `PASS`; the PASS
  filters of `db trio`, `db export` and `db popgen` accept both.
- `db ingest` of a VCF with no sample columns stored no sites: it failed
  with an IndexError on the first record. It now stores the sites and no
  genotypes.

- `combine -o X.vcf.gz` no longer overwrites and deletes a file called
  `X.vcf` in the same folder. The uncompressed VCF now goes to a hidden
  temp file beside the output, removed after `bgzip -c`, on the default and
  the `--gatk3` paths. An `.vcf.bgz` output is now BGZF and indexed; it
  was written as plain text before.

### Changed

- `db query --format` on DuckDB prints 26 more chDB text formats, byte for
  byte: `TSVRaw`, the `WithNamesAndTypes` forms, `CSVWithNamesAndTypes`,
  `Values`, `Markdown`, `SQLInsert`, `XML`, `Null`, the `JSONStrings`,
  `JSONCompactStrings`, `JSONColumns` and `JSONCompactEachRow` families,
  `JSONObjectEachRow`, `JSONLines` and `NDJSON`. Binary and template formats
  still fail with `Format X is not supported on the DuckDB backend`. The
  parity reference is chDB 26.x (docs/BACKENDS.md).
- macOS uses chdb 4.5.1 with chdb-core 26.11.1 (was 4.2.0 with 26.5.0).
  The new core loads on macOS 26+ and did not crash at session open in
  2,600 bare opens; 4.2.0 / 26.5.0 crashed in 16 of 2,600 on the same
  store. Stores written by 4.2.0 open unchanged. Linux still tracks
  `chdb>=4.1.8`.

### Added

- `--build CHM13` (T2T-CHM13v2.0) for `db trio`, `db qc` and `db segregate`:
  chrX PAR1 1-2,394,410 and PAR2 153,925,835-154,259,566 drive the X-linked
  model, the X guard, sex inference and `db qc --x-nonpar`. CHM13 is never
  auto-detected. A chrX position above 154,259,566 is a build conflict, a
  CHM13 database refuses `--genes`, and `--regions-build` accepts CHM13.
- `db trio --proband` analyses a duo (a proband with one declared parent):
  denovo, recessive and dominant run against the sequenced parent, and the
  other parent's genotype is `null` in JSON (`.` in text). Compound het is
  left out (`--category comphet` is refused) and xlinked reports
  `needs_parents`. The unsequenced parent is not checked.
- `db segregate` has an X-linked model (`--category xlinked`, included in
  `all` and in presets that list it) on non-PAR chrX, with the pedigree sex
  of each child: recessive (het mother; sons hom-alt, daughters of a hom-alt
  father) and de novo (parents stored 0/0). Father and sons are hemizygous.
  `--min-male-x-dp`, `--max-af-x` and `--min-hemi-ab` now apply to `db
  segregate`, and the MCP `segregate` tool takes `build`. X-linked dominant,
  X compound het and sex inference are not covered.
- `db trio --denovo-posterior` adds `denovo_posterior` to each de novo
  candidate: P(de novo | PL of child, father, mother), with Hardy-Weinberg
  parent priors at INFO/AF or the cohort AF (floor 1e-6) and a 1e-8 mutation
  rate. `--min-denovo-posterior P` keeps candidates that reach P. A candidate
  without PL gets null, passes the gate unjudged and raises a warning.
- `db popgen --include-sex-chroms` adds chrX and chrY with per-sample ploidy
  (males haploid on non-PAR X and on Y, PAR diploid, females left out of Y),
  sex from the pedigree or the chrX inference (`--sex-source`) and PAR from
  `--build`. Without groups, sites with partially missing or haploid calls
  are no longer dropped: n and k come from the exact per-site totals, and
  those sites stay out of Ho/He/F (`sites.exact_from_site_totals`).
- `db ingest --split-multiallelic` splits multi-allelic records into one row
  per ALT, as `bcftools norm -m -any` does, on the serial and parallel
  loaders. GT is recoded per ALT and Number=A/R/G values are subset; alleles
  are not trimmed or left-aligned. Without the flag a multi-allelic record
  is still an error. The parallel loader needs `bgzip` and `tabix`.
- `combine --gatk3` options from GATK 3.8-1 CombineVariants:
  `--genotype-merge uniquify|require-unique`, `--filtered-records-merge
  keep-unconditional`, `--multiple-alleles-merge mix-types`, `--minimal-vcf`
  and `--exclude-non-variants`. They follow the GATK source and were not
  checked against a GATK run.
- `annotations load-hpo-ontology hp.obo` and `db trio --hpo-method
  ic|resnik` (`annotations hpo-genes --method`): a best-match Resnik score
  that credits a gene annotated to a parent of a query term. Default stays
  `ic`. Phenotype scoring also maps previous symbols, aliases and Entrez ids
  through `annotations load-hgnc`, so a gene HPO and GENCODE spell
  differently is no longer scored 0.
- `db qc` reports a per-sample call rate (1 - no-calls / sites) from
  `missing_genotypes`: JSON adds `sites`, `no_calls`, `call_rate` and
  `call_rate_unavailable`, the table a `call` column. Ingestions made with
  `--no-record-missing`, or before per-site called counts existed, give null
  with a reason.
- TUI: an Ingest screen (key 4) loads a VCF into a new or existing database
  with cohort, `--serial` and `--keep-reference`, running `db ingest` in a
  child process and showing its output. Show Stats now works on DuckDB.

- `db ingest --keep-reference-samples IDS` stores hom-reference (0/0) rows for
  the listed samples only (comma-separated ids, `@FILE` with one id per line,
  repeatable) and leaves every other sample sparse, on the serial and the
  parallel path. An id the VCF does not carry, or the option together with
  `--keep-reference`, is an error before anything is written. On the
  3,202-sample chr22 20 to 36.3 Mb slice, `--keep-reference` adds about
  808,600 rows per sample (1.45 billion for all trio members), while keeping
  the 3 trio members adds 2,434,657 rows (119,352,757 genotype rows against
  116,918,100 sparse). The new column `samples.ref_rows_kept` (1 kept, 0
  sparse, NULL written before the column) records it; `upgrade_schema` adds
  it to older databases without rewriting rows, and older bundles and
  Parquet dumps load with it NULL. `storage.reference_samples` answers per
  sample, falling back to a `gt = 0` probe for NULL. `db trio` and `db
  segregate` now judge each trio or sibship on its own parents (a database
  with one kept trio no longer unblocks every other trio into silent zero
  counts), `db relatedness` and `db pca` read each sample by its own rule
  (`mode` is `mixed` when only some are kept), `db export` writes `./.`
  for a kept sample's absent genotype and `0/0` for the rest, and the X
  transmission sex check is skipped, with a warning, when the mother or the
  child has no stored 0/0 rows. The `db trio` JSON key `keep_reference`
  keeps its name and type and now answers per trio. The text notes and the
  `model_blocked` message name the parents without 0/0 rows.

- `db optimize NAME` merges each table's data parts into one per partition
  on chDB (`OPTIMIZE TABLE ... FINAL`), so later commands attach fewer
  parts at start-up. It reports parts and rows before and after and the
  seconds per table (`--format table|json`), warns when the
  ReplacingMergeTree merge collapses rows, limits itself to `--table T`
  (repeatable), and waits up to `--cleanup-wait` seconds (default 120)
  for chDB to delete the replaced parts. It first waits up to
  `--merge-wait` seconds (default 1800) for chDB's own background merges
  on each table, which chDB starts when it opens a store with many
  parts, and retries when chDB declines the merge for one; it warns when
  a table stays unmerged. On DuckDB it runs `CHECKPOINT`
  and reports nothing to merge. It is refused while an ingest holds a
  lock on the database. On a 100-sample chr22 store it merged 57
  genotypes parts into 1 in 158 s and cut `db query` from 0.38 s to
  0.28 s and `db trio` from 1.0 s to 0.6 s (docs/BACKENDS.md).
- `db trio --hpo TERMS` scores each candidate by the phenotype match of its
  gene: `phenotype_score` (0..1) and `phenotype_terms` on every JSON
  candidate and compound-het gene, `phenotype=` on every text line, and each
  model ordered by score. The score is the information content
  (-ln(n_genes / N)) of the matched terms over that of all the known query
  terms, read from the `annotations load-hpo` table. `--hpo-min-score` drops
  what scores below it. The JSON gains a top-level `phenotype` object
  (`terms`, `unknown_terms`, `hpo_release`, `min_score`). Terms are comma
  lists, repeats or `@file`; unknown terms are noted and ignored. Without
  `--hpo` the output is unchanged; presets never store either option.
- `annotations hpo-genes` ranks by the same score, then term count, then
  symbol; `--format tsv` gains a `score` column and `--format json` is new.
  `--method resnik` (above) adds an ontology-aware score.

### Docs

- `docs/API.md` says the interface is the CLI and its JSON. It lists the
  commands with JSON output, the 10 commands the desktop apps
  drive, and the rule for them: keys are only added, never renamed or
  removed. It names 13 Python functions usable as is, with no stability
  promise, one example on DuckDB and the traps (one chDB server per
  process, session locks). `tests/test_public_api.py` checks the
  signatures the page shows and runs the example.
- README "Current Limits" says vcfclick computes no consequences (run
  VEP, SnpEff or bcftools csq first) and does no ACMG/AMP classification.

## [0.15.0]

### Added

- `db popgen pca NAME`: principal components of the SNV genotype matrix
  with the `plink2 --pca` model (per-site standardisation, no-calls at 0,
  pairwise-normalised GRM, unit-norm eigenvectors, largest score per PC
  positive). Options `--n-pcs`, `--max-sites`, `--min-maf` (default 0.05),
  `--samples` / `--family`, `--sites-out`, `--format table|tsv|json`; panel
  labels are added when loaded. On 1000 Genomes chr22 (100 and 3,202
  samples) the scores match plink2 at |r| >= 0.999999 and the eigenvalues
  at ratio 1.00000 (5 digits) for PC1 to PC10.
- `db relatedness --format json`: `markers` gains `autosomes` (how many
  autosomes the markers come from) and `first_degree_note`, set when there
  are fewer than 10. On one chromosome full siblings can share an allele at
  every site and read as parent-child (1000 Genomes chr22: HG00658 and
  HG00702 at IBS0 0.0021, the trios there at 0.0006 to 0.0020). The table
  output prints the note. Labels are unchanged.
- `annotations load-hpo FILE` loads the HPO `phenotype_to_genes.txt` into the
  annotation store. `annotations hpo-genes HP:...` prints the genes of the
  given terms (comma list, repeats or `@file`), ranked by how many terms each
  gene carries (`--min-terms`, `--format tsv`, `--ignore-unknown`), one symbol
  per line for `db trio --gene-file`. New `docs/PHENOTYPE.md` adds a recipe
  for passing `db trio` candidates to Exomiser and LIRICAL.
- `db relatedness --samples` (comma-separated ids, repeatable, or `@file`) and
  `--family` score only the chosen samples. Sites are selected over the whole
  cohort and only those samples' genotype rows are read, so each pair's
  numbers equal a full run's. JSON results gain `sample_filter` (`null` when
  unfiltered).
- `db ingest` parses VEP `CSQ`, SnpEff `ANN` and bcftools csq `BCSQ` INFO
  fields into a new `consequences` table, one row per entry that belongs to
  the row's ALT (SO terms, worst term, impact, gene, transcript, HGVS). The
  raw string stays in `info_extra`. Databases ingested earlier get the empty
  table at the next ingest. See `docs/CONSEQUENCES.md`.
- `db info` shows a `consequences:` row. `db push`/`pull` bundles and
  `db export` parquet carry the `consequences` table. `db ingest` and
  `db batch` log extra `importing consequences` lines. The `total:` line is
  unchanged.
- `db ingest` and `db batch` take `--no-record-consequences` to skip the
  table.
- `db trio --consequence TERMS` and `--min-impact LEVEL` keep a site with a
  matching consequence entry. They work for every model, are not part of any
  built-in preset, and warn (`consequence_not_loaded`) when the database has
  no entries.
- `db trio --format json`: a candidate on a database with consequence rows
  carries `consequence` (its worst entry or null), `gates` carries the two
  keys when they are on, and `effective.consequence` counts the annotated
  variants.

- `db ingest` logs progress while it parses: variants staged out of the
  total in the tabix index, the rate, and an ETA, at most every 5 s
  (`[parallel-ingest] 250,000 / 625,481 variants (40%), 6,500/s, ETA 58s`).
  Workers report each flushed batch to the main process. The import
  step logs each table before and after its INSERT. A plain VCF on the
  serial path has no record count, so its lines carry no ETA.

- `combine --gatk3` reproduces GATK 3.8-1 `CombineVariants` record for record:
  no normalisation, records merged by position and split by variant type,
  `--min-callsets` as GATK's `--minimumN` (records at the position minus
  filtered ones), GATK's QUAL / FILTER / ID / INFO / AC / AF / AN / `set=`
  rules and header merge. New options: `--genotype-merge unsorted|prioritize`,
  `--merge-info-with-max-ac`, `--filtered-are-uncalled`, `--priority`.
  `--genotype-merge unsorted` and `--merge-info-with-max-ac` also work in the
  normalising engine. The pipeline command
  `--genotypemergeoption UNSORTED --mergeInfoWithMaxAC --minimumN 2` is
  `combine --gatk3 ... --genotype-merge unsorted --merge-info-with-max-ac
  --min-callsets 2`; see `docs/COMBINE.md`. Pinned by frozen GATK 3.8-1
  output on synthetic fixtures (`tests/fixtures/gatk3_pipeline`).
- `vcfclick db segregate`: sibling segregation. For a sibship (children with
  the same declared parents) it reports, per model (`denovo`, `recessive`,
  `dominant`, `comphet`), the variants the affected children carry and the
  unaffected children do not contradict, with each member's state at the site
  (`hom_ref`, `het`, `hom_alt`, `absent_called`, `no_call`, `low_quality`,
  `absent_unknown`, `ref_partial_site`, `ref_alt_reads`) and a status ladder
  (`consistent`, `consistent_inferred`, `compatible`, `reduced_penetrance`).
  A no-call or low-quality sibling makes a candidate `compatible`, never
  `consistent`; `n_informative_meioses` and `p_random` say how little a
  one-affected, one-unaffected sibship proves. Options: `--absent strict|called`,
  `--partial-calls`, `--max-unaffected-carriers`, `--parent-phenotype`,
  `--mz-pair`, `--allow-unresolved`, `--min-homalt-ab`, and `db trio`'s gates,
  cohort-derived-AF skip, presets, scope and strict gates. Sex and
  mitochondrial contigs are skipped and counted. JSON is
  `{"families": [...]}`, or one document when `--family`, `--father` or
  `--mother` names the sibship. Also `GET /api/segregate`, the `sibships` list
  of `/api/meta` and an MCP `segregate` tool (the web table covers every
  sibship; web and MCP cap `limit` at 10000). A preset's `xlinked` category is
  skipped with a note. See `docs/TRIO.md`.
- Filter registry: `min_homalt_ab`, `partial_calls`, `parent_phenotype` and
  `allow_unresolved` (commands: `segregate`), and `category` now also applies
  to `segregate`. `absent` and `max_unaffected_carriers` are never presettable.
- `db trio --format json`: every model object gains `blocked_reason`
  (`null` when nothing is wrong, else `needs_keep_reference` or
  `needs_genes`, from one closed vocabulary), and `gates` gains `af_gate`
  (`applied`, `cohort_derived_suspected`, `skipped_cohort_derived`,
  `unavailable`). Additive only: no existing key moves, and the
  compatibility policy is written down in `docs/TRIO.md`.
- The web Trio tab and `/api/trio` serve compound hets (one row per candidate
  variant under its gene). The tab's model list is generated from the CLI's,
  so it can no longer lag behind it.
- Pedigrees with several families and generations. `db ped` without a PED
  file takes `--family FID`, `--parents CHILD=FATHER,MOTHER` (grandparents,
  half siblings; repeatable), `--affected`/`--unaffected`/`--unknown`
  (set the phenotype of any listed sample), `--sex ID=male|female|unknown`,
  and `0` for a parent that is not known (`--father 0`: a duo). `--merge`
  with flags rewrites only the people the flags name, and only what the flags
  say about them (a father named by `--father` keeps his own parents, sex and
  phenotype), and leaves everybody else as stored, in the same family or
  another; `--affected`/`--unaffected`/`--unknown`/`--sex` may also name a
  stored person to change just that. `--merge` with a PED file replaces the
  families the file lists as wholes, keeps the others and prints
  `removed from famB: K2, XB` for any member the file left out. Every check
  (unknown sample, self-parent, cycle, parent in another family, a sample
  moving families) runs before anything is deleted, and an error names its
  family. Under `--merge` a problem that the stored pedigree already had
  (such as a cycle an earlier vcfclick let in) is a warning, not a reason to
  refuse an unrelated edit. `db ped` also prints a
  `families: famA(13), famB(5)` line.
- `db families NAME [--format text|json]`: read-only list of a database's
  families with members by generation, the probands, every trio or duo with
  its full and half siblings, and problems (cycle, parent in another family,
  individual not in the data, duo). It reads tolerantly and exits 0, so it
  also describes a pedigree that an older vcfclick let in.
- `db trio --family FID` analyses the probands of one family and
  `--all-trios` analyses every child with both parents declared. The trio
  block of `db trio --format json` gains `family_id`, `kind` (`trio` or
  `duo`) and `siblings` (`[{"sample", "kind": "full" | "half_paternal" |
  "half_maternal"}]`), and the `trios` document gains `families`. Additive;
  old keys are byte-stable. `/api/meta` gains `families` (per family its
  probands and trios with siblings), and the MCP briefing explains families,
  `affected = NULL` as unknown, and probands.
- Filter presets (`docs/PRESETS.md`). `db trio --preset NAME` applies a named
  set of filters: the four built-in starting points `broad-first-pass`,
  `strict-denovo`, `rare-recessive` and `rare-dominant` (each with
  covers / does-not-cover text, a revision (1; `strict-denovo` 2), a fingerprint, and labelled
  `starting point, not validated`), or your own. A flag typed next to
  `--preset` wins over it, and `--preset-ignore KEY` switches one key off for
  one run. `--preset NAME@FINGERPRINT` (or `--preset-fingerprint`, also for a
  path) fails the run if the preset's stored filter values are not the pinned
  ones (a pin does not cover what `all` expands to or a default it leaves out);
  `--preset-skip-unavailable` applies the keys this version knows and reports
  the rest. A preset is a JSON file in `$VCFCLICK_HOME/presets`, in a read-only
  directory on `VCFCLICK_PRESET_PATH`, or built in; it holds filter values and
  no sample, path or database.
- `vcfclick preset list | show | save | set | unset | edit | rename | rm |
  export | import | validate | path`. `save` takes the filter flags `db trio`
  takes, `--from-preset`, `--from-result` (rebuilds a preset from a saved
  `db trio --format json` result, and says when a built-in it used has changed
  revision) and `--from-json`. Names are lowercase and never look like a path
  (and no command takes a path where a name goes: `preset rm ../x` is refused
  before the file system is touched); writes are atomic; a locked preset
  (`meta.locked`) needs `--force`; import and export are all-or-nothing and strip
  patient-specific keys on export. A preset carries no sample, family, path or
  database identity in any key of the file, at the top level, in `meta` or under
  `filters`, however it is spelt (`Patient`, `sample-id`), no number that is not
  finite, and a `null` or mistyped `title` / `applies_to` / `assay` is dropped or
  listed as an error and never breaks `preset list`. `export -o DIR` writes
  `DIR/NAME.vcfclick-preset.json`, which a directory on `VCFCLICK_PRESET_PATH`
  reads as `NAME`, and which `save`, `import` and `rename` count as the existing
  preset `NAME` (`--force` replaces that file). The file name is the preset's
  name: a file copied in as `lab-q.json` that still declares `q1` is used as
  `lab-q` (with a `name_mismatch` warning), and `set`, `edit`, `rename` and
  `export` write `lab-q`.
- The effective-gate report. A run with a preset says, per gate, whether the
  field it reads is in this data: GQ, DP and AD on the proband's and parents'
  rows, `INFO/AF`, gnomAD (loaded, with records on the chromosomes of 90% of
  the cohort's variants, and a record for at least 10% of a sample of up to 5,000
  of the cohort's own variants, so a one-row or one-gene load does not count as a
  population filter; after the run, a warning when it found a record for none
  of the candidates, which says they are probably novel only when the pre-run
  probe found that gnomAD judges the cohort, and otherwise to check the genome
  build and chromosome naming). A gate binds at 90% of the rows it reads: GQ, DP and AD
  are judged on the candidate rows of each selected model (the proband's and the
  parents' stored rows at the sites where the model's genotype pattern holds and
  that the INFO/AF and FILTER gates keep, counted over the join `db trio` runs,
  before any quality gate; the gnomAD filter runs in Python after the query and
  cannot narrow them, which `strict_missing_dropped` covers after the run), of
  the genotype classes the gate reads (a parent's 0/0 rows for de novo and for
  `--parent-alt-screen`, a parent's 0/1 rows for recessive, the proband's het
  rows for allele balance), the weakest model deciding, and not on the share over
  all of a sample's rows or of one genotype class, so a caller that fills GQ or
  AD on its inherited calls and leaves it empty on the de novo ones no longer
  reads as bound, and `strict-denovo` refuses with a remedy that names the
  field instead of printing `denovo candidates: 0`. A requested gate that no
  selected model reads (`--category recessive --min-ab 0.4`: a hom-alt call is
  not band-gated; `--parent-alt-screen` without the de novo model) is not
  bound and says `gate_not_applicable`, a warning and never a refusal. An
  `INFO/AF` gate that binds on some of the variants and not all says so
  (`gate_partial`: a variant with no `INFO/AF` passes it), and `strict-denovo` is
  at revision 2 for that: its covers / does-not-cover text says it too (the
  filters, and so the fingerprint, are unchanged). Gates that cannot
  bind are `WARNING:` lines on stdout and an `effective` object in the JSON;
  so is `NO population frequency filter applied` (the cohort-derived-AF case
  with no gnomAD loaded), a median depth of the proband's non-reference calls
  (not of all its stored rows, the 0/0 ones of a `--keep-reference` database
  included) under 1.5 x `min_dp`, and a
  requested `--gnomad-max-af` with gnomAD not loaded.
- New opt-in gates on `db trio`, all off by default: `--strict-missing` (a
  missing GQ, DP or het AD counts as a fail), `--pass-only` (VCF `FILTER` is
  PASS or unset), `--parent-alt-screen` with `--max-parent-alt-frac` (the de
  novo model distrusts a parent's stored 0/0 that has alt reads) and
  `--require-bound-gates` (an error, not a warning, when a gate cannot bind, a
  selected model cannot run on the database, or no population-frequency filter
  is in effect). A model the run selected that cannot run (no stored
  hom-reference calls, no gene table) is a `model_blocked` warning per model, on
  stdout and in `effective.warnings`, and so `strict-denovo` refuses a database
  ingested without `--keep-reference` instead of printing `denovo candidates: 0`. `--pass-only` on a VCF whose
  FILTER column carries no label other than PASS or unset says it removes
  nothing (`pass_only_no_labels`, a warning and never a refusal), and a typed
  `--pass-only` is reported like `--parent-alt-screen`. `--parent-alt-screen`
  on a VCF whose parents carry no allele depths says so (it screens nothing), in a
  `WARNING:` line (and, on a database without stored hom-reference calls, the
  `model_blocked` warning for the de novo model it exists for) and an `effective`
  object that is about that gate alone (the
  `bound` of the gates it did not examine, `gnomad.bound` and
  `population_filter` are `null`, not a claim that gnomAD took effect).
  `strict-denovo` turns the strict ones on, so it refuses to run, with the remedy, on data it cannot be strict
  about; `--no-require-bound-gates` overrides that for one run, and for that run
  `--strict-missing` is not applied to the gates that cannot bind (a call
  without GQ passes `min_gq`, as the warning says, instead of failing every
  call). `--strict-missing` is held against a gate only when the gate is asked
  for (`--min-gq 0` asks nothing of GQ). After a `--strict-missing` run, the
  candidates that pass every other gate and were dropped only because a GQ, DP or
  allele depth they are judged on is missing are counted (`strict_missing_dropped`,
  a `WARNING:` line after the listing and an entry in `effective.warnings`). With a preset or
  `--parent-alt-screen`, de novo candidates show the parents' read counts
  (`parent_alt_reads`).
- `db trio --category` takes a comma list (`recessive,comphet`). `all` and a
  single name behave as before, with the same metavar and the same message for
  an unknown name; a list prints one summary line per model.
- `db trio --format json`: a run with a preset ends with `preset` and
  `effective` objects (`effective` alone with `--strict-missing`,
  `--require-bound-gates`, `--parent-alt-screen` or `--pass-only`), and `gates`
  reports
  `strict_missing` (and `strict_exempt`), `pass_only`, `parent_alt_screen` and
  `max_parent_alt_frac` when they are on. Additive only: a run without them is byte-identical, which
  the goldens pin (they gain one preset run).
- `cli/filter_registry.py` declares every filter once (file key, Click
  parameter, flag, type, range, default, owner, commands); the options of
  `db trio` are generated from it, and `tests/test_filter_registry_drift.py`
  fails when an option is added without being registered.
- `db trio --category xlinked`: an X-linked model on non-PAR chrX, sex- and
  build-aware, with no schema change and no re-ingest. A son is read with his
  mother only (`xlr_son`, `x_denovo_son`); a daughter needs a hemizygous father
  (`xlr_hom_daughter`, `xhet_paternal`, `xhet_maternal`, `x_denovo_daughter`,
  `x_denovo_daughter_mat`, `x_denovo_daughter_pat`) and gets female compound het by gene. Het daughters
  are `female_het`, relabelled `dominant` only when the PED marks the proband
  and the transmitting parent affected. Male hets, het fathers, unpatterned
  Mendelian combinations and Mendel errors are counted in
  `context.excluded`. Sex comes from the pedigree, then a chrX inference on
  non-PAR X checked by X transmission, then the parent's role; a parent whose
  sex contradicts the role blocks the model (`parent_sex_conflict`), an
  unresolved proband is `needs_sex`. New options `--build auto|GRCh37|GRCh38`
  (auto: GRCh38 when a chrX position exceeds 155,270,560, else `unknown`, which
  leaves the two bands where the builds disagree out and counts them; a
  contradicting `--build GRCh37` is `build_conflict`), `--min-male-x-dp`
  (default half `--min-dp`), `--max-af-x` (default 0.001, applied as
  min(`--max-af`, `--max-af-x`)), `--min-hemi-ab` (0.75) and
  `--max-parent-alt-reads` (1), all registered filters. See `docs/TRIO.md`.
- `db trio --format json`: `models.xlinked` is present for every trio
  (`blocked_reason: no_x_data` without chrX data), `gates` gains
  `min_male_x_dp`, `max_af_x`, `min_hemi_ab` and `max_parent_alt_reads`, the
  document gains `x_guard`, and each classic model `x_guard_excluded`.
  Additive; the `all` text gains an `xlinked` line only when the trio has chrX
  data.
- `db qc --x-nonpar [--build ...]`: the chrX het fraction on non-PAR X only,
  the region `db trio` infers sex on. Default output unchanged.
- The web Trio tab and `/api/trio` serve `xlinked` (with `mode` and `pattern`
  columns and `proband_sex`); the MCP briefing explains hemizygosity, PAR, the
  build rule, the X guard predicate and the X patterns.
- `tests/fixtures/make_xlinked_vcf.py`: a 162-site GRCh38 chrX fixture (three
  families, haploid- and diploid-coded males) and five PEDs.
- Gene and region scope for `db trio` (`docs/TRIO.md#genes-and-regions`):
  `--genes SYMBOL[,...]` (repeatable) and `--gene-file FILE`, `--exclude-genes`
  and `--exclude-gene-file`, `--gene-flank BP`, `--region chrN:FROM-TO`
  (repeatable, 1-based inclusive), `--region-file BED` and `--exclude-region`.
  Every model takes it, the X-linked one included. A gene list resolves in one
  lookup: current symbols in any case and Ensembl ids, and with the new optional
  `vcfclick annotations load-hgnc FILE` (the HGNC complete-set TSV, loaded into
  a `gene_aliases` table of the annotation store) previous symbols, aliases,
  HGNC ids and Entrez ids. A list of 20 tokens or fewer that loses one, or a
  longer one that loses more than 5%, is an error unless
  `--allow-unresolved-genes`. Compound het applies exclusions before its gene
  grouping and inclusions after it, and flags a partner outside the scope
  (`in_scope: false`) instead of dropping it. The JSON gains a `scope` object
  and, with an include scope, `in_scope` on compound-het variants; the text a
  `scope:` line. A run without a scope is unchanged, output and SQL. Presets
  carry the same keys (`genes`, `genes_label`, `exclude_genes`, `gene_flank`,
  `regions`, `exclude_regions`, `regions_build`); `preset save --gene-file`
  embeds the symbols. No built-in preset changes.

### Docs

- `docs/CONSEQUENCES.md`: the bcftools csq recipe failed on GENCODE GFF3
  (`No usable transcripts found`, exit 255), because bcftools reads
  `biotype=` and GENCODE writes `transcript_type=`. The recipe now copies
  the type into `biotype=` first, and says that `BCSQ` then names genes by
  Ensembl ID.
- docs/BACKENDS.md gains an "Ingest Time" table and advice for cohorts
  of thousands of samples. The 3,202-sample chr22 set ingests in 145 s
  on chDB and 160 s on DuckDB with `--workers 8`, and in 234 s on chDB
  with 4. Before these changes the same runs took 492 s on chDB, 319 s
  on DuckDB and 609 s on chDB with 4. The 100-sample set with
  `--keep-reference` takes 26 s on chDB and 31 s on DuckDB, down from
  87 s and 63 s.

### Changed

- **`db relatedness` counts a common-SNP marker set (behaviour change).**
  Default sites are A/C/G/T autosomal SNVs with FILTER `PASS` or unset and a
  cohort minor-allele frequency of at least 0.01. Before, every FILTER value
  counted and rare or monomorphic sites stayed in. On 1000 Genomes chr22 (100
  samples) VQSR-failed sites raised all unrelated pairs by about 0.09. New
  options: `--pass-only/--all-filters` (default `--pass-only`; the JSON key
  `pass_only` is now `true` by default) and `--min-maf FLOAT` (default 0.01).
  `--all-filters --min-maf 0` restores the old marker set. Sites with NULL
  `an_called` / `ac_called` are kept and counted. JSON gains a `markers`
  object; every existing key stays.
- **`db relatedness` kinship uses the PLINK 2 denominator,
  `0.5 - (H_a + H_b - 2*hethet + 4*ibs0) / (4*min(H_a, H_b))`.** Values drop
  by about 0.02 for pairs whose heterozygosity differs; parent-child stays
  near 0.25, so the classification thresholds and the IBS0 cut are
  unchanged. A pair where either sample has no het site is `n/a`. Values
  match `plink2 --make-king-table` on the same sites.
- chDB inserts the genotypes with up to 8 threads (`max_insert_threads`
  and `max_threads` set to the CPU count, capped at 8 and at one thread
  per 4 GB of memory; `VCFCLICK_CHDB_INSERT_THREADS` overrides it) in
  the ingest import. The genotypes import of the 100-sample set with
  `--keep-reference` takes 7 s, down from 46 s. On the 3,202-sample set
  it takes 38 s, down from 246 s. The projection, the schema and the
  stored rows are unchanged. Peak memory on the 3,202-sample set rises
  from 5.3 GB to 12.9 GB. DuckDB is unchanged.
- Parse speed on a cohort of thousands of samples: a worker reads the
  genotype types and phases from the allele matrix it already holds,
  counts alleles with 1-D column passes, skips FORMAT fields the VCF
  does not declare, and writes the staging Parquet from dictionary
  arrays without column statistics. A worker takes 0.58 of the base
  time on 20,000 records of the 3,202-sample set (9.0 s against 15.5 s).
  The staged tables are equal in 30 of 30 comparisons, and the stored
  rows match in 12 of 12 ingests. A haploid or polyploid genotype matrix
  uses the cyvcf2 path.

- Parsing a large cohort is faster: the genotype builder selects samples
  with numpy, reads the integer FORMAT fields (GQ, DP, AD, PL and others)
  in bulk, reads each record's allele matrix once, and writes batches
  from column lists. A worker parses 2,000 records of the 3,202-sample
  1000 Genomes chr22 VCF in 1.58 s, down from 2.25 s; 100,000 records
  of the 100-sample file with `--keep-reference` take 23.7 s, down from
  56.9 s. The staged rows are identical in 12 of 12 tables. See the
  Docs entry for whole-ingest times.
- **`db qc` Ti/Tv over A/C/G/T SNVs only (behaviour change).** Any
  one-base ALT that was not a transition counted as a transversion,
  including a `*` spanning deletion from `bcftools norm -m -` and N bases,
  which lowered `ti_tv`. Both REF and ALT must now be A, C, G or T. A ratio
  of 0/0 (`ti_tv` of a sample with no SNV calls, `het_hom_ratio` likewise)
  is `"NA"` instead of `"inf"`; values stay strings in `--format json`.
- **`db relatedness` counts autosomes only (behaviour change on data with
  sex chromosomes or chrM).** Every SNV counted, so a male's haploid chrX,
  chrY and chrM calls (stored as `1/1`, or absent and read as `0/0`) added
  opposite homozygotes and lowered kinship in mixed-sex pairs. Sites are now
  limited to autosomes by the rule `db popgen` uses, and `n_sites` /
  `span_bp` count only those. New `--pass-only` also drops FILTER-failed
  sites; the JSON gains `pass_only` (additive).
- **`db relatedness` skips recorded no-calls (behaviour change on sparse
  ingests).** Without `--keep-reference` an absent genotype was read as
  `0/0`, including the full no-calls `db ingest` records in
  `missing_genotypes`. A no-call next to a hom-alt call added an IBS0 and
  lowered kinship, enough to turn a parent/child pair into full siblings
  and a pedigree check into `mismatch`. Those no-calls are now skipped for
  the pair, so a sparse and a `--keep-reference` ingest of the same VCF give
  the same pairs; on `tests/fixtures/related.vcf` only pairs with U2 (3%
  no-calls) change. JSON keys are unchanged.
- `db relatedness` thins SNVs to `--max-sites` in SQL and fetches genotype
  rows only for the kept sites, as Arrow, so memory follows `--max-sites`
  instead of the cohort's whole genotype table. The 20,000-sample limit is
  checked before the genotype matrix is allocated, and KING-robust sums its
  matrix products over 10,000-site chunks (peak memory was about 20x the
  genotype matrix). Kept sites are the ranks floor(i x total / max-sites) in
  integer arithmetic; the float arithmetic it replaces kept the site before
  at a few exact-integer boundaries. Output on `tests/fixtures/related.vcf`
  is unchanged.
- `db trio --category xlinked`: the effective-gate report judges the X
  model's GQ / DP / AD gates on its own candidate rows (non-PAR chrX
  sites matching its patterns for the proband's sex, after the rarity and
  FILTER gates), as it does for the other models. They were judged on
  the sample's rows genome-wide, so a caller that left GQ off chrX could
  report `min_gq` bound while `--strict-missing` dropped every X
  candidate. Values only: no key changes.
- `db trio` with a scope (`--genes`, `--region`, a preset's lists): the
  effective-gate report counts the variant-level gates over the variants
  inside the scope. `effective.info_af.bound` (the `INFO/AF` share),
  `effective.filter_column.non_pass_variants` (behind
  `pass_only_no_labels`) and the gnomAD coverage and probe were counted
  over the whole cohort, so a region with no `INFO/AF` and no `FILTER`
  label could report both gates bound and pass `--require-bound-gates`.
  Values only: no key changes; the messages say "inside the run's scope".
- A preset file with `min_ab` above `max_ab` is no longer refused by
  `preset validate`, `import` or `save`: the band is checked on the
  resolved values at run time, so `--min-ab` or `--max-ab` can repair
  it, as the docs said. `preset save` and `preset set` warn when the
  pair, against the defaults, would refuse a plain run (`preset set p
  min_ab=0.9` against the default `max_ab` 0.75).
- **`db export` writes recorded no-calls as `./.` (behaviour change).** A
  sample with a `missing_genotypes` row at a site (written at ingest unless
  `--no-record-missing`) was `./.` in the source VCF and is now exported as
  `./.`; before, it was written `0/0` like every other absent genotype, so a
  round trip invented hom-ref calls and raised the call rate. The
  `--absent-as` rule still applies to samples with no row in either table,
  and the `##vcfclick_note` header says whether no-calls were recorded.
- **`db query --format JSON` on DuckDB (output shape change).** `data` holds
  one object per row where it held one array per row, and each `meta` entry
  gains `type`, as on chDB. A format DuckDB does not render now fails with
  `Format X is not supported on the DuckDB backend` where it printed a box
  table. Details under Fixed.
- **Web SQL and MCP `run_sql` read the cohort tables only.** The read-only
  guard (`storage.sql_guard`) accepted any `SELECT`, so `file()`, `url()`,
  `s3()`, `remote()`, `executable()`, `read_csv()`, `read_text()`,
  `read_parquet()`, `glob()`, a string-literal path as a `FROM` source,
  `numbers(1e12)` / `range(1e12)`, the scalar `file()` / `getenv()`,
  `system.*` tables, `SHOW PROCESSLIST` / `SHOW TABLES FROM system` and a
  `SETTINGS` clause (`SETTINGS readonly = 0`) all ran. A page that reaches the
  localhost web server, or an LLM prompt-injected through a VCF field, could
  read any file the user can read and probe local network addresses. Every
  `FROM` / `JOIN` source must now be a plain table name (optionally
  `main.` / `default.`): the cohort tables and CTEs. Table functions,
  literal paths, other catalogs, `information_schema`, the functions above,
  `SETTINGS` and system introspection are refused with the same `read-only`
  error as a write. Plain `SELECT`, `WITH`, `JOIN`, subqueries,
  `SHOW TABLES`, `SHOW CREATE TABLE`, `DESCRIBE` and `EXPLAIN` of the cohort
  tables are unchanged. `db query` on the command line is not affected.
- The web server and the MCP server lock the database session they query
  at the engine level before the first caller statement
  (`storage.get_readonly_session`): DuckDB `enable_external_access = false`
  with `lock_configuration = true`, chDB `readonly = 1`. The lock holds for
  the life of the process, so a statement the parser misreads still cannot
  open a file, fetch a URL, write, or change a setting. `db query`, ingest
  and the TUI keep the unlocked session.
- Fewer and smaller queries, same output. `db trio` runs each model's
  statement once per run and asks the ingest-level chrX lookups once for all
  trios; the reference-row checks of `db trio`, `db relatedness` and
  `db export` stop at the first row; `db gene` (and the MCP
  `variants_in_gene`) counts carriers of the listed variants only, so the
  `sql` it returns is a `WITH picked AS (...)` statement; `db stats` reads
  the overflow Map keys once; relatedness and export read genotypes through
  Arrow. The gnomAD loader now writes the chromosomes it loaded to a
  `gnomad_chroms` table in the annotation store, which the trio gate report
  reads in place of scanning `gnomad_af`.
- **X guard (behaviour change on chrX data).** On sure non-PAR chrX, `denovo`,
  `recessive`, `dominant` and `comphet` now drop a het father and, for a male
  proband, a het proband: genotypes a single X cannot have. Counts change only
  for trios with chrX calls (none of the shipped fixtures outside the new X
  fixture has any). `--no-x-guard` restores the previous models; the web route
  applies the same guard.
- Built-in presets, for the X-linked model: `rare-recessive` revision 2 runs
  `xlinked` too (new fingerprint `8bfd197cdbe5`); `strict-denovo` revision 3
  and `rare-dominant` revision 2 exclude it with a reason and say what the X
  guard does (words only, fingerprints unchanged); `broad-first-pass`
  revision 2 says that `all` now includes `xlinked` (words only).
- `cli/sex.py` holds the chrX sex thresholds and the inference that `db qc`
  and `db trio` share (`cli.db_qc._infer_sex` still works).
- A filter with a derived default (`min_male_x_dp`) is not listed on a preset
  run's `gates:` line unless it was set.

- `db trio` without `--proband` now analyses the **probands** of every
  family, ordered by family and sample id: children with both parents
  declared who are not marked unaffected and who either have no children of
  their own or are affected. Before it analysed every child with both
  parents declared. A one-generation family whose children are not marked
  unaffected gets the same output; a pedigree with an unaffected sibling or
  a middle generation gets fewer reports, and `--all-trios` restores the old
  set. A note on stderr lists the children left out and any duo skipped, and
  an error names `--all-trios` when no child qualifies. The same rule picks
  the proband list of the web UI (`/api/meta`).
- `db ped --proband/--father/--mother` stores the parents with an unknown
  phenotype instead of unaffected (and probands as affected, as before).
  Only a PED file or an explicit `--affected`/`--unaffected` asserts a
  parent's status. Databases already loaded keep what they stored.
- A `db ped` flag call that would delete individuals it does not name now
  fails, with a message that names `--merge` (or `--family FID --merge` when
  the samples it names already live in one family), instead of silently
  replacing the whole pedigree. The desktop apps send this form and show
  stderr only when a command fails, so a quiet replace lost families without
  anyone noticing. There is no exception for a small family: a stored trio
  with an unaffected sibling, or a call that swaps one proband for another,
  fails too, because the person it would drop may carry a phenotype the flags
  cannot say again. Naming everyone who is stored still replaces; so does
  `--merge`, which keeps the rest. A PED file still replaces the whole
  pedigree.
- `db ped` (a PED file as well as flags) refuses a pedigree with a cycle of
  ancestors, an individual who is their own parent, or a parent in a
  different family, before changing anything, and warns on stderr about a
  father recorded as female or a mother as male. Pedigrees that were loaded
  earlier are still read, and `db families` reports what is wrong with them.

- `db trio` recognises an `INFO/AF` that is the cohort's own allele
  frequency (GATK-style family VCFs, where a private het in a trio is
  `1/6`) and skips the `--max-af` gate with a note on stderr, instead of
  silently removing every private candidate. An explicit `--max-af` is
  always applied (and still reported as `cohort_derived_suspected`). In the
  web tab, leave *max AF* blank for the same behaviour. "The cohort's own
  frequency" is relative (1% of `ac_called / an_called`, plus 0.0005 from
  0.01 up for a three-decimal print), so in a cohort of a hundred or more
  samples a rare population frequency such as 0.0001 is not mistaken for it.
- `db trio` no longer opens the annotation store once per candidate. The
  compound-het gene grouping reads the gene table once, and the rendered
  candidate rows share one open connection. With the AF gate skipped, a
  family VCF can have hundreds of thousands of candidates: a 200,000-site
  trio takes about 3 s where the per-candidate opens would have taken
  minutes. Output is unchanged.
- `db trio --format json` fetches each model's gene, gnomAD and ClinVar
  annotations in one batch per source instead of one store query per
  candidate (new `annotations.clinvar_many`). With gnomAD loaded on a
  20,000-site trio the document takes 0.5 s instead of 2.4 s; the output
  is unchanged.
- `db trio --gnomad-max-af` looks every candidate up in gnomAD with one
  query per model instead of one store open and query per candidate. With
  the AF gate skipped on a family VCF a trio has thousands of candidates, and
  the per-candidate lookups cost 6 s (JSON) to 40 s (text listing) at 5,000
  sites, minutes at WGS size, whether or not gnomAD was loaded. The same
  trio now takes about 1 s and 0.4 s. Which candidates are kept is
  unchanged. `annotations.gnomad_af` and `clinvar_lookup` also pass the
  position as the column's own type, so DuckDB skips row groups by position:
  a lookup is about 15 times faster on a table of millions of rows.
- The `--max-af` gate keeps a site whose AF equals the threshold on both
  backends. `variants.info_AF` is a 32-bit float on chDB, so a site at
  exactly `--max-af 0.001` was dropped there but kept on DuckDB; the gate
  now allows 1e-7 of rounding. This can only add a candidate sitting on the
  threshold.
- The MCP briefing no longer says `db trio` applies `GQ>=20` "exactly": it
  states the CLI's NULL-tolerant gates against the stricter generic rule,
  lists `comphet` among the models, warns about a cohort-derived `INFO/AF`
  and says how a haploid call is stored.
- `db trio` decides whether `--max-af` was typed from where the value came from
  (the command line or the environment), not from "not the default". With no
  preset this is the same test; with one, a preset's `max_af` is never typed, so it
  cannot defeat the cohort-derived-AF skip. The `--help` text of the gate options
  is longer.
- A partially missing reference call (`./0`, `0/.`) is no longer stored as
  `gt = 0` under `--keep-reference`. cyvcf2 reports it as hom-ref, so a
  half-called parent read as a proven `0/0` and `db trio --category denovo`
  could report a de novo on it. Such a call now gets no `genotypes` row, as a
  `./.` does; `./1` is still stored as a het (`gt = 1`). `n_called`,
  `an_called` and `ac_called` are unchanged. Re-ingest to apply the rule to an
  existing database. See docs/SCHEMA.md (partial calls).

### Fixed

- The `--max-af` gate compares `info_AF` with `CAST(x AS REAL)` instead of
  `x + 1e-7`, and `db segregate` rounds both sides to 32 bits. A site at
  exactly `--max-af` is kept and a site above it is dropped on chDB and
  DuckDB, where the old margin also let through an AF up to 1e-7 above the
  threshold. No built-in preset changes. Hand-written SQL on chDB still
  compares a Float32 column with a plain decimal as a Float64
  (`info_AF < 0.01` counts a stored 0.01): `docs/SCHEMA.md` shows the
  `CAST(0.01 AS REAL)` form.
- `combine --gatk3`: the `--filtered-are-uncalled` help said filtered records count toward `--min-callsets`; they never do. A record contig missing from the `--reference` index is now an error, as in GATK3. The conflict message names `--count-by site`.
- `db trio` with a preset and 65 to 500 scope intervals: the effective-gate
  counts read the edge-bucket rows as Arrow and judge them a contig at a
  time, instead of rendering each row as text and testing it alone (0.58 s
  to 0.52 s on the 20,000-site timing store, DuckDB). DuckDB Arrow reads use
  `to_arrow_table`, so DuckDB 1.4+ no longer warns on every one.
- DuckDB backend: a command on a database another `vcfclick` process has
  open waits for it (up to `VCFCLICK_DUCKDB_LOCK_WAIT` seconds, default
  60) instead of failing with "Could not set lock on file". The desktop
  apps run `db qc` and `db relatedness` together, and QC came up empty.
- `db query`: an SQL error prints one `Error:` line with the engine's
  message on both backends instead of a Python traceback.
- `db relatedness --min-kinship` below 0.0442 reports the pairs at or above
  it. The pairs were selected by kinship and then dropped again for being
  classified `unrelated`, so `--min-kinship 0.01` returned the default list.
- `db relatedness --max-sites` takes 1 to 16,000,000. `--max-sites 0` was a
  `ZeroDivisionError` traceback, a negative value kept no sites and reported
  "no related pairs", and above 2^24 sites the float32 pair counts are no
  longer exact. Out-of-range values are now a usage error (exit 2).
- A typed `--max-af-x` was ignored when a cohort-derived `INFO/AF`
  skipped `--max-af` (only `--max-af` counted as typed), so the X model
  ran with no rarity gate while `gates.max_af_x` reported the cap. The
  X model now applies the typed `--max-af-x`, says so in a note, and
  `db trio --format json` gains `gates.af_gate_x` (additive, after
  `max_parent_alt_reads`): the X cap's own state.
- A preset's `regions_build` was applied only with the preset's
  `regions`, so a preset that set only `exclude_regions` on a database
  of another build reported `scope.regions_build: null`, gave no
  `scope_build_mismatch` warning and removed the wrong loci. It now
  follows either region list, in `db trio` and in
  `preset save --from-result`.
- The `strict_missing_dropped` count for `comphet` counted every
  dominant-pattern het strict_missing dropped unless the run had an
  include scope, so a run with no scope or with exclusions only warned
  about hets in genes that form no compound het ("`--no-strict-missing`
  lists them" when it does not). It now counts, in every scope form,
  only the dropped variants in a gene the report shows without
  strict_missing. The listed candidates were right; the warning count
  was inflated.
- Preset names and keys. `name_problem` accepted a name with a trailing
  line break (`rare-recessive\n`), so `preset save` wrote a file with a
  line break in its name that `preset list` showed as a second
  `rare-recessive`; such a name is now refused. `filters.x_guard` passed
  as an `x_` extension key; it is now refused as a safety check. A stored
  file whose declared `name` is not a valid name (`"Old Name"`) was
  unavailable; it now takes its file name with a `name_mismatch`
  warning, as a file with any other declared name does. `preset set`
  read every text, gene and region value as JSON, so `genes=TP53` said
  "is not a number" and `category=[recessive` crashed with a traceback;
  a bare value is now the text itself, and bad JSON is an error naming
  the key.
- The annotation store opens read-only for every lookup and runs no DDL,
  so two `db trio` runs, the web UI and the MCP server read it at once,
  and a mode-444 store answers. A store another process is writing used
  to read as "nothing loaded" in `db trio` (exit 0, empty `genes`,
  `clinvar` and `gnomad_popmax`) and as a raw DuckDB traceback in
  `db trio --genes`. Every command now stops with exit 1 and
  `the annotation store PATH cannot be opened for reading: another
  process (PID n) has it open for writing`. Loaders keep the writer.
- Annotation loaders (`annotations load`, `load-transcripts`,
  `load-clinvar`, `load-gnomad`, `load-hgnc`) parse the input first and
  swap the rows in one transaction. `annotations load` with a truncated
  GFF, or one with no `gene` rows, used to empty `refseq_genes` before it
  failed; the old rows now stay. `load-transcripts` also accepts a GFF
  with no CDS rows.
- `annotations load-gnomad` reads the group-max AF from `AF_grpmax` (v4)
  or `AF_popmax` (v2.1.1, v3.x). A v3 or v2 file used to store no
  group-max AF, so popmax fell back to the overall AF and
  `--gnomad-max-af` kept variants common in one ancestry. The loader
  warns with the count of records that carry neither key. It also
  streams the VCF in batches of 1,000,000 records through a scratch
  DuckDB file and reads only the AF keys from INFO, so a full
  per-chromosome sites VCF no longer has to fit in memory twice.
- ClinVar and gnomAD lookups match a contig however the cohort spells it,
  as gene lookups already did. A cohort with bare contigs (`17`, `X`,
  `MT`) found no ClinVar or gnomAD record, so `db trio` showed a blank
  `clinvar` column and `--gnomad-max-af` kept every candidate as absent;
  `benchmark` stratification called every variant novel. `clinvar_lookup`,
  `gnomad_af`, `clinvar_many` and `gnomad_af_many` (and the MCP tools)
  now try every alias and answer under the caller's spelling. The ClinVar
  and gnomAD loaders store the canonical `chr` name (`load-gnomad` used to
  keep the file's spelling), and the gate report's gnomAD coverage check
  compares canonical names.
- `annotations load-clinvar` without `--vcf` reused its first download
  forever, although its docstring said the cache was replaced, so ClinVar
  never refreshed. The cache is now fetched again when older than 7 days.
  The ClinVar and GENCODE downloads write a `.part` file with a 60 s
  socket timeout, check the size against `Content-Length`, and rename it
  into place only when complete: an interrupted download used to leave a
  truncated cache that every later run failed on.
- `db trio --genes NEWSYM` resolves a gene HGNC renamed after the GENCODE
  release in the store, which still holds it as OLDSYM: the current symbol
  now follows HGNC's previous-symbol row to the stored gene (`resolved_by`
  counts it as `previous`). Before, an approved symbol absent from the
  store was unresolved, and the default strict mode refused the run.
- `db export --gene`, `db popgen --gene`, `db gene`, the TUI and the MCP
  `position_for_gene` tool take the tokens `db trio --genes` takes. A
  token that is no stored symbol now resolves as an Ensembl gene id and,
  after `annotations load-hgnc`, a previous symbol, alias, HGNC or Entrez
  id; it used to be "not found". A stored symbol answers as before.
- `annotations load` keeps both copies of a pseudo-autosomal gene (SHOX,
  XG: GENCODE lists a chrX row and a `_PAR_Y` chrY row). It kept the first
  row of a symbol, so the chrY copy was dropped: chrY PAR variants had no
  gene label and `--genes SHOX` built only the chrX interval. `refseq_genes`
  is now keyed on `(gene_symbol, chrom)`; a replacing load rebuilds an
  older table. A symbol listed twice on one contig keeps its first locus,
  and the loader logs how many rows it dropped. `scope.genes.genes` still
  counts SHOX as one gene, and the "matched on chrX only" note appears only
  for a store loaded before this change.
- `db export` sizes its windows by genotype rows: 1,000,000 rows divided
  by the sample count, between 200 and 50,000 variants. Windows are cut at
  every Nth selected variant in position order, so a clustered exome no
  longer lands in one window. With `--where`, `--pass-only` or a region,
  the genotype query reads only the selected variants' calls; before, it
  read every call in the window's position range.
- `db export` writes a String INFO value as stored. A value with a dot
  (`AA=.`, the unknown ancestral allele, or `AA=G.T`) was parsed as a
  number and the export stopped with `could not convert string to float`.
- `db export` writes Float INFO and QUAL values with the fewest digits that
  read back as the stored value (up to 9 for Float32, `repr` for Float64).
  Six digits lost one: `AF=0.123456789` came back `0.123457` and
  `QUAL=1234567.5` came back `1.23457e+06`, so a re-ingest changed them.
- `db query --format` on DuckDB prints what chDB prints. `JSON` came out
  as arrays with no column types (the desktop apps read `meta[].type` and
  one object per row), `CSVWithNames` and `TSVWithNames` dropped the
  header, `JSONEachRow` and `TSVWithNames` fell through to a box table,
  every float went through six significant digits (`1234567.25` printed
  as `1.23457e+06`), CSV left strings unquoted, TSV escaped no tab,
  newline or backslash, and an unknown format name printed a box table.
  Now `JSON`, `JSONCompact`, `JSONEachRow`, `TSV`, `TSVWithNames`, `CSV`
  and `CSVWithNames` match chDB byte for byte, except that a type name has
  no `Nullable(...)` / `LowCardinality(...)` wrapper and `statistics`
  holds `elapsed` only. A format DuckDB does not render raises
  `Format X is not supported on the DuckDB backend`. Code that parses
  DuckDB's `JSONCompact` now reads a REAL as its Float32 text (`0.33`, not
  `0.33000001311302185`) and an integral float as an integer, as on chDB.
  So `db trio` on DuckDB prints `"af": 0.05` and `AF=0.05`, as chDB
  does, where it printed `0.05000000074505806`; the DuckDB trio goldens
  are now identical to the chDB ones.
- One string-literal quoting rule per backend. `sql_quote_str` doubled
  backslashes on DuckDB too, where a backslash is a plain character, so a
  sample id or cohort such as `DOM\kid` quoted to a literal that never
  equalled the stored value: the sample vanished from `db trio`, the
  pivot and join queries, and `db export --samples` wrote `0/0` at every
  site. DuckDB now gets quote-doubling only. `db diff`, `db export` and
  `db gene` quoted with private helpers of their own (one left
  backslashes unescaped, so chDB read `c\ne` as an escape and `db diff`
  called the cohort unknown; one wrote `\'`, which DuckDB cannot parse);
  all three now use `storage.sql.sql_quote_str`, and `db diff` reads the
  cohort names back as JSON, so a name with a backslash is matched.
- `db stats` on DuckDB counts a cohort's samples as distinct
  `(ingest_id, sample_id)` tuples, as chDB does. It concatenated the pair
  with no separator, under which the samples `('a', 'bc')` and
  `('ab', 'c')` were one string and counted once.
- `db dump` quotes its staging path. The path sits in the output directory
  the user named, so `--out "O'Brien"` was a SQL syntax error on both
  backends.
- `db trio` on DuckDB no longer dies on a het call with more than 65535
  reads. The allele-balance gate added `ad_ref + ad_alt` as 16-bit
  unsigned columns, which DuckDB refuses to overflow (`AD=30000,40000`
  raised `Overflow in addition of UINT16` and killed every model of the
  run); both are widened to 64 bits first, as `allele_fraction_sql` and
  the X-linked models already did. The pinned trio SQL text changes in
  that one clause.
- `vcfclick web` on DuckDB returned another request's rows, or an empty
  result, when two requests ran at once (the UI fires `/api/meta` and
  `/api/query` together). The one cached DuckDB session ran every statement
  on the connection's shared cursor from the server's threadpool; 4 threads
  running 200 queries each got 451 of 800 results wrong. Each query now runs
  on a cursor of its own (a duplicate connection to the same database), and
  the session cache opens one session per database under concurrent first
  calls.
- Parallel `db ingest` (the default) lands the same rows as `--serial`.
  Four shapes lost or duplicated rows while exiting 0:
  - a small or sparse VCF whose records share one BGZF block gave every
    16 kb tabix window a byte delta of 0, and those windows were skipped,
    so the planned region was the last 100 kb bucket alone (150 variants
    20 kb apart on one contig stored 5);
  - the last tabix window of a contig was credited to the 100 kb bucket of
    its first base only, so when it straddled a bucket boundary the
    variants past the boundary were never read (20,000 sites at POS
    1000..200990 stored 19,901);
  - a region query returns every record that overlaps the region, so a
    deletion starting before a region boundary was staged by two workers
    and stored twice;
  - on the cyvcf2 pre-pass path (no `.tbi`), a contig whose first record
    sits at an exact multiple of 100,000 fell outside every region.
  After staging, the ingest now compares the staged variant count against
  the record count from the tabix index's pseudo-bins (or from the pre-pass)
  and fails with both numbers, before any database write, when they differ;
  a stale `.tbi` is the usual cause. Re-ingesting a header-only VCF under an
  id that held data recorded 0 variants on the serial path but raised on
  the parallel path after the prior rows were gone; it records 0 now. A
  failed parallel ingest removes its staging directory (the library's
  `keep_staging=True` keeps it) instead of leaving the staged Parquet
  under the database.
- `ingest_parallel(staging_dir=...)` (library API; the CLI does not expose
  it) stages into a fresh `<ingest_id>.*` subdirectory of the given
  directory and removes only that subdirectory. It used to glob stale
  `variants_*.parquet` files already in the directory into the import and
  then delete the whole directory, with whatever else it held.
- The published wheel ships `vcfclick_web` again. The sdist include list
  omitted the package, and `uv build` builds the wheel from the sdist, so
  `pip install vcfclick[web]` followed by `vcfclick web NAME` failed with
  `ModuleNotFoundError: vcfclick_web` (0.14.3 wheel and sdist; bioconda
  builds from the same sdist). `tests/test_packaging.py` builds both from
  an export of the tracked tree and checks them, and a CI job installs the
  wheel into a clean venv. The sdist patterns are root-anchored, so a
  nested copy of the tree under an untracked directory (a `.claude/worktrees/`
  checkout) no longer reaches a locally built sdist.
- Gene symbols that HGNC spells with lower-case letters (`C9orf72`,
  `C19orf12`, `C12orf57`) now resolve. `position_for_gene` (used by `db gene`,
  `db export --gene`, `db popgen --gene`, the MCP tool and the TUI) upper-cased
  the symbol it was asked for and matched the stored one exactly, but the
  GENCODE loader stores a symbol as HGNC spells it. The match now ignores case
  (an exact spelling wins), and the lookup closes the store connection it opens.
- Gene lookups match a contig however the VCF spells it. `GeneIndex.at` and
  `gene_at` needed the store's `chr17` spelling, so a VCF with bare contigs
  (`1` to `22`, `X`, `MT`) got no genes: `db trio` showed an empty `genes`
  list on every candidate and found no compound het. Every alias in
  `storage.contigs` (`7`/`chr7`, `X`/`chrX`/`23`/`chr23`, `MT`/`chrM`) now
  matches. This changes `db trio` output for such VCFs: candidates gain their
  genes, and compound hets are found. `db gene` (and the MCP
  `variants_in_gene` tool) takes the same alias groups, so a chrX gene also
  matches a VCF that names the contig `chr23` or `23`; its `sql` text lists
  them.
- A database without a `pedigree` table, or one with no pedigree loaded, now
  says `no pedigree loaded` from `db trio` and `db families` (and gives no
  probands in the web UI) instead of failing in SQL. A pedigree row that
  chDB shows twice before a background merge is read once, newest wins.
- `db ped` deleted the old pedigree with the ingest id pasted into the
  statement; it now goes through the same quoting as every other literal.
- The `genotypes.gt` comments in `schema/02_genotypes.sql`,
  `schema/duckdb/02_genotypes.sql` and `docs/SCHEMA.md` described a
  `-1` "hemizygous" code that the encoder has never written. A haploid ALT
  call (male non-PAR chrX/chrY, chrM) is stored as `gt = 2` with
  `phased = 1`; `gt` is never negative.
- A numeric `FORMAT` field routed to `format_extra` (Mutect2 `F1R2`/`F2R1`/
  `SB`, DRAGEN fields, `MIN_DP`, ...) was stored as the numpy repr
  (`'[5]'`, `'[1 2 3 4]'`, `'[-2147483648]'` for a missing value). It is now
  spelt as the VCF spells it: `'5'`, `'1,2,3,4'`, `'.'` for missing, with
  end-of-vector padding dropped, so `CAST(format_extra['MIN_DP'] AS INT)`
  works. Databases ingested earlier keep the old strings until re-ingested.
- An INFO field that is routed to a scalar column but carries several values
  (GATK's `SB` declared `Number=4`, or `AC=1,0` under `Number=.`) aborted the
  whole ingest with a raw `ArrowInvalid`. The values now go to `info_extra`
  (`'1,2,3,4'`) and the column stays NULL.
- A `FORMAT` integer above a column's range (`DP=70000` on a mitochondrial or
  amplicon call; the `gq`, `dp`, `ad_*`, `pl_*`, `mq` and `pq` columns are
  UInt16) aborted the ingest with `Value 70000 too large to fit in C integer
  type`. The value is now clamped to the column maximum (65535), and the
  ingest logs how many values it clamped (a parallel ingest sums its
  workers' counts, so the total reaches the terminal). `ps` is UInt32 and keeps a phase set's full value.
- A VCF with samples but no `GT` in `FORMAT` (or one record without it)
  crashed with cyvcf2's `error parsing genotypes`. Such a record now stores
  its variant row with the called counts "not recorded" (NULL) and no
  genotype rows, as `called_counts` already reported it.
- A record with no ALT allele (`ALT` is `.`, as `bcftools mpileup` without
  `-v` writes) was reported as `Multi-allelic site ... (0 ALTs)` with a
  `bcftools norm -m -` remedy that leaves the record in place. Serial and
  parallel ingests now say the record has no ALT allele and name
  `bcftools view -e 'ALT="."'` to drop such records.
- A serial ingest staged its Parquet batches in `<home>/dbs/vcfclick_ingest_*`,
  beside the databases, so `db list` showed a phantom database while it ran
  and for good after a killed run. It now stages under the database's own
  `staging/serial-<ingest_id>` directory, as the parallel path stages under
  `staging/<ingest_id>`; the next ingest under that id removes a directory a
  killed run left behind. `db list` skips a leftover `vcfclick_ingest_*`
  directory and any name no database can have.

## [0.14.3]

### Added

- Siblings as probands. `vcfclick db ped --proband` repeats, so a family
  with several children can be declared without a PED file; `db trio`
  without `--proband` analyses every child in the pedigree in turn (text:
  one block per child; `--format json`: a `trios` list). The desktop apps
  list the family's children and switch proband among them.

- Called-genotype accounting at ingest: `variants.n_called`, `an_called`
  and `ac_called` (ploidy-aware, from the GT allele arrays: a haploid call
  counts one allele, a partial `./1` its one called allele), and a new
  `missing_genotypes` table with one row per fully missing (`./.`) call,
  so a no-call is no longer indistinguishable from `0/0`. On by default
  in every ingest path (serial, parallel, `ingest-batch`);
  `--no-record-missing` skips the table. Carried through `db dump`,
  `db ingest-parquet`, `db push`/`db pull`.
- `vcfclick db panel NAME FILE`: load sample -> population labels into a
  new `populations` table, from the 1000 Genomes panel format or any
  TSV/CSV (`--sample-col`, `--pop-col`, `--super-pop-col`, `--sex-col`).
  Reports panel samples not in the database and vice versa. A panel
  replaces the whole labelling of each ingestion it applies to, and
  re-ingesting an ingest_id removes the labels of samples no longer in it.
- `vcfclick db popgen summary|sfs|fst|windows`: per-population S, θ_W, π,
  Tajima's D, normalised Fay & Wu's H, Ho/He/F; folded and unfolded SFS
  with hypergeometric projection for missing data; pairwise Hudson F_ST
  (Bhatia et al. 2013, ratio of averages); sliding windows. Ancestral
  alleles from `INFO/AA` (`--ancestral aa|aa-high|ref|none`). Autosomes
  of one ingestion; biallelic SNVs, PASS, call-rate and MAF filters, all
  reported. Identical results on chDB and DuckDB; estimators validated
  against hand-computed values, scikit-allel and dadi. Ingestions without
  missing-call tracking need `--allow-untracked`. Counts are read per
  chromosome as Arrow, with one scan of `genotypes`, so memory stays
  bounded on 1000 Genomes-sized cohorts. See docs/POPGEN.md.
- MCP `SCHEMA_DESCRIPTION` and the web UI's table list cover the new
  columns and tables.

### Changed

- `db popgen summary` reports `projected_sites`, and summary, sfs and
  windows warn when `--project` exceeds some sites' called haplotypes
  (Tajima's D, Fay & Wu's H and the SFS then use fewer sites than θ_W and
  π, or are NA). `db popgen sfs` returns `unfolded: null`, not an
  all-zero spectrum, when no site could be polarised.
- Ingest flushes staging batches on genotype + missing-call row count as
  well as site count, bounding memory on large cohorts; `--record-missing`
  and docs/SCHEMA.md now state the size of `missing_genotypes`.
- `db panel` replaces an ingestion's labels under that ingestion's lock,
  and reads a UTF-8 BOM (panels saved as CSV by Excel).
- `db info` labels the missing-call count `missing_gt:`.
- Web UI: `/api/meta` lists a table's live columns, so a database from
  before the called-count columns does not advertise them.

- Opening an older database for ingest (or `db panel`) adds the new
  columns and tables in place (idempotent, under a per-database lock); older rows read as NULL ("not
  recorded"). `db dump` skips tables an older database does not have,
  and `db ingest-parquet` / `db pull` accept older dumps and bundles.
- `db info` also reports `missing_genotypes` and `populations` counts.

### Fixed

- **MCP server broken on fresh installs.** `mcp` was required as
  `>=1.0.0` with no upper bound; mcp 2.0 (October 2026) renamed `FastMCP`,
  so a new install of 0.14.2 got mcp 2.x and `python -m
  vcfclick_mcp.server` failed to import, as did the web UI's
  natural-language questions. Pinned `mcp>=1.0.0,<2`.

## [0.14.2]

### Added

- `vcfclick db export`: write an ingestion back to VCF, whole or sliced by
  `--region` (repeatable), `--regions-bed`, `--gene`, `--samples`, `--where`,
  `--pass-only` or `--sites-only`. `.vcf.gz` is BGZF, so `tabix` indexes it;
  `-o -` streams to stdout. Samples without a stored call are written `0/0`
  (`--absent-as nocall` for `./.`); `--keep-reference` ingestions keep true
  no-calls. A header note records what the sparse store can't recover
  (phase, PL/GL, FILTER `PASS` vs `.`). Round-trips losslessly otherwise:
  ingest -> export -> re-ingest gives identical variants and genotypes.
- `vcfclick db relatedness`: KING-robust pairwise kinship per ingestion —
  duplicates, parent/child vs full siblings (by IBS0), second and third
  degree — plus a check of every declared parent in a loaded pedigree.
  Refuses to classify when the data covers too small a region (a single
  gene makes unrelated haplotype-sharers look like duplicates); `--force`
  overrides. See docs/QC.md#relatedness.
- `vcfclick db gene NAME SYMBOL`: every variant in a gene (± `--flank`)
  with carrier and hom-alt counts; table, JSON or TSV. Matches `chr17` and
  `17` naming.
- MCP tool `variants_in_gene`: the same query for MCP clients, returning
  the SQL it ran.
- `vcfclick db trio --format json`: every model's count, blocked status and
  candidates (with gene, gnomAD popmax and ClinVar when loaded; comphet
  grouped by gene) in one document; `--limit` per model.
- `vcfclick db ped NAME --proband C --father F --mother M`: declare a trio
  without writing a PED file.
- `scripts/compare_somalier.py` and a documented procedure
  (docs/VALIDATION.md) to cross-check `db relatedness` and the `db qc` sex
  call against somalier, using vcfclick's own thresholds on both sides.
  Optional; not run in CI.

### Changed

- The web UI's read-only SQL guard is now an AST check (sqlglot, in the
  active backend's dialect) instead of a keyword regex: exactly one
  SELECT/WITH/SHOW/DESCRIBE/SUMMARIZE/EXPLAIN statement with no write node anywhere
  (DML, DDL, `COPY`, `SELECT ... INTO`, `SET`/`USE`/`ATTACH`). SQL that
  sqlglot cannot parse is refused. MCP `run_sql` now applies the same guard
  and returns an `error` instead of running a write.
- Web UI: unexpected errors from the query, natural-language and trio
  endpoints are logged to the `vcfclick web` terminal; the browser gets a
  generic message (plus the generated SQL for natural-language questions)
  instead of raw exception text.

## [0.14.1]

### Fixed
- **macOS: pin chDB to a build that actually loads.** chDB's prebuilt
  `_chdb.abi3.so` aligns its `__LINKEDIT` string table to 4 bytes in most
  releases; macOS 26+ (Darwin 27) dyld requires 8 and refuses to load them
  ("mis-aligned LINKEDIT string pool"), making the default backend unusable.
  Pin `chdb==4.2.0` + `chdb-core==26.5.0` under a `sys_platform == 'darwin'`
  marker — the one published combination whose binary is 8-byte aligned. Linux
  is unaffected. See docs/BACKENDS.md for the diagnostic and how to lift it.

## [0.14.0]

### Added
- **`db stats` works on the DuckDB backend.** It previously raised "not yet
  implemented" — a dead command for every conda user, since bioconda ships the
  DuckDB backend. The dialect differences now live in `storage/db.py`
  (`typed_columns_sql`, `populated_expr`, `map_keys_from`). Validated by running
  the existing chDB-written stats suite unchanged against DuckDB.
- **Transcript / exon / CDS annotations** (the Phase-2 hierarchy, previously
  stubbed). `vcfclick annotations load-transcripts` populates them from the
  *same* GENCODE GFF3 the gene loader already caches — no new download. Enables
  `cds_regions_for_gene` (coding-only ranges from the MANE Select transcript —
  the clinically meaningful alternative to whole-gene spans, which include
  introns and UTRs), `canonical_transcript`, `transcripts_for_gene`, `exon_at`,
  and `splice_site_distance`. Three new MCP tools expose them. Validated against
  real GENCODE data: BRCA1 resolves to MANE Select ENST00000357654.9 with a
  5,592 bp CDS, matching its known coding length.
- **`combine --atomize`** (with `--reference`) — split complex alleles into
  primitives after left-alignment, so a caller packing substitutions into one
  record converges with one that emits them separately.

### Fixed
- **Tests pick the backend from `storage.backend()`, not the environment
  variable.** Several tests branched on `VCFCLICK_BACKEND` to choose
  backend-specific SQL; with the variable unset and vcfclick falling back to
  DuckDB, they sent chDB SQL to DuckDB. Tests that genuinely require chDB now
  skip rather than fail where its prebuilt wheel cannot load.

## [0.10.0]

### Added
- **`combine`: GATK CombineVariants parity options** (all opt-in; defaults
  unchanged). `--pass-only` counts only PASS calls toward `--min-callsets` and
  names filtered inputs `filterIn<name>`; `--count-by site` counts by position
  rather than exact allele (GATK's `--minimumN`); `--reference REF.fa` splits
  multi-allelics and left-aligns/trims internally so raw caller VCFs combine with
  no `bcftools norm` step; `--carry-info` carries QUAL/FILTER/INFO (with header
  lines) from the priority input. Validated against a 48-sample GATK3
  CombineVariants shadow comparison.

### Changed
- **Cap `duckdb < 2.0`.** DuckDB storage is backward- but not forward-compatible
  (a 2.0-written file can't be read by 1.x). To keep `db push`/`db pull` bundles,
  shared annotation stores, and the demo readable across installs, stay on the
  1.x line until 2.0 support is validated. (2.0 is not yet on PyPI; this is a
  pre-emptive guard, verified empirically: a 1.5.x file opens under 1.6-dev, but
  a 1.6-dev file is rejected by 1.5.x.)

## [0.9.1]

### Added
- **`benchmark`: full hap.py `summary.csv` column set.** The summary now carries
  `FP.gt` / `FP.al` (the false-positive genotype-error vs allele-mismatch split)
  and the `TiTv`/`het_hom` QC ratios per side (`NaN` when undefined), making it a
  superset of hap.py's columns. Validated against real hap.py on the GIAB chr20
  run: FP.gt/FP.al match exactly, ratios to ~0.2–0.3%.

## [0.9.0]

### Added
- **Concordance analytics beyond hap.py.** The `benchmark` results are now
  queryable and annotation-aware — capabilities hap.py's one-pair, batch,
  no-annotation design forecloses:
  - `--stratify gnomad,clinvar,gene` — recall/precision per gnomAD AF bin,
    ClinVar significance, and gene, joined from the annotation store.
  - `--strat-region NAME=regions.bed` — stratify concordance by genome-region
    sets (low-complexity, segdup, …); overlapping intervals merged per stratum.
  - `--roc` — a query-quality threshold sweep (`roc.tsv`; recall/precision
    trade-off per variant type).
  - `--audit` — `fn_annotated.csv` / `fp_annotated.csv`: every false negative
    and false positive joined to its gene, ClinVar significance, and gnomAD AF.
  - **`vcfclick benchmark-cohort`** — benchmark many callers against one truth
    in a single pass; per-caller recall/precision, each caller's relative blind
    spots (variants others recover), and `--history`/`--label` regression
    tracking across pipeline versions.
  - **MCP `benchmark_errors` tool** — an LLM can ask "which variants did this
    caller miss, and do any matter?" over a concordance parquet.
  The matching core stays SQL-free; the new stratification/audit layers are the
  deliberate DuckDB query layer over the annotation store.

## [0.8.1]

### Fixed
- **`benchmark`: confident-region gating on matched pairs.** A truth/query
  pair that matched by key but fell outside the confident BED was scored as
  TP (or FN+FP for a genotype difference) instead of UNK — only the
  single-sided branches gated on the region. Matched out-of-region calls are
  now correctly UNK. Validated against hap.py on the independent GIAB T2T-Q100
  assembly caller: INDEL recall/precision 0.960 → **0.9975** (SNP → 0.9999),
  bringing both strata within ~0.2% of hap.py, and aligning UNK counts with
  hap.py's.

## [0.8.0]

### Added
- **`vcfclick benchmark`** — a native, dependency-light truth-vs-query
  concordance benchmark over a reference FASTA and confident-region BED. The
  `normalized` engine reference-normalizes both call sets (left-align + trim,
  optional MNP decomposition) and does a genotype-aware, allele/locus-keyed
  match; the `haplotype` engine adds a vcfeval/xcmp-style local-haplotype pass
  that rescues representation-different but sequence-equivalent calls (e.g. an
  MNP vs two SNPs); an `exact` diagnostic engine skips normalization. Reports in
  a GA4GH-shaped `summary.csv` (+ `vcfclick.summary.csv`, `metrics.json`,
  `run_meta.json`, self-contained HTML, Parquet). Optional extra:
  `pip install "vcfclick[benchmark]"`. **Not hap.py:** SNP concordance is
  directly comparable; INDEL numbers are conservative and not yet
  hap.py-validated. See [docs/VALIDATION.md](docs/VALIDATION.md).
- **Runnable demo notebook**, self-contained (downloads its own example VCFs)
  and covering the headline flows — ingest → SQL, GIAB-validated trio de novo,
  compound-het + gnomAD rarity filtering, sample QC, and `combine`. Two
  formats: `examples/vcfclick-demo.ipynb` (Jupyter, Colab-ready, with real
  captured outputs so it renders on GitHub and doubles as a smoke-test) and
  `examples/vcfclick_demo.py` (a plain-Python, git-friendly, reactive
  [marimo](https://marimo.io) notebook).

## [0.7.0] — 2026-06-17

### Added
- **gnomAD population-allele-frequency annotation.** A `gnomad_af` table
  in the annotation store, loaded from a gnomAD sites VCF with
  `vcfclick annotations load-gnomad <vcf>` (gnomAD is too large to bundle,
  so you supply a region slice — a small one pulls in seconds via
  tabix-over-HTTPS from the public gnomAD bucket). Exposed as the
  `gnomad_lookup` MCP tool and a `db trio --gnomad-max-af` filter that
  drops candidates whose gnomAD popmax AF exceeds the threshold —
  defensible rare-variant filtering on true population frequency rather
  than the cohort's own (often missing) `info_AF`. Variants absent from
  the loaded slice are treated as rare, never AF 0.
- **`vcfclick db qc` — per-sample QC metrics.** One pass over the cohort
  (both backends): heterozygous / homozygous-alt counts and ratio,
  transition/transversion ratio (SNVs), and a chromosome-X heterozygosity
  sex check. When a pedigree is loaded the inferred sex is compared to the
  declared sex and a mismatch is flagged — the classic sample-swap signal.
  Honest about the sparse store: call-rate / missingness is not reported
  because no-calls aren't stored. `--format json` for pipelines. See
  [docs/QC.md](docs/QC.md).
- **Compound-heterozygous trio model** — `vcfclick db trio --category
  comphet` reports genes where the proband carries two rare hets in
  *trans* (one inherited from each parent), the recessive mechanism
  per-variant filters miss. Candidate variants are rare proband hets
  with a clear parent-of-origin (needs `--keep-reference`); they are
  grouped per gene via the annotation store (`vcfclick annotations
  load`), since genes can't be SQL-joined to the cohort. Reported per
  gene, not per variant.
- **`VCFCLICK_ANNOTATIONS_DB`** — environment override for the annotation
  store path, so a custom/shared store (or a test store reachable by
  subprocesses) can be used instead of the bundled default.

### Tests
- **GIAB benchmark validation for trio analysis** (`docs/VALIDATION.md`).
  The inheritance models are tested against real genotypes from the
  Genome in a Bottle Ashkenazi trio (HG002/HG003/HG004, NIST v4.2.1
  GRCh38), not only hand-built fixtures — recessive, dominant, and
  compound-het (CFTR) reproduce on published data. De novo is validated
  against an **independent** ground truth: GIAB's high-confidence BED. In
  a 5 Mb chr20 region 50 HG002-only variants look de novo to the naive
  rule, but only 4 have both parents confidently hom-ref per the BED;
  vcfclick's `--keep-reference` de novo recovers exactly the 4 confident
  sites; the checked-in test exercises a 7-site subset (the 4 plus 3 of
  the no-call sites) and `bcftools +mendelian2` independently flags the
  same 4 (asserted in CI). A documented one-time `slivar` run on the same
  fixtures flags the same 4 de-novo and 2 recessive sites, with the same
  no-call exclusions. Source URLs are in the fixture headers.

## [0.6.0] — 2026-06-16

### Added
- **`vcfclick web` — optional local browser UI** (the `[web]` extra,
  FastAPI + uvicorn). Starts a localhost server and serves a single-page
  app over a cohort database with four panels: a SQL explorer (read-only
  guard), a natural-language→SQL box (same MCP schema briefing, BYO
  Gemini/Anthropic key kept in the browser), a trio panel (reusing the
  `db trio` SQL builders), and a combine panel (reusing `combine_vcfs`).
  It is a thin HTTP layer over existing internals — the SQL path is the
  same `get_session().query()` as `db query` and MCP `run_sql` — binds to
  `127.0.0.1` only, and ships the UI embedded in the wheel (no JS build).
  See [docs/WEB.md](docs/WEB.md).

## [0.5.1] — 2026-06-16

### Added
- **GATK3 equivalence test for `combine`.** A frozen golden file of real
  GATK 3.8-1 `CombineVariants` output
  (`tests/fixtures/gatk3/combine_priority.gatk3.vcf`) plus a test
  asserting `vcfclick combine` reproduces its site union, `set=`
  provenance, and PRIORITIZE genotype resolution. `docs/COMBINE.md` gains
  a side-by-side GATK3-vs-vcfclick comparison.

### Documentation
- README feature list and docs now advertise `combine` and trio/family
  analysis; the User Guide gains "Combine Call Sets" and "Trio / Family
  Analysis" sections and the FAQ a `merge` vs `combine` entry. Corrected
  the stale "does not auto-load pedigree" limit (now `db ped`).

## [0.5.0] — 2026-06-16

### Added
- **`vcfclick combine` — multi-callset merge with provenance.** A native
  reimplementation of GATK3's `CombineVariants` (dropped in GATK4 and not
  replaced by `bcftools`). Unlike `merge` (disjoint samples → one joint
  VCF), `combine` unions call sets that may *share* samples — two callers
  over the same cohort, or a pre/post-filter pair:
  - sites are unioned by `(chrom, pos, ref, alt)`;
  - each output record carries a `set=` INFO field naming the inputs it
    appears in (`Intersection` when present in all);
  - a sample shared across inputs is resolved by PRIORITY (input order):
    its genotype comes from the first input with a non-missing call;
  - `--min-callsets N` keeps only sites seen in at least N inputs
    (consensus calling — the "variants present in all / a fraction of
    the call sets" feature GATK4 specifically lost).
  - the `GQ`/`DP`/`AD` FORMAT fields are carried through from the same
    priority-source record that supplied each genotype, so depth and
    allele balance describe the call that was kept and a combined VCF
    feeds straight into the `db trio` quality gates. Output FORMAT lists
    only the passthrough fields some input actually carries.
- **Trio / family analysis.** A four-part pipeline for Mendelian
  inheritance-model candidate filtering:
  - `vcfclick merge a.vcf.gz b.vcf.gz … -o joint.vcf.gz` — combine
    per-sample VCFs into one joint multi-sample VCF (wraps
    `bcftools merge` with disjoint-sample validation, auto-indexing,
    and `-m none` to stay ingest-ready). Trios are usually delivered
    as separate per-sample VCFs; this produces the single joint VCF
    that trio analysis needs.
  - `pedigree` table + `vcfclick db ped <name> <file.ped>` — load
    standard PED/FAM relationships (family/father/mother/sex/affected),
    validated against the cohort's samples, round-tripped through
    `db dump` and `db push/pull`.
  - `vcfclick db ingest --keep-reference` — additionally store
    confident hom-reference (gt=0) calls at variant sites (no-calls
    still dropped), so de-novo analysis can PROVE a parent is 0/0
    rather than guessing from absence. Opt-in; normal cohorts stay
    sparse.
  - `vcfclick db trio <name> --proband <id>` — report candidate
    variants under de-novo, recessive, and dominant models with
    slivar-style genotype quality gates (GQ, depth, het allele
    balance) and population-AF rarity. A no-call parent is correctly
    excluded from de novo (the INNER JOIN to a provable parent 0/0
    finds no row), so it reports defensible candidates, not the naive
    "neither parent carries it" false positives.
  - The MCP schema briefing teaches the LLM the pedigree table, the
    inheritance models, and the sparse de-novo caveat, so trio
    questions can be asked in natural language with the SQL shown.

  Honest scope: candidate FILTERING, not variant calling. Quality
  gating is only as strong as the FORMAT fields present; PL-based
  Bayesian de-novo refinement is future work.

## [0.4.1] — 2026-06-12

### Fixed
- `vcfclick db pull` now restores older bundle archives whose Parquet
  files lack newer nullable/defaulted columns. Bundle restore imports
  matching columns by name instead of relying on positional `SELECT *`,
  which fixes the published 1000 Genomes BRCA1 demo bundle on the
  current DuckDB backend.

## [0.4.0] — 2026-06-12

### Added
- Optional Textual terminal UI via `vcfclick tui [--db NAME]`,
  installable with the `tui` extra. The first screen is a
  genomics-first Locus view for gene symbols and `chrom:start-end`
  ranges, with generated SQL available for inspection/editing.
- TUI service layer for locus parsing/resolution, database metadata,
  SQL execution, locus summaries, and backend-aware stats handling.
- Operations and SQL TUI panes. Operations lists local databases,
  switches the active database after metadata validation, shows
  basic counts/path information, and reports unsupported stats on
  DuckDB as a recoverable UI error.

## [0.3.2] — 2026-06-10

### Added
- Zenodo integration. `.zenodo.json` ships rich DOI metadata
  (title, description, keywords, license, author ORCID
  0000-0003-4915-664X, related-identifier links to GitHub and
  PyPI) so the DOI mints clean instead of with Zenodo's
  GitHub-fallback defaults. New `docs/CITATION.md` documents the
  citation format and the one-time OAuth setup steps. The first
  Zenodo webhook fires on this release tag.

### Fixed
- Parallel ingest works on the DuckDB backend. The docstring already
  claimed it was backend-agnostic but two latent splitter bugs
  prevented it from ever actually running through the workers:
  - `ingest._tabix.variant_density()` set the FINAL 16Kb
    linear-index bucket's byte_cost to 0, then filtered out zero-cost
    buckets, dropping the trailing position bucket on every contig.
    On 1000G phase 3 chr21 that silently lost the 134 variants past
    position 48,100,000. Now uses placeholder cost 1 so the final
    bucket survives.
  - `ingest.parallel.ingest_parallel()` checked `if regions is None`
    to fall back from the tabix splitter to the cyvcf2 pre-pass
    splitter. The tabix splitter actually returns `[]` (empty list,
    not None) when the linear index is too sparse to balance — typical
    for VCFs under a few hundred variants. Empty-list silently meant
    "0 workers, 0 variants ingested." Switched to `if not regions`.
- New `tests/test_ingest_parallel.py` locks both fixes in: the
  end-to-end test exercises parallel ingest on the 5-variant tiny
  fixture (catches the empty-list bug — without the fix, 0 rows
  land); a direct unit test on `variant_density()` catches the
  trailing-bucket bug.

### Changed
- `ingest/parallel.py` docstring + in-body comments reframed away
  from chDB-specific language now that the path is exercised on both
  backends. Architecture diagram updated to show
  `parquet_file_expr()` instead of the literal `file('p', 'Parquet')`
  fragment.

### Performance
- Parallel ingest on 1000 Genomes phase 3 chr21 (1.11M variants,
  2,504 samples) under DuckDB: **163 s with 8 workers vs 944 s
  serial — 5.8× speedup.** Per-region throughput is ~1,000 v/s per
  worker, dominated by Python row construction inside the workers.

## [0.3.1] — 2026-06-08

### Fixed
- Fixed the Bioconda recipe smoke-test database name so it satisfies
  vcfclick's database-name validator.
- Fixed `storage.drop_db()` to evict backend-qualified session-cache
  entries and close cached sessions before removing the database
  directory.
- Logged DuckDB connection close failures instead of silently
  swallowing them.

## [0.3.0] — 2026-06-08

### Added
- **DuckDB storage backend.** vcfclick now runs on either chDB
  (ClickHouse engine, the original) or DuckDB. Selection is via
  `VCFCLICK_BACKEND=chdb|duckdb`; the default auto-detects (chDB
  wins when importable, otherwise DuckDB). The DuckDB backend is
  what unblocks distribution through bioconda, where chDB is not
  available as a conda package.
  - New: `storage/_duckdb.py` (session wrapper that mimics
    `chdb.session.Session.query(sql, format)` so most call sites
    are backend-agnostic — JSONCompact / TabSeparated / CSV /
    Vertical / Pretty renderers reproduce chDB's output shapes
    including the `\N` NULL marker and Float32 precision).
  - New: `storage/_chdb.py` (extracted chDB session open with the
    EmbeddedServer async-load retry, lazy-imports `chdb` so
    DuckDB-only installs don't error at import time).
  - New: `schema/duckdb/{01_variants,02_genotypes,03_samples}.sql`
    — DuckDB-flavoured DDL with identical column names and order
    to the chDB schemas. `LowCardinality(X)` becomes `VARCHAR`,
    `Nullable(X)` collapses to `X`, `ReplacingMergeTree` engine
    config drops entirely (the application-level
    `rollback_ingest()` already enforces the same idempotent-
    replace semantics across both backends).
  - New: `storage.backend()`, `storage.parquet_file_expr()`,
    `storage.delete_where_sql()`, `storage.count_expr()`,
    `storage.table_exists()`, `storage.schema_dir_for_backend()`
    — dialect helpers used by ingest, export, CLI, and MCP code
    so SQL emission picks the right form per backend without
    spreading `if backend() == "duckdb"` everywhere.
- **Bioconda recipe** at `packaging/bioconda/meta.yaml`. Lists
  cyvcf2, pyarrow, duckdb, mcp, click as run requirements;
  omits chdb (unavailable on conda-forge as of 2026-06; see the
  closed upstream issue chdb-io/chdb#189 for why). Auto-detect
  picks DuckDB when chDB isn't installed, so `conda install
  -c bioconda vcfclick` followed by `vcfclick db create` works
  with no extra environment-variable setup.
- CI matrix gains a `VCFCLICK_BACKEND=duckdb` cell so every push
  exercises both backends.

### Changed
- `ingest/_arrow.py` column-list helper switched from backtick
  identifier quoting to double quotes. DuckDB rejects backticks;
  chDB accepts both. Same INSERT contracts otherwise.
- `cli/db_diff.py` cohort allele-frequency SQL switched from
  chDB's `sumIf()` to standard-SQL `sum() FILTER (WHERE …)` with
  `COALESCE(..., 0)` so cohorts with no matching rows produce 0
  rather than NULL on either engine.
- `export/parquet.py` (`db dump`) emits `COPY … TO 'path' (FORMAT
  'parquet')` on DuckDB and the existing `INTO OUTFILE 'path'
  TRUNCATE FORMAT Parquet` on chDB.
- `cli/db_stats.py` raises a clear ClickException on the DuckDB
  backend (the chDB-specific SQL — `system.columns`, `countIf`,
  `ARRAY JOIN mapKeys`, type-string `Nullable` inspection — has
  not been ported yet). The 10 `test_stats.py` tests are skipped
  on the DuckDB cell of the CI matrix until the port lands.

### Internal
- CLI commands split out of the monolithic `cli/db.py` into
  focused modules (`cli/db_basic.py`, `cli/db_batch.py`,
  `cli/db_bundle.py`, `cli/db_diff.py`, `cli/db_stats.py`).
  `cli/db.py` is now an importlib shim that loads them by side
  effect, matching the pattern the project's quality gate
  expects for per-file size. No user-visible behaviour change.
- Ingest module similarly split: `ingest/parallel_split.py`
  (variant-count-aware region splitter) and `ingest/vcf_rows.py`
  (row builders) factored out of `ingest/parallel.py` and
  `ingest/vcf_load.py`.

## [0.2.0] — 2026-06-08

### Added
- `vcfclick db ingest-parquet <db> <dump_dir>` — the symmetric
  inverse of `db dump`. Reads variants/genotypes/samples Parquet
  files matching the locked Arrow schemas in `ingest/_arrow.py`
  and lands them in chDB under a new (cohort, ingest_id) label.
  The full round-trip is `db dump → ingest-parquet` — the same
  three Parquet files that fall out of a dump are the wire format
  that comes back in.
  - The source `ingest_id` and `cohort` columns are rewritten to
    the caller's `--ingest-id` and `--cohort` via the SELECT list
    of an `INSERT … SELECT FROM file()`, so moving a dump between
    cohorts/labels is a single command.
  - Samples are imported as-is when `samples.parquet` is present,
    derived via `SELECT DISTINCT sample_id` against
    `genotypes.parquet` when not, or skipped entirely for a
    variants-only cohort-summary ingest.
  - Phase-1 schema validation rejects files with the wrong column
    set BEFORE the per-ingest_id file lock is acquired, so a bad
    re-ingest under a stable id leaves the prior data intact —
    same atomicity contract as the VCF path.
  - The `ingested_at` `DEFAULT now()` ReplacingMergeTree version
    column is tolerated on input but not carried through; chDB
    re-defaults it on the new INSERT.
  - 9 new tests in `tests/test_ingest_parquet.py`: round-trip
    counts preservation, ingest_id/cohort override, replay-replace
    semantics, ingestions-catalog provenance, variants-only valid,
    samples-derived-from-genotypes, missing-variants rejection,
    schema-mismatch rejection before chDB touch, ingest_id
    validation.

### Changed
- `docs/SCHEMA.md` adds a "Parquet as a public interchange format"
  section documenting the dump-ingest round-trip, the column-set
  contract, server-default column handling, and how external tools
  (DuckDB, polars, Spark) can produce conforming Parquet.

## [0.1.3] — 2026-06-07

### Fixed
- `storage.sql_quote_str` now escapes BACKSLASHES as well as single
  quotes. ClickHouse/chDB recognises both `''` and `\\'` as quote
  escapes inside string literals; a path containing `\\'` would,
  under plain quote-doubling, become `\\''` — the engine reads the
  first quote as backslash-escaped, the second as the string
  terminator, and arbitrary SQL after it. Closes a remaining
  injection bypass codex round 9 caught after the round-8 fix.
  Round-trip test through chDB itself (FORMAT JSONCompact to
  bypass TSV escaping) locks the contract for backslash + quote
  payloads including the classic `\\'; DROP TABLE …` shape.
- `storage.DB_ROOT` / `storage.VCFCLICK_HOME` now lazy at the
  package level too. The round-8 fix made them lazy in
  `storage.db` via module `__getattr__`, but `storage/__init__.py`
  had already imported them eagerly — so reads through the public
  `storage.DB_ROOT` API kept seeing the import-time value. Replaced
  the eager imports with package-level `__getattr__` forwarding.
  New `test_storage_db_root_reflects_env_change_at_call_time`
  test locks the lazy contract end-to-end.

### Added
- `storage.sql_quote_str(s)` — SQL-standard single-quoted literal with
  embedded quotes doubled. Used at every site where we interpolate a
  string into a chDB query (parquet file paths in
  `INSERT … FROM file('…')`, etc.). Defence against a single quote
  in the `staging_dir` parameter to `ingest_parallel` closing the
  `file()` literal and letting raw SQL through. Plain unit tests in
  `tests/test_ingest_concurrency.py` lock the contract including the
  classic `' OR 1=1 --` injection payload.
- `storage.ingest_id_lock(ingest_id)` — `fcntl.flock`-based exclusive
  per-`(DB, ingest_id)` file lock. Both ingest paths
  (`ingest.vcf_load.ingest`, `ingest.parallel.ingest_parallel`)
  acquire the lock at the start of the call and release on exit.
  Two concurrent `vcfclick db ingest` invocations sharing an
  `ingest_id` (workflow runner firing parallel jobs, retry script
  racing the previous run) used to race on the staging dir,
  rollback, and bulk-import glob, producing a mixed corrupt state.
  Blocking acquisition means the second call waits until the first
  finishes. Unix-only (Windows isn't a supported target).
- `tests/test_ingest_concurrency.py` — 7 tests covering both
  hardening pieces, including a multiprocessing test that asserts
  the lock blocks concurrent holders across processes and a
  same-DB-but-different-`ingest_id` test that asserts the locks
  don't over-serialize.

### Changed
- `storage.VCFCLICK_HOME` and `storage.DB_ROOT` are now computed at
  attribute-access time (module-level `__getattr__`) rather than
  cached at import. Tests and in-process flows that change
  `VCFCLICK_HOME` after `import storage` now see the new path
  immediately. No effect on existing callers.

### Fixed
- Allele-frequency briefing in `SCHEMA_DESCRIPTION` and `docs/SCHEMA.md`
  now teaches the correct denominator pattern: compute cohort size from
  `samples` ALONE as a CTE/subquery, then bring it into the genotypes
  aggregation via CROSS JOIN. The previous wording — added when
  cohort_sizes_mv was dropped — implied counting `DISTINCT samples`
  *through* the join to `genotypes`, which silently shrinks the
  denominator to the non-reference set (the genotypes table is sparse)
  and produces inflated AF. `vcfclick db diff` already uses the
  correct pattern; the briefing now matches it explicitly. Test in
  `tests/test_mcp_server.py::test_briefing_includes_non_obvious_invariants`
  locks the contract — the briefing must mention `cohort_size` and
  `CROSS JOIN`. Caught by codex in the sixth review pass.

### Removed
- **`cohort_sizes_mv` materialized view** is no longer created on
  fresh databases. `SummingMergeTree` never decrements on DELETE, so
  rolling back a samples insert (failed ingest, `--ingest-id`
  replacement) left the view's count permanently inflated and any
  AF query that used it as the denominator produced wrong numbers
  after retries. The MCP `SCHEMA_DESCRIPTION` briefing and
  `docs/SCHEMA.md` now teach the direct
  `count(DISTINCT (s.ingest_id, s.sample_id))` pattern instead;
  `vcfclick db diff` already used it. At realistic cohort scale the
  `count(DISTINCT)` runs in microseconds, so this is correctness
  with no measurable cost. Existing 0.1.2 databases still have the
  old view (`apply_schema` uses `CREATE … IF NOT EXISTS` semantics
  and won't drop it) — harmless but stale; recreate the DB if you
  want a clean 0.1.3 schema. Spotted in a codex CLI review.

### Fixed
- Parallel ingest staging dir is now wiped before workers start, so a
  retry under the same `ingest_id` after a failed parallel parse can't
  pick up stale Parquet files from the previous run via the bulk-import
  glob. Closes a corruption path codex flagged after the stage-then-
  commit restructure.
- Serial ingest staging now happens on the same volume as the
  destination DB (`$VCFCLICK_HOME/dbs/`) rather than the system `/tmp`.
  With stage-then-commit the whole VCF's Parquet is held on disk
  before Phase 2; on systems where `/tmp` is a small ramdisk or a
  separate partition smaller than the DB volume, a fresh large ingest
  could fail before commit purely from staging-disk exhaustion. The
  DB volume necessarily has room for the destination data, so it has
  room for the staging equivalent. Also flagged by codex.

### Changed
- Both ingest paths now use a **two-phase stage-then-commit** flow.
  Phase 1 reads the VCF, validates per-record invariants
  (multi-allelic check fires here), and writes Parquet batches to a
  tempdir — **no chDB writes happen during parsing**. Phase 2 runs only
  if Phase 1 completes successfully: rollback prior rows under the
  ingest_id, insert samples, bulk-import the staged Parquets in one
  go, then write the ingestions catalog. A `commit_started` flag
  controls the except arm: failures during Phase 1 (multi-allelic,
  malformed body, corrupt header, Ctrl-C mid-parse) skip the rollback
  so prior data under that ingest_id is preserved.

### Fixed
- Mid-stream re-ingest failures no longer wipe prior data. Closes the
  third codex CLI finding: a re-ingest under an existing ingest_id
  whose new VCF opens fine but fails inside the variant loop (e.g.,
  multi-allelic record encountered) used to delete the prior good
  rows and leave no replacement. The stage-then-commit restructure
  above means the multi-allelic check now raises in Phase 1, before
  rollback ever runs. New test
  `test_reingest_with_multi_allelic_preserves_prior_data` locks the
  contract.
- Atomic `--ingest-id` replacement against early failures. The previous
  fix called `rollback_ingest()` before opening the new VCF, which
  silently wiped prior data on every failed re-ingest (corrupt header,
  unreadable file, classification failure). The rollback now runs
  inside the `try` block — only after the new VCF opens and classifies
  successfully. A bad header raises before any deletion happens, so a
  re-ingest under an existing id whose new VCF fails to read leaves
  the prior rows intact. New test
  `test_reingest_with_corrupt_vcf_preserves_prior_data` locks the
  contract. Docstring updated to be honest about the residual gap:
  failures during the variant loop still wipe prior data; for full
  atomicity against mid-stream failures, use a fresh ingest_id.
  Spotted by codex CLI in a second review pass.
- Arrow ↔ SQL column-order drift in `ingest/_arrow.py`. The Arrow
  schemas now match `schema/01_variants.sql` and
  `schema/02_genotypes.sql` byte-for-byte (previously `info_AD_ref/_alt`
  and the flag block were in the wrong position on the variants side,
  and `mq/ft/ps/pq` were misplaced on the genotypes side). All four
  `INSERT … SELECT … FROM file('*.parquet')` sites in `ingest/vcf_load.py`,
  `ingest/parallel.py`, and `storage/db.py` now use explicit
  `INSERT INTO t (col1, col2, ...) SELECT col1, col2, ... FROM file(...)`
  column lists derived from the Arrow schema, so the import is immune
  to any future chDB change shifting Parquet handling from name-based
  to positional. A new drift-guard test in
  `tests/test_schema_agreement.py` parses each schema/*.sql file and
  asserts column-by-column agreement with the matching Arrow schema —
  fails the build on any future drift. Spotted as P1 in the codex
  CLI review.
- `--ingest-id` reuse now truly replaces prior data, matching what the
  CLI help text always claimed. Previously the ingest path relied on
  `ReplacingMergeTree` dedup on the sorting key, so re-ingesting under
  an existing `ingest_id` was an upsert: rows from the prior ingest
  that weren't in the new VCF stayed queryable. Both ingest paths
  (`ingest.vcf_load.ingest`, `ingest.parallel.ingest_parallel`) now
  call `rollback_ingest(ingest_id)` before writing, so the documented
  "replace" semantics are literal. No-op on fresh IDs. Test in
  `tests/test_ingest_atomic.py::test_reingest_same_id_truly_replaces_prior_data`
  locks the contract. Spotted in an external code review by codex CLI.

## [0.1.2] — 2026-06-05

### Added
- `docs/SCHEMA.md` — flat reference for every column on every table
  (`variants`, `genotypes`, `samples`, `ingestions`), plus the three
  conventions SQL writers have to internalise (sparse genotypes,
  cross-ingestion non-merging, the GQ/DP NULL silent-failure trap)
  and the four-step promotion recipe for moving an overflow field
  to a typed column. README links to it.
- `vcfclick db stats <name>` — schema-population stats for an ingested
  cohort. Reports row counts (variants / genotypes / samples /
  ingestions), per-cohort and per-contig breakdowns, the populated
  fraction of every typed column on `variants` and `genotypes`
  (sorted by population descending so the actually-used fields
  surface first), and the most frequent `info_extra` / `format_extra`
  overflow Map keys. `--top N` caps the overflow listings. Closes
  the "I don't know what's in this DB" gap that the `discover`
  command only closed for VCFs pre-ingest.
- chDB session-init retry wrapper in `storage.db._open_session_with_retry`.
  Catches the known intermittent EmbeddedServer async-load race
  (`recursive_mutex lock failed: Invalid argument` → `BAD_ARGUMENTS` /
  `ASYNC_LOAD_WAIT_FAILED`) and retries up to 3× with 0.1 / 0.3 / 0.9 s
  backoff. Non-race exceptions propagate immediately so real failures
  aren't masked. Logs a warning when a retry fires. 5 unit tests in
  `tests/test_chdb_retry.py` lock the contract.
- DRAGEN-specific INFO routing — `FractionInformativeReads`, `HAPCOMP`,
  `HAPDOM`, `DragenSnvHardQUAL`, `DragenIndelHardQUAL` now promote to
  typed columns on `variants` instead of landing in `info_extra`.
  DRAGEN cohorts can query QC metrics with the same typed-column
  ergonomics as GATK cohorts. Per-sample DRAGEN FORMAT fields
  (`ML_PROB` etc.) stay in `format_extra` until a Float FORMAT
  routing path is added.
- `vcfclick db ingest-batch <name>` — multi-file ingest for per-sample
  VCFs (DRAGEN, GATK `-ERC GVCF`, clinical-pipeline output). Takes
  either `--from-dir <path>` (scans `*.vcf.gz`, derives ingest_id
  from filename) or `--manifest <tsv>` (nf-core/Snakemake-style;
  required `vcf_path` column, optional `sample_id`/`ingest_id` and
  `cohort` overrides). Files are ingested sequentially via library
  call (shared chDB session). Per-file atomic — a failure rolls back
  only that file and the batch continues; the summary lists what
  failed and exit code is non-zero if anything did.
- `vcfclick db diff <name> --cohort-a A --cohort-b B [--top N]` —
  per-variant allele-frequency comparison across two cohorts in the
  same database. Computes AC, AN, AF, and AF difference for every
  variant called in either cohort, sorted by absolute AF diff
  descending. Honest about sparse-table semantics (absent samples
  count as 0/0) and cross-ingestion accumulation (same sample under
  two ingest_ids counts as two observations). Cohort names go
  through SQL-standard quote-doubling — embedded quotes don't break
  out of the literal.
- CHANGELOG.md, CONTRIBUTING.md, and a release-on-tag GitHub Actions
  workflow that runs tests, builds, publishes to PyPI, and creates
  a GitHub release in one tag push. Requires a `PYPI_API_TOKEN`
  repository secret.
- Atomic ingest — failed ingests (multi-allelic record, batch flush
  error, Ctrl-C) now roll back every row written under the failed
  `ingest_id` so the database is left in its pre-call state, instead
  of forcing a `vcfclick db rm` and full re-ingest.
- `validate_ingest_id()` on the storage layer — rejects ingest IDs
  that aren't safe to interpolate into the rollback `ALTER DELETE`
  statement (chDB has no parameter binding for ALTER paths).
- GitHub Actions CI — runs the test suite on every push and PR
  across Ubuntu and macOS, Python 3.11–3.13 (Linux × 3.13 excluded
  pending a chDB upstream fix).
- `tests/test_mcp_server.py` — 11 integration tests for the MCP layer:
  tool-registry drift, JSON-Schema generation, SCHEMA_DESCRIPTION
  invariants, DuckDB-backed tool semantics, and a stdio-transport
  smoke test that spawns the actual server.
- `tests/test_ingest_atomic.py` — 4 tests covering rollback behavior
  and `validate_ingest_id` rejection.
- README CI + PyPI badges.

### Changed
- **Schema added five new typed columns on `variants`** for the DRAGEN
  fields above. Existing databases created on 0.1.1 don't have these
  columns; ingest against them will fail until the database is
  re-created (`vcfclick db rm <name>` then `vcfclick db create <name>`
  and re-ingest). Fresh databases on this version onward pick up the
  new schema automatically.
- `INFO_SCALAR`/`_PAIR`/`_FLAG`, `FORMAT_SCALAR`/`_PAIR`/`_TRIPLE`,
  and `classify_header()` moved from `ingest/vcf_load.py` into a
  dedicated `ingest/routing.py` module. `vcf_load`, `parallel`,
  `cli/discover` all import from the new location. Single source of
  truth for schema routing.
- README now leads with `uv tool install vcfclick` / `pipx install
  vcfclick` for CLI use, with `pip install vcfclick` documented as
  the library-embedding form.

## [0.1.1] — 2026-06-02

### Added
- `vcfclick discover <vcf>` — previews which INFO/FORMAT fields land
  in typed columns vs the `info_extra` / `format_extra` overflow Maps,
  with suggested promotion DDL. No ingestion needed.
- `vcfclick annotations load-clinvar` — pulls the NCBI ClinVar weekly
  VCF and populates the embedded DuckDB. Replaces the stubbed
  `clinvar_lookup` MCP tool with a real one. Normalises bare numeric
  contigs to `chr`-prefixed during load.
- `bench/run.sh` — reproducible ingest benchmark against the 1000G
  chr17:40-50M slice. Caches the slice locally, runs all three
  configurations (serial, parallel-4, parallel-8) from cold.
- `examples/brca1-cohort.md` — worked MCP session with verbatim SQL
  and chDB outputs against the demo bundle. Five canonical questions,
  the tool calls each one makes, and the actual result.
- `tests/test_cli.py`, `tests/test_ingest_routing.py`,
  `tests/test_discover.py`, `tests/test_clinvar_loader.py` —
  29 tests covering CLI lifecycle, schema routing, the discover
  command, and the ClinVar loader.

### Fixed
- FORMAT field routing — `FORMAT/PL` and `FORMAT/GL` were silently
  dropped during ingest (the schema reserved the columns but
  `build_genotype_rows` never populated them). Re-ingest after
  upgrading to recover the lost data.
- cyvcf2 `gt_depths` / `gt_quals` / `gt_ref_depths` / `gt_alt_depths`
  shortcuts return `-1` when FORMAT column ordering varies between
  records in the same VCF — even when the field is clearly present.
  Switched to `variant.format(field)` which reads the right column
  unconditionally.

## [0.1.0] — 2026-05-31

Initial PyPI release.

### Added
- Embedded chDB (ClickHouse engine) for sample data; embedded DuckDB
  for reference annotations.
- Multi-database layout at `$VCFCLICK_HOME/dbs/<name>/` — one chDB
  session per cohort, each independently dumpable and shareable.
- `vcfclick db` CLI with `create`, `list`, `info`, `ingest`, `query`,
  `dump`, `push`, `pull`, `rm`, `path` subcommands.
- Parallel ingestion (`--workers N`) using a tabix `.tbi`-driven
  variant-count-aware splitter. ~2,500 v/s at parallel-4, 3,400 v/s
  at parallel-8 on the 1000G chr17 benchmark.
- Push / pull bundle workflow — tar.gz of Parquet exports, HTTPS URLs
  accepted for `pull`. Powers the GitHub-Releases demo distribution.
- MCP server (`vcfclick_mcp.server`) exposing `get_schema`, `run_sql`,
  `position_for_gene`, `gene_at`, `clinvar_lookup` tools to any
  MCP-capable client (Claude Desktop, etc.).
- GENCODE v45 gene-coordinates loader (`vcfclick annotations load`).
- Apache 2.0 license.

[Unreleased]: https://github.com/nuin/vcfclick/compare/v0.18.0...HEAD
[0.18.0]: https://github.com/nuin/vcfclick/compare/v0.17.0...v0.18.0
[0.17.0]: https://github.com/nuin/vcfclick/compare/v0.16.0...v0.17.0
[0.16.0]: https://github.com/nuin/vcfclick/compare/v0.15.0...v0.16.0
[0.15.0]: https://github.com/nuin/vcfclick/compare/v0.14.3...v0.15.0
[0.14.3]: https://github.com/nuin/vcfclick/compare/v0.14.2...v0.14.3
[0.14.2]: https://github.com/nuin/vcfclick/compare/v0.14.1...v0.14.2
[0.14.1]: https://github.com/nuin/vcfclick/compare/v0.14.0...v0.14.1
[0.14.0]: https://github.com/nuin/vcfclick/compare/v0.10.0...v0.14.0
[0.10.0]: https://github.com/nuin/vcfclick/compare/v0.9.1...v0.10.0
[0.9.1]: https://github.com/nuin/vcfclick/compare/v0.9.0...v0.9.1
[0.9.0]: https://github.com/nuin/vcfclick/compare/v0.8.1...v0.9.0
[0.8.1]: https://github.com/nuin/vcfclick/compare/v0.8.0...v0.8.1
[0.8.0]: https://github.com/nuin/vcfclick/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/nuin/vcfclick/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/nuin/vcfclick/compare/v0.5.1...v0.6.0
[0.5.1]: https://github.com/nuin/vcfclick/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/nuin/vcfclick/compare/v0.4.1...v0.5.0
[0.4.1]: https://github.com/nuin/vcfclick/compare/v0.4.0...v0.4.1
[0.4.0]: https://github.com/nuin/vcfclick/releases/tag/v0.4.0
[0.3.2]: https://github.com/nuin/vcfclick/releases/tag/v0.3.2
[0.3.1]: https://github.com/nuin/vcfclick/releases/tag/v0.3.1
[0.3.0]: https://github.com/nuin/vcfclick/releases/tag/v0.3.0
[0.2.0]: https://github.com/nuin/vcfclick/releases/tag/v0.2.0
[0.1.3]: https://github.com/nuin/vcfclick/releases/tag/v0.1.3
[0.1.2]: https://github.com/nuin/vcfclick/releases/tag/v0.1.2
[0.1.1]: https://github.com/nuin/vcfclick/releases/tag/v0.1.1
[0.1.0]: https://github.com/nuin/vcfclick/releases/tag/v0.1.0
