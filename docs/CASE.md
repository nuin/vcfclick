# Case record (`db case`)

`vcfclick db case` saves one proband's analysis as a case: the inputs, the
annotation releases, the `db rank` list and the evidence of its variants.
Curators then tag variants in an append-only, hash-chained log, and
`db case report` prints a template report. Research preview, not clinical.

```bash
vcfclick db case create fam1 c1 --proband CHILD --hpo HP:0001250,HP:0001263
vcfclick db case show fam1 c1
vcfclick db case list fam1 --format json
vcfclick db case tag fam1 c1 chr1:1000:A:G --tag reported --class LP \
    --criterion PM2=not_met --criterion PP3=Moderate --note "Sanger confirmed" --curator ana
vcfclick db case report fam1 c1 --format html -o c1.html
vcfclick db case reanalyze fam1 c1 --store new.duckdb --save
vcfclick db case finalize fam1 c1 --curator ana
```

## Where a case lives

```
$VCFCLICK_HOME/cases/<db>/<case>/case.json   the case file
$VCFCLICK_HOME/cases/<db>/<case>/log.jsonl   the classification log
$VCFCLICK_HOME/cases/<db>/<case>/report.*    reports saved with --save
```

Nothing is written to the cohort tables, so `db push` / `db pull` bundles
and the schema are unchanged. A case name follows the preset name rule:
1-63 characters, lowercase letters, digits, `.`, `_` or `-`, starting with
a letter or digit, no `.json` ending. Names are checked before any path is
built.

Case files hold sample ids and phenotype terms. Do not commit or paste
them; `.gitignore` lists `*.case.json` and `cases/`.

## `db case create`

`create` runs `db rank` on the proband (same `--hpo`, `--hpo-weight`,
`--hpo-exclude`, `--mode`, `--preset`, `--fasta`, `--limit` options; see
[RANK.md](RANK.md)) and collects the evidence records with ACMG criteria
of every ranked variant:

- trio or duo: the `db evidence --acmg` records of those variants, family
  criteria included ([EVIDENCE.md](EVIDENCE.md), [ACMG.md](ACMG.md));
- singleton (no declared parent): the parentless evidence items of the
  rank feature, with the family criteria not_evaluable.

The rank runs at the default `--phase auto` ([RANK.md](RANK.md#phase)):
on a store whose proband has phase data the stored rank carries the
`phase` block and per-pair `phase` objects, a cis pair is no pair entry, and
a singleton's pair proven in trans is model `comphet_phased`. A case made
before vcfclick read phase in `db rank` therefore shows those pairs as
`new_top10`, `move` or `dropped` on its first `reanalyze` over a phased
store. A store without phase data gives the rank it gave before.

On an existing case `create` adds a run. Earlier runs stay as written. A
different proband or ingestion is refused.

## The case file

| Key | Content |
|---|---|
| `version` | file format version, 1. A newer version is refused. |
| `name`, `db`, `ingest_id` | the case and its cohort |
| `calling` | reserved for the Case/Compare workflow, `null` |
| `samples` | the proband (`label: affected`, `role: proband`, `hpo_terms`) and the declared parents (`label: compare`) |
| `filters` | `presets` (`name`, `hash` = preset fingerprint), `options` (the gates of the latest run), `explicit` |
| `shortlist` | kept as written; `db case` does not read it |
| `provenance` | `vcfclick_version`, `schema_version` (the case document version), `annotation_releases`, `written_at` |
| `proband`, `mode`, `hpo` | the latest run's inputs; `hpo.terms` holds each resolved term with its weight, plus `excluded`, `unknown`, `term_check` and `hpo_release` |
| `created_at` | time of run 1 |
| `runs` | one entry per run: `run`, `at`, `inputs`, `versions` (vcfclick, case, rank and evidence document versions), `annotation_sources` (source, release, licence, redistribution, file_sha256, loader_version, loaded_at), `hpo`, `rank` (the `db rank` JSON), `evidence` (records with `acmg.criteria`), `clinvar_plp` (the proband's calls with a P/LP ClinVar record: `release`, `calls`, `variants`), with `--internal-frequency` an `internal_frequency` block, (`inputs.evidence_file` and `inputs.pp4_phenotype` with the options below), and with `--acmg-ps4-case-store` a `ps4_case_store` block (`hpo_floor`, `similarity_method`, `hpo_release`, `phenotype_unavailable`, `index_unaffected`, `kinship_error`, `n_cases`, `n_eligible` and `n_excluded` over every other stored case read, and `cases`: by case digest, each stored case that is eligible or ranked a variant of this run, with `status`, `similarity`, `individual` (the digest of the first case of its sample) and `state` (a digest over its status, reason, how unrelatedness was established and its `gt` and confirmed `trans` at this run's variants); no case id, database name, reason text, genotype or sample id of another case); a run saved by `reanalyze --save` also has `reanalysis` (`compared_with`, `counts`) |
| `finalized` | `null`, or `at`, `curator` and the log `seq` of the finalize entry |

The cohort has no schema version number; `versions` records the case, rank
and evidence document versions instead.

The reader is tolerant. A key it does not know, at any level, is kept and
written back unchanged on a rerun. It refuses a newer `version`, a sample
listed twice, a label outside `affected`, `unaffected`, `compare`, a group
on a compare sample and a shortlist variant that is not
`CHROM:POS:REF:ALT`.

## The classification log

`db case tag DB CASE VARIANT --tag candidate|reported|secondary_finding|excluded`
appends one JSON line. Options:

- `--criterion CODE=met|not_met|STRENGTH` (repeatable) overrides one ACMG
  criterion. A strength (`Supporting`, `Moderate`, `Strong`, `VeryStrong`,
  `Stand-alone` for BA1 only) sets it met at that strength; `met` keeps the
  engine's strength or takes the code's default: the strength the engine
  applies it at (PM2 Supporting, ClinGen SVI 2020), else by prefix (PVS
  Very Strong, PS Strong, PM Moderate, PP Supporting, BS Strong, BP
  Supporting).
- `--note` and `--curator` refuse U+0085, U+2028 and U+2029.
- `--class P|LP|VUS|LB|B` records the curator's class.
- `--note TEXT`, `--curator NAME` (required).

VARIANT must be a ranked candidate or an evidence record of the latest run.
With `--criterion`, points and class are recomputed by
`cli/acmg_points.combine` (Tavtigian 2020 points and the caps) from the
run's criteria with every earlier override of the variant applied, and the
entry records `acmg_before` and `acmg_after`. The stored criteria are read
as the rules gave them before the combining caps (`inputs.capped_from`),
and the caps are applied again, so overriding one member of the capped
PP3 + PM1 pair (or PM4 beside PVS1) re-reads the other. BP4's Very Strong
to Strong cap belongs to the in-silico rule itself and is kept as stored. A splice PP3 that the Walker 2023 rule
withdrew beside PVS1 keeps no strength: overriding PVS1 to not_met does not
bring it back (override PP3 as well).

Each entry has `seq`, `at`, `curator`, `action` (`tag` or `finalize`), `run`,
`variant`, `tag`, `class`, `criteria`, `acmg_before`, `acmg_after`, `note`,
`prev` and `hash`. `hash` is the sha256 of the entry's canonical JSON
without `hash`; `prev` is the previous entry's hash (64 zeros for the
first). Every read verifies the chain: an edited, removed or reordered
entry stops `show`, `report`, `tag` and the web and MCP views with
"the log is broken". Lines end at LF only. A last line with no LF is an
append still in progress or one a crash cut short: reads ignore it and the
next append removes it. Each entry is written with one `write` to an
append-only descriptor.

The current state of a variant is the fold of its entries: the latest tag
and class, the overrides merged (a later value wins), the latest
recomputed points and class with the run it was computed on (`acmg_run`;
the report's classifications table shows it as "of run"), and every note.

## Finalize

`db case finalize DB CASE --curator NAME` appends a `finalize` entry and
marks `finalized` in the case file with the entry's hash; a log that has
lost that entry is broken. After it every write refuses: `tag`,
`create` (a rerun), `finalize`, `report --save`, `report --summary`
without `-o` and `reanalyze --save`.
Reads still work, `reanalyze` without `--save` included.

## `db case report`

`--format md|html|json`, `-o FILE` (refused inside the case store),
`--save` (writes `report.<format>` into the case directory; a write),
`--summary` (a local-model summary block; below).

Without `--summary` the report is template text: no LLM, no network. It reads the case file
and the verified log only, so the same case gives the same bytes. It shows
the research-preview banner, the case facts (proband, family, mode, preset
and fingerprint, run and time, versions, status), the HPO terms with
weights and term check, the top 10 candidates with tier, rank ACMG class
and curator tag, a criteria table per variant tagged `reported` or
`candidate` (the most_likely tier when none is tagged): code, strength,
met / not met / not evaluable, points, and the source and release of the
evidence items each criterion reads (a rule that reads the annotation store
or user input directly points to the releases table); the curator classifications, the log, the releases
table from the run's annotation snapshot, and the attribution lines of the
rank and evidence documents. HTML escapes every value. Markdown puts a
backslash before `` \ ` * _ [ ] < > & | ! `` and turns line breaks into
spaces, so no value becomes raw HTML, a link or emphasis. A criteria table
of a variant with no override shows the engine's stored criteria, points
and class; with overrides it shows the recomputed criteria after the caps,
the same records the points add up.

Two ACMG classes appear. The rank's `acmg_class` comes from the parentless
rank feature, which leaves the family criteria out. The criteria tables
use the evidence records (family criteria included for a trio or duo) and
the curator overrides.

Set `VCFCLICK_CASE_NOW=2026-12-18T10:00:00Z` to fix the clock of every case
write (reproducible records, golden tests).

### Summary (`--summary`, local model only)

```bash
ollama pull qwen2.5:7b-instruct
vcfclick db case report fam1 c1 -o c1.md --summary --model qwen2.5:7b-instruct
vcfclick annotations fetch-literature --from-case fam1 c1   # optional: cached PMIDs
```

`--summary` adds one block, "Summary (local model, verified)", before the
attribution lines. Off by default. Research preview, not clinical.

- The model is a LOCAL one: an OpenAI-compatible chat-completions
  endpoint (`--endpoint`, else `VCFCLICK_LLM_ENDPOINT`, else
  `http://localhost:11434/v1`, Ollama) and a model name (`--model`, else
  `VCFCLICK_LLM_MODEL`; required). The host must be loopback (`localhost`,
  127.0.0.0/8, `::1`). Any other host needs `--allow-remote-endpoint`,
  which prints a warning: the case facts then leave the machine. The
  client itself (`vcfclick_web/llm.chat_completion`) refuses a host that is
  not loopback unless its caller passes `allow_remote`. There is
  no hosted-provider fallback, and the web UI's bring-your-own keys are
  never read. No API key is sent, `HTTP_PROXY` is ignored and a redirect
  is refused. Temperature 0, seed 0.
- The model sees a facts sheet and nothing else: the top 10 candidates
  (`R<rank>`), the evidence items of the criteria-table variants and the
  top 3 candidates' variants, 6 variants at most (`E<n>`; an item that is
  not evaluable and has no value is left out), the engine's ACMG result
  per variant (`A<n>`), the curator classifications (`C<n>`), and up to 5
  cached PMIDs per gene or variant of the top 10 candidates
  (`PMID:<n>`, read from the literature cache, docs/LITERATURE.md;
  nothing is fetched). Curator notes are not in it. The IDs exist only in
  the facts sheet: the case file, the log and the rank and evidence JSON
  do not change.
- The model writes sentences, each ending in a citation group:
  `GENEA is the top-ranked candidate with score 13.09 [R1].` When the
  cache holds PMIDs for the rank 1 gene, the request asks for a last
  sentence that names the gene and cites two of them.
- The prompt runs to about 15,000 tokens on an exome case. The server
  must load the model with a context at least that long (Ollama:
  `OLLAMA_CONTEXT_LENGTH=32768`, or a larger default on a machine with the
  memory). A shorter context cuts the facts without an error; the
  record's `response.usage.prompt_tokens` shows what the server read.

The verifier (cli/case_summary.py) drops a sentence when:

| reason | the sentence |
|---|---|
| `uncited` | ends in no `[ID; ID]` group |
| `unknown_id` | cites an ID or PMID the facts sheet does not hold |
| `over_cited` | cites more than 4 IDs |
| `number_mismatch` | states a number that no cited fact holds at the precision written (`1e-4`, `0.0001` and `0.01%` are one value; `0.92` matches 0.9234, `0.93` does not). A claimed `0`, or a whole `1`, needs an equal value (0.0004 is not "0"). A rank (`first`, `2nd`, `rank 3`, `#1`) must be the rank of a cited candidate; a candidate's rank and genotype codes are no other number. Number words count from zero to a million (`one`, `thirty`, `twenty-one`; "one of" does not). `AF:0.9`, `DP-35`, `20x` and `3-fold` are numbers |
| `number_unparsed` | holds a digit string that is not a number, a date or an identifier (`2-3`), or a ratio word (`half`, `twice`, `double`, `triple`) no cited fact uses |
| `date_mismatch` | states a date no cited fact holds |
| `gene_not_cited` | names a gene of the facts sheet that no cited fact is about |
| `cited_other_gene` | names a gene, and cites a fact about another gene only |
| `variant_not_cited` | names a `CHROM:POS:REF:ALT` no cited fact is about, or an HGVS name (`c.`, `p.`, `g.`, `p.Arg27His`) or rsID no cited fact holds |
| `criterion_not_cited` | names an ACMG criterion code (`PVS1` to `BP7`) no cited fact holds |
| `criterion_status` | says a criterion is met or not met, and no cited fact gives it that status (the engine result `A<n>`, a curator override `C<n>`, or an item of that code) |
| `pmid_not_cited` | names a PMID in its text that it does not cite |
| `pmid_subject_absent` | cites a PMID without naming the gene or variant it is cached for |
| `class_not_cited` | uses Pathogenic, Benign, VUS, LP, LB or Uncertain and no cited fact has that word |
| `two_sentences` | holds a sentence end (`.`, `!`, `?` and a space) before its citation group |
| `unknown_symbol` | uses an identifier no cited fact holds: an upper-case word (a gene, an acronym) that is not an ACMG or population term (`ACMG`, `VUS`, `AF`, `AD`, `AR`, ...), or a token with a letter and a digit (`Scn5a`, `NKX2-5`, `SCN5A-related`, `SCN5A’s`, `HP:0001250`). Only the cited facts count: a gene in a cached paper title is a fact of that PMID alone |
| `over_limit` | comes after the 12th kept sentence |

A token with a letter and a digit (`TBX5`, `PM2`, `c.80G>A`, `rs123`)
is an identifier: it must occur in a cited fact's text, genes or
variants, else the sentence is dropped. A label and a number (`AF:0.9`) or
a number and a unit (`20x`) is read as a number. The verifier checks
citations, numbers, dates, criteria and their status, and the genes,
variants and PMIDs a sentence names. It does not check wording: "rare" and "absent" read the same to
it, "an autosomal recessive disease" passes when a cited fact names the
disease but not its mode, and a PMID is checked for its gene or variant,
not for what the paper says. A kept sentence is cited, not proven.

A second pass, written apart from the first, rechecks each kept line as
it ships: its own scanners for the citation group, IDs, numbers, number
words, ranks, identifiers, upper-case words, variant keys, dates and
criterion codes and status, a floating-point tolerance of half a unit of
the last digit written, and its own query of the literature cache for
every PMID. A line it rejects is
removed too; the block and the record count those lines.

The record (`summary.json`, mode 0600: it holds sample IDs, HPO terms and
genotypes) holds the summary version, the case clock time, the endpoint,
the model name, the model id the server returned and the model digest
(Ollama's `/api/tags`, beside `/v1`; null for a server with no such list;
the block shows its first 12 characters),
the full request (system prompt and facts sheet), the raw response, the
facts sheet with each fact's values, and the verifier result: kept and
dropped sentences with reasons, the second pass and the shipped lines. It
is written:

- with `-o FILE`: beside it, as `FILE.summary.json` (a finalized case is
  allowed: nothing is written into it);
- without `-o`, or with `--save`: into the case directory as
  `summary.json`, under the case lock. A finalized case refuses, before
  any request.

The report outside the block is the same bytes with and without
`--summary` (golden tests on both backends): cut from `<!-- summary:start
-->` to `<!-- summary:end -->` (md, html) or drop the `summary` key
(json). The case file and log, and `db rank` and `db evidence` JSON, are
unchanged.

### Clinical roots

`--summary` refuses (exit 1, before any request) when the database
directory, the case directory or `VCFCLICK_HOME` resolves at or under a
clinical root. The roots are the union of `VCFCLICK_CLINICAL_ROOTS`
(directories separated by `:`) and `clinical_roots` in the config files:
`VCFCLICK_CONFIG` when set (a file that does not exist stops the run:
it would drop every root it lists), else both `~/.vcfclick/config.toml`
and `$VCFCLICK_HOME/config.toml`. The first is read even when
`VCFCLICK_HOME` points elsewhere, so a home moved under a root is still
refused:

```toml
clinical_roots = ["/data/clinic", "/Volumes/patients"]
```

Both sides are resolved with symlinks followed, and compared by path
component (`/data/clinic2` is not under `/data/clinic`). A malformed
`clinical_roots`, or a relative root (`clinic`, which would resolve
against each run's working directory), stops the run. The report without `--summary` ignores
the roots.

## `db case show` and `db case list`

`show --format text|json` prints the summary, the top candidates and the
classifications; JSON holds `summary`, `classifications`, `log` and the
whole `case`. `list --format tsv|json` lists the cases of a database; a
case that cannot be read is listed with its `error`.

## Web and MCP

`vcfclick web` serves `/cases` and `/cases/<case>` (the HTML report) and
`/api/cases`, `/api/cases/<case>` (the `show --format json` document) for
the database it was started on. They read the case files only and run no
SQL; there is no write route. The MCP tool `case_show(name)` returns the
same JSON with the latest run only (`all_runs` for every run; without
`name`, the list). These views give each PS4 case-store reason and
`unrelated_by` without numbers (`HPO similarity below the floor`, `KING
kinship: second degree or closer`, `family ids differ; KING kinship on
this cohort`) and drop each row's `similarity`; the case file and the
terminal `db case show` keep them. The web UI's nav links to `/cases`.

`variant_evidence(acmg_ps4_case_store=true)` and `POST /api/evidence` count
the stored cases for PS4 the way `db evidence` does, and return digests of
the other cases only ([ACMG.md](ACMG.md#remote-front-ends)).

## `db case reanalyze`

```bash
vcfclick db case reanalyze DB CASE [--store PATH] [--format text|json] [--save]
    [--internal-frequency/--no-internal-frequency] [--fasta FILE]
    [--acmg-ps4-case-store/--no-acmg-ps4-case-store]
```

`reanalyze` reruns `db rank` and the evidence of the case's latest run with
that run's inputs (proband, HPO terms and weights, excluded terms, mode,
preset by name, limit; a term the old hp.obo did not know is offered
again) on the current annotation store, `--store PATH` or
`VCFCLICK_ANNOTATIONS_DB`, and compares the two runs. A run made with
`--fasta` needs `--fasta` again. A database that now holds a different
ingestion is refused. Without `--save` nothing is written, finalized or
not; `--save` appends the rerun as a run (with `reanalysis.compared_with`
and the counts) and refuses on a finalized case.

It lists five kinds of change:

| kind | what |
|---|---|
| `new_top10` | a candidate (gene, model, variants) in the new top 10 that was below 10 or not listed |
| `move` | a candidate listed in both runs whose rank moved more than 5 places |
| `dropped` | a candidate in the old top 10 that the new run does not list (`new_rank` null) |
| `acmg` | a variant in both runs' evidence whose ACMG points or class changed, with the criteria and evidence items that changed |
| `assertion` | a ClinVar record that changed: the CLINVAR item of a listed variant, or a P/LP record of any of the proband's calls (`clinvar_plp`); `gained_plp`, `lost_plp`, `listed` |

The `assertion` kind is there because PP5 is off by default and the rank's ACMG
feature leaves it out: a variant that gains a P/LP record usually changes
no points, no class and no rank. P/LP means `Pathogenic`,
`Likely_pathogenic` or both, with or without `,_low_penetrance` or a
`|`-joined secondary term; conflicting interpretations are not P/LP.
`clinvar_plp` matches the cohort's contig spelling to the store's in any
form (`1` or `chr1`) and keys each call as the cohort spells it.

Every change carries `traced_to`, the source releases that explain it:

1. `sources_changed`: the annotation_sources rows whose `release` differs
   between the two runs (a source added or removed counts; `loaded_at`
   does not, so a reload of the same release is no change).
2. The sources the change could have come from, read from what changed
   in it: the evidence items whose value changed (by their table), the
   criteria whose state changed (the tables each rule reads, plus `cspec`)
   and the rank features whose value changed (`pheno_*` the HPO sources,
   `moi_fit` and `disease_gene` the gene-disease sources, `am` AlphaMissense,
   `faf_common` gnomAD, `acmg_points` the criteria whose met label
   changed, else the criteria that changed in the variants' evidence
   records, else no source). A candidate with no change of its own is
   traced through the candidates that crossed it; a candidate a run does
   not list ranks last in that run. A candidate listed in one run only is
   read from the features it has and the candidates that crossed it.
3. `traced_to` is (2) intersected with (1). `vcfclick` (another engine
   version or weights) and `inputs` (another preset fingerprint, mode,
   limit, or a parent declared or removed in the pedigree) explain any
   change when they differ (`inputs_changed`). `internal_frequency`
   explains a change only when the flag or the database's individual
   count differs and at least one run's block is evaluable (1,000 or
   more individuals); a block no rule read explains nothing.
   `ps4_case_store` explains a PS4 change when the
   `--acmg-ps4-case-store` flag differs, or when both runs read the
   store and its block differs (a case digest added or removed, a
   case's `state` changed because its status or reason changed or it
   gains or loses a variant or changes its genotype or phase, or a
   count `n_cases`, `n_eligible`, `n_excluded` moved). The change lists
   case digests. With `--internal-frequency`, a PS4 whose spec
   requires PM2 is withdrawn when the internal frequency withdraws PM2.

A change with an empty `traced_to` has `untraced: true`: the result moved
and no differing release explains it (a store reloaded with other data
under the same release string, or a bug). `counts` gives the number of
each kind and of untraced changes. A run saved before `clinvar_plp`
existed is compared on its listed variants only, with a note.

`--format text` prints one line per change with its sources in brackets,
`UNTRACED` when none.

Validation ([BENCHMARK.md](BENCHMARK.md#case-reanalysis-m12)): 1,000
held_out rank benchmark cases made on ClinVar 2025-12-15 and reanalyzed on
2026-12-15. 52 cases had a causal variant that gained a P/LP record; the
reanalysis surfaced all 52, and none of its 6,644 changes was untraced.
It listed 234 gained P/LP assertions in all (0.234 per case). The 5.2%
gain rate, 17 new top-10 entries and 21 moves belong to this
gene-stratified sample with a reduced singleton background, not to a
real cohort.

## Case evidence (`--evidence-file`, `--acmg-pp4-phenotype`)

```bash
vcfclick db case create fam1 c1 --proband CHILD --hpo HP:0001250 \
    --evidence-file evidence.tsv --acmg-pp4-phenotype
vcfclick db case reanalyze fam1 c1                      # reuses the stored rows
vcfclick db case reanalyze fam1 c1 --evidence-file v2.tsv --save
```

`--evidence-file` on `create` and `reanalyze` takes the `db evidence
--evidence-file` file: the same columns, the `strength` column and the
seven asserted codes (PM3, PS2, PM6, PP1, BS4, BP2, BP5), and the same
validation; a bad row stops the command with its line number before
anything is written ([ACMG.md](ACMG.md#user-asserted-evidence-ps3-bs3-ps4-pp4)).
The rows reach the run's evidence records through the rules `db evidence`
runs, and the rank's ACMG feature reads them too (PS3, BS3, PS4, BP2 and
BP5; the rank leaves the family criteria and PP4 out). A file variant no
ranked variant matches is listed in the evidence document's
`acmg.unmatched_evidence` with a note, a trio's and a singleton's alike.

The run stores the file as `inputs.evidence_file`: `path` (the file
name, no directory, so a shared case names no local path), `sha256` of
the bytes and `rows` (`line` and `cells`, each row as read).
`report` and `reanalyze` read the stored rows, never the path, so a moved
or edited file changes nothing. `reanalyze` without `--evidence-file`
reuses the compared run's rows and says so (`evidence file: reused from
run N`, `reused: true`). A file passed with `--evidence-file` is never
`reused`, even with the stored file's bytes. With a new file it records the new rows, lists
`inputs_changed` `evidence_file` (old and new path, sha256 and row
count), traces every change it explains to `evidence_file`, and lists in
`evidence_file.criteria_changed` each criterion whose state or strength
changed in a variant both runs hold, points and class changed or not.
The `evidence_file` block (`compared`, `rerun`, `reused`,
`criteria_changed`) is in the document only when a run has a file.

The report lists every stored row under "Asserted evidence" (line,
variant, criterion, strength, assessor, date, PMIDs, note, status
`asserted`, or `not used (no ranked variant)`; JSON `asserted_evidence`),
each row as the engine validated it. A criterion a row decided reads
`met (asserted)` in the criteria table, and its evidence column names the
assessor, date, PMIDs and note.

`--acmg-pp4-phenotype` computes PP4 from the run's HPO terms
([ACMG.md](ACMG.md#pp4-from-the-phenotype)); the run records
`inputs.pp4_phenotype: true`, and `reanalyze` keeps what the compared run
did unless `--acmg-pp4-phenotype` or `--no-acmg-pp4-phenotype` says
otherwise. The criteria table names the gene, disease, log10 LR and rank
the computed PP4 read. Without either option the case file, report and
reanalysis are unchanged byte for byte.

## Internal frequency

`--internal-frequency` on `create` or `reanalyze` (reanalyze defaults to
what the compared run did) adds the database's own allele frequency to
BA1 and BS1:

- individuals: the distinct sample ids of every ingestion of this database,
  the family included. This is the count the 1,000 floor reads. Never
  another database: chDB holds one database per process.
- counted individuals: the same less the case's family (proband and
  declared parents); AC and AN leave the family's calls out.
- AC: per variant, the summed alt-allele count of the counted individuals
  (a sample in two ingestions counts once, with its largest call). AN:
  2 x (counted individuals - those with a no-call at the variant). Every
  individual counts as diploid, chrX and chrY included, and a sample
  absent from an ingestion's calls counts as reference.
- With 1,000 or more individuals: BA1 is met (Stand-alone) when the
  internal AF is above the rule's own threshold (gene-aware, 5% by
  default) and the variant is not on the BA1 exception list; BS1 is met
  (Strong) above its threshold (1% by default). gnomAD's own result is
  kept when it already meets them. PM2 is then not met, so PM2 and BS1
  never stand together. Points and class are recomputed with the caps.
  The changed criteria carry `inputs.internal_frequency` (AC, AN, AF,
  individuals, counted individuals, ingest ids), and the report's criteria
  table names the internal frequency as their evidence.
- Below 1,000: `internal_frequency.evaluable` is false with the count and a
  note; no criterion changes.

The run keeps the block (`individuals`, `counted_individuals`,
`ingest_ids`, `excluded_samples`, `variants`, `applied`, `notes`) and
`inputs.internal_frequency: true`. The `db rank` list itself is not
changed: the rank's ACMG feature reads gnomAD.

One limit today: `db rank`, and so `db case`, refuses a database with more
than one ingestion. The frequency reads every ingestion of the database
(tested on a two-ingestion database), but a case can only be made on a
database of one, so in practice it counts that ingestion's samples.

## PS4 from the case store

`--acmg-ps4-case-store` on `create` or `reanalyze` (reanalyze defaults to
what the compared run did) lets PS4 count the other cases of
`$VCFCLICK_HOME/cases` whose proband carries a variant of this run. This
case's own file is never read. The rules, exclusions and the CSpec scale
are in [ACMG.md](ACMG.md#ps4-from-the-case-store). The run keeps
`inputs.ps4_case_store: true` and the `ps4_case_store` block. The report's
criteria table names the store as PS4's evidence: `case store: 3 counted
(other/o0, other/o1, other/o2), 0 not counted, 4 excluded`. `db case
report` prints a digest as its case id when this home's key resolves it
(it hashes each `<db>/<case>` under `$VCFCLICK_HOME/cases` and reads no
case file); a digest of a removed case stays a digest. `--case-digests`
prints the digests as stored (`3f1c09a2b7d4e851, ...`). Only the
terminal copy names cases: a `-o` file and the `--save` copy keep the
digests. The case file names no other case, database or sample: each
other case is a digest, HMAC-SHA256 of its `<db>/<case>` id under the
per-home key `$VCFCLICK_HOME/cases/.case_store_key` (32 random bytes,
mode 0600, made on the first run with the option, never printed), cut to
16 hex characters. The same case keeps its digest across runs of one
home; removing the key file changes every digest, and `reanalyze` then
reports every case as added and removed. `db evidence
--acmg-ps4-case-store` prints `<db>/<case>` ids, since it writes nothing.
The MCP `case_show` tool and the web case views drop the block's `cases`,
show digests for any case id a PS4 record holds and give its reasons
without similarity or kinship numbers. The `db rank` list
is not changed.

## See also

For parent-free set logic across 2 to 32 labelled samples, see
[COMPARE.md](COMPARE.md) (`vcfclick db compare`).
