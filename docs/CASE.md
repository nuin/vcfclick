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
| `runs` | one entry per run: `run`, `at`, `inputs`, `versions` (vcfclick, case, rank and evidence document versions), `annotation_sources` (source, release, licence, redistribution, file_sha256, loader_version, loaded_at), `hpo`, `rank` (the `db rank` JSON), `evidence` (records with `acmg.criteria`) |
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
`create` (a rerun), `finalize`, and `report --save`. Reads still work.

## `db case report`

`--format md|html|json`, `-o FILE` (refused inside the case store),
`--save` (writes `report.<format>` into the case directory; a write).

The report is template text: no LLM, no network. It reads the case file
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
`name`, the list). The web UI's nav links to `/cases`.

## Not yet

Reanalysis against new releases (`db case reanalyze`), the internal cohort
frequency and the Case/Compare set-logic command are later steps.
