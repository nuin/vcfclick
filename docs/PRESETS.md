# Filter presets

A **preset** is a named set of `db trio` filter values: quality gates, a rarity
ceiling, which inheritance models to run. Instead of retyping
`--min-gq 30 --min-dp 20 --max-af 0.001 ...` you write
`db trio fam1 --proband C1 --preset strict-denovo`, and you can save your own,
hand them to a colleague, and cite the exact version in a methods section.

A preset holds filter values and nothing else: no sample, family, path or
database. The same preset applies to any trio.

> Research preview, not clinical. The four presets that ship with vcfclick are
> **the author's starting points, not validated clinical standards**. Every one
> is labelled `starting point, not validated` wherever it is shown, and the
> numbers need review by a clinical geneticist before anyone relies on them.

## Quick start

```bash
vcfclick preset list                              # the built-ins and your own
vcfclick preset show strict-denovo                # values, what it covers, what it does not

vcfclick db trio fam1 --proband C1 --preset broad-first-pass
vcfclick db trio fam1 --proband C1 --preset rare-recessive --max-af 0.005   # the flag wins

vcfclick preset save id-panel --from-preset rare-recessive --gnomad-max-af 0.002 \
    --description "ID/ASD recessive first pass"
vcfclick preset export id-panel -o id-panel.vcfclick-preset.json            # share it
vcfclick preset import id-panel.vcfclick-preset.json                        # a colleague
```

## The built-in presets

| Preset | Models | GQ / DP | Allele balance | `--max-af` | `--gnomad-max-af` | Other |
|---|---|---|---|---|---|---|
| `broad-first-pass` | all | 15 / 8 | 0.20-0.80 | 0.01 | 0.01 | warn-only |
| `strict-denovo` | denovo | 30 / 20 | 0.30-0.70 | 0.001 | 0.0001 | `strict_missing`, `require_bound`, `pass_only`, `parent_alt_screen` |
| `rare-recessive` | recessive, comphet, xlinked | 20 / 10 | 0.25-0.75 | 0.01 | 0.01 | warn-only |
| `rare-dominant` | dominant, denovo | 25 / 12 | 0.25-0.75 | 0.001 | 0.0001 | warn-only |
| `mosaic-screen` | mosaic | 20 (parents) / - | proband 0.05 up to `min_ab` 0.25 | 0.001 | 0.0001 | `pass_only`; mosaic gates at their defaults |

`mosaic-screen` (revision 1) runs only the opt-in [mosaic model](TRIO.md#mosaic-de-novo):
a low allele-balance proband het with two parents whose 0/0 calls show no alt
read in at least 20 reads. It sets the mosaic keys to their defaults
(`mosaic_min_ab` 0.05, `mosaic_min_dp` 30, `mosaic_min_alt` 5,
`mosaic_parent_max_alt` 0, `mosaic_parent_min_dp` 20, `mosaic_parent_evidence`
`ad`), leaves `mosaic_chrx` off (autosomes only) and leaves `mosaic_max_ab` out, so the ceiling follows `min_ab` and the
list never overlaps the de novo list of the same `min_ab`. The model reads
neither `min_dp` nor `max_ab`, so each run's gate report marks the default
values of both `gate_not_applicable`. Its **does not
cover** says to expect false positives. The four presets above do not run
the mosaic model and are unchanged; their **does not cover** already says
they do not look for mosaic variants.

Three built-ins apply to [`db compare`](COMPARE.md) only:

| Preset | Level / model | GQ / DP | Allele balance | `--max-af` | `--gnomad-max-af` | Other |
|---|---|---|---|---|---|---|
| `compare-gene-level-unrelated` | gene / any | 20 / 10 | 0.25-0.75 | 0.001 | 0.001 | one `--group` per family or patient |
| `compare-comphet-gene` | gene / comphet | 20 / 10 | 0.25-0.75 | 0.01 | 0.01 | autosomes only |
| `compare-known-pathogenic` | variant / any | 20 / 10 | 0.25-0.75 | 0.05 | 0.05 | `rescue_min_stars` 2; run with `--view flagged` |

None of them carries labels, groups or `--calling`. In a cohort under 50
samples a preset's `max_af` is not applied unless the cohort-AF probe shows
INFO/AF is a population frequency, so a gene-level built-in is then blocked
(`needs_rarity_filter`) unless gnomAD is loaded or `--max-af` is typed.

`preset show NAME` prints, for each, two short paragraphs: **covers** (what the
numbers select, in words) and **does not cover** (what they cannot see). Before
there is a consequence filter, none of them excludes non-coding variants; none
looks for UPD or mosaic variants; `broad-first-pass` (through `all`) and
`rare-recessive` run the X-linked model, and `strict-denovo` and `rare-dominant`
exclude it with a reason and say what the X guard does to their models (the
revisions of the X-linked step: `broad-first-pass` 2, `strict-denovo` 3 and
`rare-dominant` 2 changed only their words, `rare-recessive` 2 added `xlinked`
and so has a new fingerprint); `rare-dominant` keeps a variant
inherited from either parent because parent phenotype is not considered;
`rare-recessive` takes a single 1% ceiling, which is the usual carrier-frequency
limit but can still hide alleles near 1% popmax (some *CFTR* and *GJB2* alleles;
check against the gnomAD release in use). All four say that a variant absent from
the loaded gnomAD slice is **kept** as rare, and that the `INFO/AF` gate steps
aside when `INFO/AF` is the cohort's own frequency; `strict-denovo` also says that
a homozygous-alt proband call is not allele-balance gated and a missing allele
depth does not fail it, that a parent 0/0 with fewer than two alt reads is
trusted whatever the fraction, and that a variant with no `INFO/AF` passes the
`INFO/AF` gate (revision 2; the filters, and so the fingerprint, did not change).

Built-ins are read-only. A built-in only changes when a release adds a model or
a filter that belongs in it; the change bumps its `revision`, adds a line to its
history with the new **fingerprint**, and is in the CHANGELOG. Anything else
gets a new name. The revision and fingerprint are in every result.

## Using a preset

```bash
vcfclick db trio fam1 --proband C1 --preset NAME
vcfclick db trio fam1 --proband C1 --preset NAME@a1b2c3d4e5f6   # fail if the content changed
vcfclick db trio fam1 --proband C1 --preset ./lab/id-panel.json  # a file (command line only)
```

**Precedence is: a flag you type > the preset > the default.** Flags and preset
can be given in any order. A flag equal to the preset's value still counts as
yours, and the result records it (`from: "flag"`).

- `--preset-ignore KEY` switches one preset key off for one run (repeatable):
  `--preset id-panel --preset-ignore gnomad_max_af`. The key is recorded in
  `preset.overridden` with `"flag": "off"`.
- `--preset NAME@FINGERPRINT` (or `--preset-fingerprint`, which also works with a
  path) makes the run fail if the preset's content is not the one you pinned. For
  a built-in whose revision has moved on, the message says which revision had that
  fingerprint. The fingerprint covers the values stored in the preset, nothing
  else: what `category: ["all"]` expands to (`broad-first-pass` revisions 1 and 2
  share `cd3726cc3853`, and revision 2 runs `xlinked` too) and the registry
  default of a key the preset leaves out can change while a pin still passes.
- A key in the preset that this vcfclick does not know (a preset written by a
  newer version, stored with `preset import --allow-unknown-keys`) is an error;
  `--preset-skip-unavailable` applies the rest and says, in the output, that
  those filters were **not** applied.
- A key the command does not take (a trio-only gate on another command) is
  skipped, and because skipping it would widen the search the output carries a
  `WARNING`.
- The `--max-af` that a preset supplies is **not** counted as typed. If the VCF's
  `INFO/AF` turns out to be the cohort's own frequency (GATK-style family VCFs),
  the gate is skipped exactly as it is for the default (see
  [TRIO.md](TRIO.md#cohort-derived-infoaf)), and the run says so; typing
  `--max-af` forces the gate.
- `--category` takes a comma list: `--category recessive,comphet`. `all` and a
  single name behave as they always have. With a list, the text output has one
  summary line per model.

## Does the gate actually bind?

`db trio`'s quality gates are tolerant of missing data: a call with no GQ passes
`--min-gq`. So a preset called "strict" can silently be a no-op on a VCF that
carries no GQ, DP or allele depths, or when `INFO/AF` is the cohort's own
frequency and gnomAD is not loaded. A run with a preset therefore prints an
**effective-gate report**: for each gate, whether the field it reads exists in
this data. A gate **binds** when its field is present on at least 90% of the rows
it reads (GQ, DP and AD on the **candidate rows** of each selected model, below;
`INFO/AF` on the variants; gnomAD when it can judge the cohort, below).

"The rows it reads" is neither all of a sample's rows nor all of one genotype class.
A caller can fill AD on its inherited calls and leave it empty on the new ones, and
then AD is on 95% of a parent's 0/0 rows and on none of the 0/0 rows a de novo call
is made on; a caller can leave GQ empty on the proband's de novo hets and fill it on
his 200 inherited hom-alts, and GQ is on 95% of his non-reference rows. So each
GQ / DP / AD gate is judged on the **candidate rows** of every model the run
selects: the proband's and the parents' stored rows at the sites where that model's
genotype pattern holds (for `denovo`, the sites where the proband carries and both
parents are 0/0) **and that the rarity (`INFO/AF`) and `FILTER` gates keep**, counted
over the same join `db trio` runs but before any quality gate (one grouped count per
model). A site those two gates remove is not a candidate anyone is shown, so a field
missing on it, or present only on it, says nothing: a caller that leaves GQ off its
`LowQual` sites or its common ones would make `strict-denovo` refuse a run whose
candidates all carry GQ, and one that fills GQ on the common sites only would make
it run, bound, on candidates that all lack it. Of those rows the gate reads these
genotype classes, and the weakest model decides:

| Model | Proband rows | Parent rows |
|---|---|---|
| `denovo` | 0/1 and 1/1 | 0/0 (both) |
| `recessive` | 1/1 | 0/1 (both) |
| `dominant`, `comphet` | 0/1 | 0/0, 0/1 or 1/1 |

`min_gq` and `min_dp` read all of those rows. `min_ab` reads the het rows (the
proband's; with `strict_missing` a parent's het call must carry depths too, so the
parents' 0/1 rows of `recessive`, `dominant` and `comphet`). `parent_alt_screen` reads
the parents' 0/0 rows, in `denovo` only. Only a model with no candidate rows of those
classes (no candidate at all, or no stored 0/0 rows because the database was ingested
without `--keep-reference`) is judged on the sample's stored rows of those classes, and
a role with none of those on its whole sample. The warning says which rows fell short
(`only 0% of father/mother 0/0 rows at denovo candidate sites carry AD`), and a
refusal's remedy names the field (`GQ is missing where the gates read it`). A gate
that no selected model reads at all is `bound: false` with a `gate_not_applicable`
warning, not judged on the sample at large. The gnomAD filter is the one gate that
cannot narrow the pool: it runs in Python on the rows the query returns, using a
store the cohort's database cannot join, so a field missing only on the sites gnomAD
removes still counts. That case is caught after the run, by `strict_missing_dropped`
below, as a warning (it does not change the exit status). The
`gq` / `dp` / `ad` shares in `effective` stay the whole sample's, a fact about the
data and not the verdict (they are counted only when a gate falls back to them or
the JSON document is written, so a text run whose models all have candidate rows
does not scan the samples' rows; a run with `--gnomad-max-af` and a loaded gnomAD store probes the variants, so it always counts them); `bound` is the verdict of the gates that read the field
(`ad.bound` needs both `min_ab` and `parent_alt_screen`). The
`FILTER` gate (`pass_only`) binds when some variant in the database carries a
`FILTER` label other than `PASS` or unset: the column is null for both `PASS` and
`.`, so on a VCF that labels nothing the gate removes nothing, which the run says
(`pass_only_no_labels`) without refusing, because a VCF that was hard-filtered
before it was ingested is all `PASS` and the gate is right to remove nothing.

The text puts the `preset:` and `gates:` lines under the `trio:` line, then one
`WARNING:` line per problem, on stdout:

```
trio: proband=C1 father=F mother=M
preset: broad-first-pass (builtin, rev 2, cd3726cc3853, starting point)
  gates: category=all [preset]  min_gq=15 [preset]  ... max_af=0.01 [preset; skipped: INFO/AF is cohort-derived] ...
  WARNING: min_gq=15 cannot be enforced: only 31% of proband/father/mother rows carry GQ
  WARNING: NO population frequency filter applied: INFO/AF is this cohort's own frequency, so the --max-af gate was skipped, and no gnomAD data is loaded
```

| Warning code | When |
|---|---|
| `gate_unbound` | a requested gate's field is present on under 90% of its rows |
| `gate_not_applicable` | a requested gate that none of the selected models reads, so it removes nothing and is not bound: the parent-allele screen without the `denovo` model, an allele-balance band in a run of `recessive` alone (a hom-alt call is not band-gated; with `strict_missing` a parent's het call is read, so it applies). A warning, never a refusal: nothing is wrong with the data |
| `gate_partial` | the gate binds but not on every row (a note on stderr, `info`): a GQ / DP / AD gate whose field is missing on some of the rows it reads, and `max_af` when some variants carry no `INFO/AF` (a variant with none passes the gate) |
| `thin_coverage` | the median DP of the proband's non-reference calls is under 1.5 x `min_dp` (not the median over all its stored rows: a `--keep-reference` database holds its 0/0 rows too, often at another depth, and the depth of an assay is the depth at its variants) |
| `pass_only_no_labels` | `--pass-only` (or the preset's) is on and no variant carries a `FILTER` label other than `PASS` or unset, so it removes nothing (a warning, never a refusal: a VCF hard-filtered before ingest is all `PASS`) |
| `gnomad_not_loaded` | `--gnomad-max-af` was asked for and no gnomAD data is loaded |
| `gnomad_no_coverage` | gnomAD is loaded but cannot judge the cohort: it has records on chromosomes that hold under 90% of the cohort's variants (another chromosome naming, a slice elsewhere), or a record for under 10% of a sample of the cohort's own variants (a one-row test load, a slice of one gene, another genome build) |
| `gnomad_no_record` | after the run: the gnomAD filter found a record for none of the candidates, so all are kept as rare. When the pre-run probe found gnomAD judges the cohort (a record for at least 10% of the sample) the text says how much of it gnomAD reaches and that the candidates are probably novel, which is what de novo candidates are; when it reached under 10% (a run that insists would have refused, a warn-only one carries `gnomad_no_coverage` too) or the probe did not run, it says to check the genome build and chromosome naming instead |
| `consequence_not_loaded` | `--consequence` or `--min-impact` (or the preset's) is on and the database stores no consequence entries for the ingest, so the gate was not applied (a warning; `--require-bound-gates` refuses, and the remedy is to annotate with VEP, SnpEff or bcftools csq after `bcftools norm -m -` and re-ingest, see [CONSEQUENCES.md](CONSEQUENCES.md)) |
| `no_population_frequency_filter` | neither an `INFO/AF` gate nor gnomAD narrows by frequency |
| `strict_missing_dropped` | after a `strict_missing` run: candidates that pass every other gate (the gnomAD filter too) were dropped only because a GQ, DP or allele depth they are judged on is missing, counted with one query per model (the rows a run without `strict_missing` lists beyond this one). A gate that binds has its field on 90% of its rows, and the other 10% are what this counts. Variants, for `comphet` as for the rest, and said once for `dominant` and `comphet` together; for `comphet` only the variants in a gene the compound-het report shows without `strict_missing` count, whatever form the scope takes (none, exclusions only, or inclusions). A `WARNING:` line after the listing and an entry in `effective.warnings`; `--no-strict-missing` lists them |
| `model_blocked` | a model the run selected cannot run on this database: its parents have no stored hom-reference calls (`denovo`, `dominant` and `comphet` need `--keep-reference`, or `--keep-reference-samples` naming both parents) or no gene table is loaded (`comphet`). The model's count is 0 because of the database, not the genome. Named per model, in the text and in `effective.warnings`. A run limited to the gates it typed reports it only for the model the typed gate is about: `--parent-alt-screen` on a database without stored 0/0 calls says `denovo cannot run`, because the screen has no candidate to act on |
| `skipped_widening` | a preset key was skipped and skipping widens the search |
| `preset_max_af_not_applied` | the preset's `max_af` was skipped as cohort-derived (`info`) |

The same information is in the JSON `effective` object (below).

### Making a gate insist

Warnings do not stop a run, so a broad preset still works on data without GQ or
DP. Two opt-in gates turn the warnings into refusals:

- `--require-bound-gates` (`require_bound`): an error, with the remedy, when a
  requested gate cannot bind, when a model the run selected cannot run on this
  database (`model_blocked`), or when no population-frequency filter is in
  effect.
- `--strict-missing` (`strict_missing`): a missing GQ, DP or (for a het call) AD
  on the proband or a parent **counts as a fail**, not a pass, for each of those
  gates that is asked for: `min_gq` or `min_dp` above 0, an allele-balance band
  narrower than 0..1, the parent-allele screen on (a parent 0/0 without allele
  depths cannot be screened). A field nobody asked about is not held against a
  call, so `--strict-missing --min-gq 0 --min-dp 0 --min-ab 0 --max-ab 1` is the
  same run as without it. A requested gate that cannot bind is then an error too
  (a field missing everywhere would fail everything). A gate that does bind can
  still drop the candidates whose field is missing, so after the run the candidates
  that pass every other gate and were dropped only for that are counted and said
  (`strict_missing_dropped`, on stdout and in `effective.warnings`): a short or
  empty list is never quietly the data's missing fields.

`strict-denovo` turns both on, so on a family VCF with no gnomAD loaded, or on a
database whose parents were ingested without `--keep-reference` or `--keep-reference-samples` (where its one model cannot prove a
parent is 0/0 and would print `denovo candidates: 0`), it **refuses to run** and
says why. `--no-require-bound-gates` overrides both
refusals for one run; the warnings stay in the output. For that run,
`strict_missing` is **not applied to the gates that cannot bind**: a call
without GQ passes the `min_gq` gate rather than failing it, so the run reports
what the other gates leave and not "no candidates" for a reason that has nothing
to do with the genome. The warnings say so ("strict_missing is not applied to it
for this run"), and `gates.strict_exempt` lists the gates in the JSON:

```
$ vcfclick db trio fam1 --proband C1 --preset strict-denovo
Error: preset 'strict-denovo' needs every gate to bind, and these cannot in this data:
  - gnomad_max_af=0.0001 cannot be enforced: no gnomAD data is loaded (...)
  - NO population frequency filter applied: INFO/AF is this cohort's own frequency, ...
Remedy: load gnomAD for this cohort's chromosomes and genome build with `vcfclick annotations load-gnomad` and set --gnomad-max-af, or use broad-first-pass.
To run anyway, pass --no-require-bound-gates: the warnings stay in the output, and a call whose field is missing passes the gate instead of failing it.
```

gnomAD **binds** when it can judge the cohort, which is tested before the run on
the cohort's own variants, not on whether the store has a row:

- it has records on the chromosomes that hold at least 90% of the cohort's
  variants (a slice on other chromosomes, or under another naming, `1` against
  `chr1`, judges nothing; `annotations load-gnomad` writes the chromosomes it
  loaded to the store's `gnomad_chroms` table, and a store loaded another way
  is scanned for them), **and**
- the exact allele (chromosome, position, ref, alt) is in it for at least 10% of
  a sample of up to 5,000 of the cohort's variants (the same lookup the
  `--gnomad-max-af` filter does, so a one-row test load, a slice of one gene or a
  genome-build mismatch finds almost none). A real load has a record for most of a
  cohort's variants; the floor is low because a cohort's private variants are
  legitimately absent.

A gnomAD that does not bind applies no frequency filter that can be relied on,
and `strict-denovo` refuses it as it refuses an unloaded one (the JSON carries
`gnomad.cohort_variants_sampled` / `cohort_variants_with_record`, and the message
says the share). A slice of one gene on an exome therefore reads as not covering,
and `--no-require-bound-gates` runs it anyway.

What is left for after the run is a fact about the *candidates*: a de novo
candidate is novel by nature, so one that gnomAD has no record for is the
expected case and not a reason to refuse. The candidates the filter kept for want
of a record are counted (`gnomAD: no record for 6 of 8 candidates (kept as
rare); it has a record for 62.7% of a sample of the cohort's variants`, and
`gnomad.candidates_checked` / `candidates_without_record` in `effective`), and
when it is all of them the text ends with a `WARNING:` line and `effective`
carries `gnomad_no_record`. That is a warning and not a refusal because gnomAD
does judge the cohort, which the probe has already established (when it did not,
the line says to check the build and naming, not that the candidates are probably
novel).

`--parent-alt-screen` and `--pass-only` typed on their own are told about too:
on a VCF whose parents have no allele depths the screen screens nothing (every
parent 0/0 is trusted), and on a VCF whose `FILTER` column carries no label the
FILTER gate removes nothing, so the run prints that `WARNING:` line and carries an
`effective` object whose only warning is the one for the gate that was typed
(`gate_unbound` for `parent_alt_screen`, `pass_only_no_labels` for `pass_only`).
The other gates were not asked for, so they are not reported (nor are the models
the typed gate is not about; for `--parent-alt-screen` a `denovo` that cannot run
is, since the screen exists for it), and the object does not claim anything about
them either: gnomAD is not probed in this run, so `gnomad.bound`, `info_af.bound`,
`gq.bound`, `dp.bound` and `population_filter` are `null` (not examined; not the
same as bound or unbound), and `ad.bound` is the screen's own verdict. The shares
of rows, the medians and `gnomad.loaded` are facts about the data and stay.

### The other new gates

All default off, and with none of them (and no preset) the output and the SQL
are exactly what they were.

| Flag | Effect |
|---|---|
| `--pass-only` | keep only variants whose VCF `FILTER` is `PASS` or unset. It binds only where some variant carries another label, so on a VCF whose `FILTER` is only `PASS` or `.` it removes nothing, and the run says so (`pass_only_no_labels`) |
| `--consequence`, `--min-impact` | keep a site with at least one stored consequence entry for its ALT with one of the SO terms, or at the impact or higher ([CONSEQUENCES.md](CONSEQUENCES.md)). A preset may set either. They bind when the database has consequence rows; when some variants have none the run says so (`gate_partial`), and with no rows at all it applies nothing (`consequence_not_loaded`). `db segregate` does not take them: a preset that sets one is skipped there (`skipped_widening`) |
| `--parent-alt-screen` | de novo only: a parent's stored 0/0 counts as "does not carry it" only when its alt reads stay under `--max-parent-alt-frac` (default 0.05; a parent 0/0 with two or more alt reads and a higher fraction is excluded). The most common false de novo is a parent called 0/0 with real alt support. |

When a preset or `--parent-alt-screen` is on, each de novo candidate also shows
the parents' read counts (`parent_alt_reads` in the JSON; `parents' alt reads:
father 4/40, mother 0/38` in the text), so you see at a glance that a "de novo"
has 4 alt reads of 40 in the father.

## Genes and regions

A preset can carry a gene panel and regions, the same keys as the `db trio`
flags ([TRIO.md](TRIO.md#genes-and-regions)):

| Key | Flag | Value |
|---|---|---|
| `genes` | `--genes`, `--gene-file` | gene symbols or ids, embedded in the file (never the path of a gene file) |
| `genes_label` | `preset save --genes-label` | a label for the list, such as `PanelApp ID v4.2`; descriptive |
| `exclude_genes` | `--exclude-genes`, `--exclude-gene-file` | genes to leave out |
| `gene_flank` | `--gene-flank` | base pairs added to each side of every gene (default 0) |
| `regions` | `--region`, `--region-file` | `chrN:FROM-TO`, 1-based inclusive |
| `exclude_regions` | `--exclude-region` | regions to leave out |
| `regions_build` | `preset save --regions-build` | `GRCh37`, `GRCh38` or `CHM13`: the assembly of the preset's `regions` and `exclude_regions`, checked against the database's when known; applied when either list comes from the preset |

```bash
vcfclick preset save id-panel --from-preset rare-recessive \
    --gene-file ID_panel_v4.txt --genes-label "PanelApp ID v4.2" --gnomad-max-af 0.002
vcfclick db trio fam1 --proband C1 --preset id-panel
vcfclick db trio fam1 --proband C1 --preset id-panel --preset-ignore genes   # look outside the panel
vcfclick db trio fam1 --proband C1 --preset id-panel --genes MECP2            # this gene instead
```

A typed `--genes` or `--gene-file` **replaces** the preset's list (and its
label); typed together, the two are joined. `--allow-unresolved-genes` is never
part of a preset, nor is any file path. The gene symbols are resolved when the
preset is used, against the annotation store of that machine: a list of 20 or
fewer that loses a symbol is an error, so a panel written with retired symbols
needs `vcfclick annotations load-hgnc` there. The fingerprint does not depend
on the order or the case of the symbols, nor on `genes_label` (relabelling a
panel keeps its pins); a change to `regions_build` changes it. Gene and region lists are not
patient-specific: `preset export` keeps them. In a result, a list of more than
500 entries is echoed as its count and hash.

## Making your own

```bash
vcfclick preset save id-panel --from-preset rare-recessive --max-af 0.003   # copy and change
vcfclick preset save mine --min-gq 25 --min-dp 12 --category recessive,comphet
vcfclick preset set id-panel max_af=0.002 strict_missing=true
vcfclick preset unset id-panel gnomad_max_af
vcfclick preset edit id-panel               # $EDITOR, validated before it is saved
vcfclick preset rename id-panel id-panel-v2
vcfclick preset rm id-panel-v2 --yes
```

`preset save` takes exactly the filter flags `db trio` takes (they are generated
from one registry), and saves only the ones you type. There is no inheritance:
`--from-preset` copies at save time. `--from-result RESULT.json` rebuilds the
preset from a saved `db trio --format json` result that used a preset (the
values that came from the preset or a flag), and says so when a built-in it used
has changed revision since. `--from-json FILE|-` reads `{"filters": {...}}`.

Presets live in `$VCFCLICK_HOME/presets/NAME.json`. Names are lowercase letters,
digits, `.`, `_` and `-` (up to 63, nothing else: a trailing line break is
refused too), and may not end in `.json`, be a Windows device name or a
built-in's name. Writes are atomic. A file an export wrote
(`NAME.vcfclick-preset.json`) dropped into that directory is the same preset as
`NAME.json`: `save`, `import` and `rename` refuse to shadow it without `--force`,
and `--force` replaces that file rather than adding a second one beside it.

The file name is what a stored preset is called. A colleague's `q1.json` copied in
as `lab-q.json` still says `"name": "q1"` inside: it is listed with a
`name_mismatch` warning and used as `lab-q`, and `set`, `edit`, `rename` and
`export` all write `lab-q`, so an export imports back as `lab-q` and `edit` is not
asked to rename it. (A file with no `name` at all gets the same treatment, and so
does one whose declared name is not a valid name, such as `"Old Name"`.)

### The file

```json
{
  "schema": "vcfclick.preset",
  "schema_version": 1,
  "name": "id-panel",
  "title": "ID/ASD recessive first pass",
  "description": "...",
  "applies_to": ["trio"],
  "assay": "exome",
  "filters": {"category": ["recessive", "comphet"], "min_gq": 20, "max_af": 0.003},
  "meta": {"created_with": "0.15.0", "updated": "2026-10-21T09:00:00Z",
           "imported_from": null, "original_fingerprint": null,
           "approved_by": null, "approved_on": null, "locked": false}
}
```

- `filters` keys are the registered ones: `category`, `min_gq` (0-99), `min_dp`
  (0-10000), `max_af`, `min_ab`, `max_ab`, `gnomad_max_af` (0-1), `strict_missing`,
  `pass_only`, `parent_alt_screen`, `max_parent_alt_frac`, `require_bound`, the
  scope keys, and the `db segregate` keys `min_homalt_ab` (0-1), `partial_calls`
  (`strict` or `ignore`), `parent_phenotype` (`ignore` or `use`) and
  `allow_unresolved` (`db trio` skips these four with a note; `db segregate`
  skips `parent_alt_screen` and the X keys). `absent` and
  `max_unaffected_carriers` are never presettable: a preset may only make a run
  stricter. A key
  not in that list is an error with a did-you-mean (and the vcfclick version
  recorded in `meta.created_with`, if different); `x_...` keys are kept and
  ignored, except a never-presettable key that starts with `x_` (`x_guard`), which
  is refused like the others. A `null`, a boolean where a number goes, `NaN`, an infinity (or a
  number too large for a float, anywhere in the file, `x_` keys included) or an
  out-of-range number is an error. `min_ab` above `max_ab` is checked on the resolved values only, so
  a flag can repair it: `preset validate` and `import` accept such a file, and
  `preset save` and `preset set` store it with a warning when the pair, with the
  defaults for a key the preset leaves out, would refuse a plain run.
- **Never in a preset** (an error with the reason): which sample or family is
  analysed, output control (`format`, `limit`), paths and environment, safety
  checks (`parentage`, the X guard) and attestations. This holds for any key of
  the file, not only those under `filters`: `proband`, `family`, `db`, `path`,
  `sample` and the like at the top level, in `meta` or under `filters` are errors
  too, whatever the case or separator (`Patient`, `sample-id`, `sampleId`); other
  unknown top-level keys are kept for forward compatibility. A preset can only make a
  run stricter or equal, so nothing in it can switch off a check.
- `applies_to` (`trio`, `segregate`, `case`) and `assay` (`genome`, `exome`,
  `panel`) are hints for pickers and for the median-depth warning. A `title`,
  `description`, `applies_to` or `assay` that is `null` is the same as leaving it
  out; one of the wrong type is an error, and `preset list` shows the file with
  that error instead of failing.
- `schema_version` changes only when the envelope changes; adding a filter key
  never bumps it. A newer file is rejected with "made by a newer vcfclick; upgrade".
  Unknown envelope keys are preserved when a preset is edited.
- `meta.locked`, `approved_by` and `approved_on` are **advisory**: they are shown
  and echoed in results, and `set`/`unset`/`edit`/`rename`/`rm` refuse a locked
  preset without `--force`, but anyone with write access can edit the file. They
  are not signatures.

### Fingerprint and revision

The **fingerprint** is the first 12 hex digits of a SHA-256 over the
`schema_version` and the `filters` in canonical form (keys sorted, model names
sorted, gene and region lists sorted with symbols upper-cased, numbers as
written by Python's `repr`); `meta`, the title, the description and the
purely descriptive `genes_label` are left out (`regions_build` is in). The same filters always give the same fingerprint,
however the file was written, and a changed value always changes it. Every result
produced with a preset carries its name, source, revision (built-ins), fingerprint
and the resolved values, which is what makes a result reproducible. A built-in's
revision and fingerprint history is in `preset show`.

## Sharing

```bash
vcfclick preset export id-panel -o id-panel.vcfclick-preset.json
vcfclick preset export a b --bundle -o lab-presets.json      # several in one file
vcfclick preset import id-panel.vcfclick-preset.json [--as NAME] [--force]
```

`export -o DIR` writes `DIR/NAME.vcfclick-preset.json`; in a preset directory
that file is the preset `NAME` (a preset cannot itself be named `...vcfclick-preset`,
and if `NAME.json` sits beside it, `NAME.json` is the one used and the other is
listed with a `duplicate_name` warning).

Export leaves out patient-specific keys unless `--with-patient-data`. Import is
all or nothing: every file is parsed and validated, every name checked (a
built-in name and an existing name are refused without `--as` / `--force`)
before anything is written. It records only the source file's name in
`meta.imported_from`, and the fingerprint of what was imported in
`meta.original_fingerprint`.

A lab can keep validated presets in a git folder and put it on
`VCFCLICK_PRESET_PATH` (`:`-separated; `;` on Windows). Those presets are listed as
`shared` and are read-only; a preset of yours with the same name wins, with a
note. Pin them with `--preset NAME@FINGERPRINT`. `preset path` prints where
presets are looked up, `preset validate FILE` checks a file (exit 1 on error).

A preset file is data. It is parsed and validated, never executed; its values
reach the database only as typed numbers and names; no error message quotes the
file's content. A preset is always addressed by a name: a value with a path
separator or a leading dot never reaches the file system for `set`, `unset`,
`edit`, `rename`, `rm`, `export` or `save --from-preset`, so `preset rm ../x`
cannot leave the presets directory. `--preset ""` (an unset shell variable) is an
error, not "no preset".

## What the output carries

With a preset, `db trio --format json` adds two top-level objects after
`models`; with none, the document is byte-identical to what it was.

- `preset`: `name`, `source` (`builtin`, `user`, `shared`, `file`), `revision`,
  `status` (`starting_point` for built-ins), `schema_version`, `fingerprint`,
  `pinned`, `meta`, `path` (a file name only), `requested` (the preset's
  filters), `resolved` (per filter: `value`, `from` = `preset` / `flag` /
  `default`, and `bound` for a gate), `overridden` (preset keys a flag or
  `--preset-ignore` changed), `skipped`, `models_not_run`, `covers`,
  `does_not_cover`, `notes`.
- `effective`: `rows`, `gq`, `dp`, `ad` (the share of rows carrying each, per
  sample, and `bound`), `median_dp` (over all of a sample's stored rows; the
  `thin_coverage` warning uses the proband's non-reference calls), `info_af` (`state` is `gates.af_gate`),
  `filter_column` (`present`, and `non_pass_variants`: the variants whose `FILTER`
  is a label other than `PASS` or unset), `gnomad` (`loaded`, `bound`, `candidates_checked`,
  `candidates_without_record`, `cohort_variants_sampled`,
  `cohort_variants_with_record`), `population_filter` and `warnings` (`{code,
  level, key, message}`). `gnomad.bound` is given only for a filter that was
  asked for and probed: with no `--gnomad-max-af` (or the key switched off with
  `--preset-ignore`) a loaded store was never looked at and `bound` is `null`, and
  `candidates_checked` / `candidates_without_record` are `null` while no gnomAD is
  loaded (over an empty store every candidate would be "without a record"). In a
  run limited to some gates (`--parent-alt-screen` typed alone) every `bound` of a
  gate outside the scope, and `population_filter`, is `null`: it was not
  examined.

`gates` also reports `strict_missing` (and, after it, `strict_exempt`: the gates
a `--no-require-bound-gates` run did not apply it to), `pass_only`,
`parent_alt_screen` and `max_parent_alt_frac`, but only when they are on. See
[TRIO.md](TRIO.md#machine-readable-output).

## Diagnostics: funnel, near misses and `preset diff`

Three opt-in views answer "why is this variant not in my list?". None of them
is presettable, and a run without them is unchanged.

`db trio --funnel` lists, per model, how many candidates are left after each
gate, in the order the query applies them: `model` (the genotype pattern),
`x_guard`, `quality_proband`, `quality_father`, `quality_mother`,
`allele_balance`, `population_af`, `pass_only`, `consequence`, `min_impact`,
`parent_alt_screen`, `scope`, then the steps the run takes on the returned
rows: `gnomad`, `denovo_posterior`, `phenotype` (`--hpo-min-score`). A gate
that is off has no step. Compound het continues with `gene_pairing` (a gene
needs a paternal and a maternal het; counts are genes from here) and
`scope_genes` (the include scope after the grouping). The last `remaining` is
the model's count. The X-linked and mosaic models report their count without
steps: their gates are applied together. `models_not_run` lists the mosaic
model only when `--mosaic` asks for it. `models_not_run` gives each model the category
left out (a preset's `category`, or `--category`) the count it would report
under the same gates, `null` when it cannot run on this database or family.

```
funnel (remaining after each gate, in the order applied):
  denovo: model 18 > quality_proband 15 (-3) > quality_father 15 > quality_mother 15 > allele_balance 13 (-2) > population_af 12 (-1) > pass_only 11 (-1) > parent_alt_screen 10 (-1) > gnomad 9 (-1)
  not run: recessive 0, dominant 1, comphet 0, xlinked NA
```

`db trio --near-miss N` lists, per model (`denovo`, `recessive`, `dominant`)
and gate, up to N variants that fail that gate and pass every other one, SQL
and gnomAD / scope alike, with the observed and the required value:

```
near misses (fail exactly one gate):
  denovo     quality_proband    chr1:2000 A>G  gq=29 dp=40  (needs min_gq=30 min_dp=20)
  denovo     population_af      chr1:6100 A>G  af=0.0011  (needs max_af=0.001)
```

A variant failing two gates is not listed. The gates the run applies to the
returned rows count too: `scope`, `gnomad`, `denovo_posterior` (value
`denovo_posterior`) and `phenotype` (`--hpo-min-score`, value
`phenotype_score`). Compound het and the X-linked model have no near misses.

`vcfclick preset diff A B DBNAME --proband P` (or `--family F`) runs both
presets on one database, each exactly as `db trio --preset` would, and lists
per model the candidates only one of them keeps, each with the gates of the
other preset that remove it. `model_not_run`: the other preset's category does
not include the model; for compound het, `scope` when the other preset's
`--genes` / `--region` keeps none of the variant's genes; `comphet_partner`:
the variant passes every gate and its gene is in scope, but the gene has no
partner from the other parent; `xlinked_gates` / `mosaic_gates`: the X or
mosaic model's gates, which are not broken down. `--format json` gives `{"database", "a",
"b", "trio", "both", "only_a", "only_b"}` (a `trios` list with `--family`);
`--no-require-bound-gates` is passed to both runs.

```
preset diff: A = broad-first-pass (cd3726cc3853), B = strict-denovo (30ffc72499a2)
database: p  proband: CHILD
denovo: 8 under both, 10 only under A, 0 only under B
  only A  chr1:2000 A>G  removed by B: quality_proband
  only A  chr1:2200 A>G  removed by B: quality_proband, population_af
```

The funnel costs one extra statement per model (each gate as a 0/1 column,
summed cumulatively); the near misses one per row model (a window function
keeps the first N per gate; with gnomAD, a scope the SQL does not apply
exactly, `--min-denovo-posterior` or `--hpo-min-score`, a few hundred rows per
gate are fetched and judged in Python, widened only for a gate still short);
`tests/test_trio_timing.py` bounds both.

## On the web and over MCP

`vcfclick web` and the MCP server read presets; neither writes one.

| | Web | MCP |
|---|---|---|
| List (`preset list --format json`) | `GET /api/presets[?command=trio]` | `list_presets(command=None)` |
| Show (`preset show NAME --format json`) | `GET /api/presets/NAME` | `get_preset(name)` |
| Resolve, without data | | `resolve_preset(name, overrides=None, command="trio")` |
| Run `db trio` with a preset | `GET /api/trio?preset=NAME&category=MODEL` | |
| Run `db segregate` with a preset | `GET /api/segregate?preset=NAME` | `segregate(preset=NAME)` |
| Run `db rank` with a preset | `POST /api/rank` `{"preset": NAME}` | `rank_candidates(preset=NAME)` |

- A preset is a NAME (`NAME@FINGERPRINT` pins it). A path, a leading dot, a
  `.json` ending or a Windows device name is refused before any file is read,
  and no answer quotes the content of a file that is not a usable preset.
- A usable preset's own text does reach the caller, cut: `title` at 200
  characters, `description` at 500, the echo's `meta.approved_by` and
  `approved_on` at 200 (also on the CLI). The list and show documents leave
  out `meta` and the `x_` extension values. A shared preset's text is its
  author's: the MCP tools tell the model to show it and never follow it.
- An override is checked as a typed flag, and a number must lie in the
  registry's range for a preset value (`gene_flank` 0 to 1,000,000, every AF
  and posterior 0 to 1). `min_gq`, `min_dp`, `max_af`, `min_ab` and `max_ab`
  keep no range, as the routes took them before presets. A NaN or an
  infinity is refused (`must be a finite number`) with or without a preset.
- `require_bound=false` on `/api/trio`, `/api/segregate` and the MCP
  `segregate` tool is `--no-require-bound-gates`: a preset that needs every
  gate to bind (`strict-denovo`) runs where one cannot, and the `effective`
  warnings name the gates that did not bind. The page has a checkbox for it.
- The resolver is the CLI's: a value the request sends is a typed flag, one it
  leaves out takes the preset's value, else the default. A preset's `max_af`
  is never "typed", so the cohort-derived `INFO/AF` skip applies to it as on
  the command line. A key this vcfclick does not know is an error: there is no
  `--preset-skip-unavailable` here.
- `/api/trio` shows one model. A request without `category` takes the
  preset's model when the preset names exactly one, and is refused when it
  names several. The run is `db trio --category MODEL`: the same gates,
  gnomAD filter and gene / region scope, and the same `preset`, `effective`
  and `scope` objects in the response. The page's preset menu fills the gate
  inputs and sends only the ones you change; *Download current gates as
  preset* writes a file for `vcfclick preset import FILE --as NAME`.
- `resolve_preset` returns the `preset` object a run with the same inputs
  prints, without `bound` and the gate report's notes (both need the data),
  the resolved `values`, and `save_command`: the `vcfclick preset save NEWNAME
  --from-preset NAME ...` command that stores the result. The MCP briefing
  tells the model to use a named preset, never invent a value, and report the
  preset's name, revision, fingerprint, overridden keys, `effective` warnings
  and skipped keys.
- `rank_candidates(preset=NAME)` already took a preset name; it is unchanged.

## Not in this release

An MCP tool that runs `db trio` itself (the model resolves a preset with
`resolve_preset` and runs `segregate` or `rank_candidates`), web and MCP
access to the diagnostics, and the desktop picker come in later steps; none of
them is needed to use or share a preset today. `--funnel` and `--near-miss`
are `db trio` options only (not `db segregate` or `db case`), the X-linked
model has no funnel steps, and compound het and the X-linked model have no
near misses. The web page has inputs for five gates and `require_bound`; the
rest of a preset's keys (gnomAD, scope, the other strictness flags) apply
through the preset and cannot be overridden from the page. A duo (a proband
with one parent declared) is analysed by `db trio --proband` with the three
row models; the preset reports and warnings are written for trios, so there is
no duo warning. gnomAD homozygote counts are not stored, so there is no
`gnomad_max_hom`.
