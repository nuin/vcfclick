# Comparing labelled samples (`db compare`)

`vcfclick db compare` answers one question: which variants do these samples
share, and which differ? You label 2 to 32 samples of one ingestion
`affected`, `unaffected` or `compare`. There is no proband and no parent
logic. Every row shows one call per labelled sample.

```bash
vcfclick db compare fam7 \
    --affected C1,C2,C3,P9 --unaffected AU --compare GM \
    --group fam7=C1,C2,C3,AU --calling joint
```

Research preview, not clinical. Shared is not evidence of causality.
Close relatives share about half their rare variants by descent, so a
variant shared by three siblings is expected, not a finding.

For a sibship with both parents sequenced, `db segregate`
([TRIO.md](TRIO.md#sibling-segregation)) applies parent logic; `db compare`
says so when every labelled sample is a child of one sequenced pair. For a
cohort-scale contrast of allele frequencies use `db diff`. The case record
(`db case`, [CASE.md](CASE.md)) is a separate thing: it holds a trio run's
shortlist and review state.

## Labels and groups

| Label | Role |
|---|---|
| `affected` | must carry the variant (at least one is required) |
| `unaffected` | a carrier excludes the variant (inside its group if it has one, everywhere otherwise) |
| `compare` | shown as a column, never part of a rule |

- `--affected`, `--unaffected` and `--compare` are repeatable and take
  comma lists. A sample has one label.
- `--family FAM` seeds the labels from the pedigree: affected, unaffected,
  and unknown phenotype as compare. A label flag wins per sample.
- `--group NAME=S1,S2` (repeatable, at most 8 groups) puts affected and
  unaffected samples into a group. Affected samples in no group form `main`.
  A compare sample takes no group. `--group-by family` makes each pedigree
  family a group. An unaffected sample whose family holds no affected
  sample stays a global control and excludes in every group.
- `--min-affected N|all` (default `all`): how many affected of each group
  must carry. `--min-groups N|all` (default 1): how many groups must pass.
- `--model any|recessive` (default `any`): `recessive` needs hom-alt in the
  affected and excludes only on an unaffected hom-alt.

An unknown sample is refused with the nearest names. More than 32 samples
is refused with a pointer to `db diff`.

## Member states

Each labelled sample gets one of the nine states `db segregate` uses (the
SQL is shared, `cli/sample_states.py`): `hom_ref`, `het`, `hom_alt`,
`absent_called`, `no_call`, `low_quality`, `absent_unknown`,
`ref_partial_site`, `ref_alt_reads`. A call below `--min-gq`, `--min-dp` or
the allele-balance gates is `low_quality`.

`genotypes` is sparse: a 0/0 is stored only with `db ingest
--keep-reference`. Without a stored 0/0, a sample with no row is
`absent_called` where the site's calls are all accounted for
(`variants.n_called` plus `missing_genotypes` equals the cohort size), else
`absent_unknown`.

## Reading reference from absence

`--calling joint|merged|unknown` (default `unknown`) says how the cohort was
called. It is a statement about the data and is never in a preset.

`--absent` decides whether `absent_called` proves a non-carrier:

| `--absent` | Reference read from absence |
|---|---|
| `strict` | never: only a stored 0/0 proves a non-carrier |
| `called` | yes, where the call accounting is complete |
| `auto` (default) | yes only when `--calling joint`, no unaffected or compare sample has a stored 0/0, and at least 99% of a positional sample of sites have complete accounting |

The document's `absent` object gives the policy, the effective value, the
reason and the accounting fraction.

## Classes and status

Each variant carried by a labelled sample gets one class, in this order:

| Class | Rule |
|---|---|
| `shared` | at least `--min-groups` groups pass: enough affected carry it and no unaffected of the group (or with no group) does |
| `excluded_by_unaffected` | it would be shared, but an unaffected sample carries it |
| `near_shared` | at least 3 affected, at least 2 carry it, and all but one carry it or are unresolved |
| `private` | exactly one labelled sample carries it, and that sample is affected |
| `partial` | some affected carry it, none of the above |
| `other` | only unaffected or compare samples carry it (counted, not listed) |

A group needs at least one strict carrier; an unresolved affected sample
(`no_call`, `low_quality`, `ref_partial_site`, `ref_alt_reads`) can count
toward `--min-affected`, which makes the row `compatible`.

A `shared` row has a status:

- `consistent`: every needed proof is a stored call;
- `consistent_inferred`: an unaffected non-carrier was read from absence;
- `compatible`: a passing group relies on an unresolved affected sample, or
  a needed unaffected sample is unresolved.

`--min-status` drops weaker shared rows from the listing (default
`compatible`, keep all).

On chrX (listed for `--model any` only) an unaffected carrier never
excludes, and is listed in `x_unaffected_carriers`. Y, PAR labels,
mitochondrial and other contigs are skipped and counted in
`design.counts.skipped_sites`; `design.mito` lists each sample's
mitochondrial carrier count.

## Views

`--view` picks what is listed:

- `summary` (default): counts and the ten best-ranked shared rows;
- `shared`, `different` (`excluded_by_unaffected`, `near_shared`, `private`,
  `partial`), `patterns`, `all`.

`--class` lists only some classes. `patterns` is the carrier-pattern
table: for each exact set of carriers, the count and the classes.
`--view patterns --carrier-set S1,S2` lists the rows carried by exactly
those samples. `exclusions` names, per unaffected sample, the variants
only it excludes, with a hint to re-run it as `--compare`.

Rows sort by class, status, groups passing, affected hom-alt dosage,
INFO/AF and position (`--sort position` for position only).

## Filters

The filter options come from the shared registry
([PRESETS.md](PRESETS.md)), so `--preset NAME` works as it does for
`db trio`: `--min-gq`, `--min-dp`, `--min-ab`, `--max-ab`,
`--min-homalt-ab`, `--max-af`, `--gnomad-max-af`, `--pass-only`,
`--partial-calls`, `--strict-missing`, `--require-bound-gates`, the gene and
region scope (`--genes`, `--region`, ...), `--panel-mode filter|flag`,
`--max-other-alleles` and the compare rules above.

- `--max-af` default 0.01. INFO/AF that is the cohort's own frequency is
  skipped, as in `db trio`. When that cannot be checked and the cohort has
  fewer than 50 samples, the default is not applied
  (`af_unverified_small_cohort`): in a small cohort a shared het has a high
  cohort AF. Type `--max-af` to apply it.
- `--max-other-alleles N` drops sites where the cohort carries more than N
  alt alleles outside the labelled samples (needs `variants.ac_called`).
- `--panel-mode flag` keeps rows outside the gene or region scope and
  marks them `in_scope: false`.
- With no INFO/AF gate, gnomAD or `--max-other-alleles` in force, the
  document warns `no_population_frequency_filter`; `--require-bound-gates`
  refuses instead.

The `funnel` lists the stages in order: `carried_by_any`, `pass_quality`,
`pass_af`, `in_contig_scope`, `in_scope`, `meets_rules`, `pass_annotation`.
The SQL stages count every class; `meets_rules` counts the requested
candidate classes (`other` lies outside the candidate set, so it is in
`classes` and never in the funnel); the gnomAD stage runs on the listed
classes only (`scope: requested_classes`).

## Checks

- `qc`: per labelled sample, carried sites, het/hom ratio, Ti/Tv, call
  rate and the share of low-depth reference calls, with robust outliers
  (median and MAD, z above 3.5) named in `outlier`.
- `identity`: kinship of each labelled pair from `db relatedness`, against
  the pedigree when one is loaded (`ok`, `closer_than_declared`,
  `more_distant_than_declared`, `possible_duplicate`, `unverified`), and
  chrX sex against the declared sex. `--no-qc` / `--no-identity` skip them.
- `design.relationships`: for pairs in one pedigree family, the expected
  kinship and the expected share of rare variants by descent.
  `n_independent_carriers` per row counts siblings and parent-child pairs
  as one observation.

## Explain

`--explain CHROM:POS:REF:ALT` (repeatable) gives each sample's state and
call at the locus, the class and status it gets, and every stage that
drops it (`quality`, `af_gate`, `other_alleles`, `contig_scope`, `scope`,
`rules`).

## Compare files

`--write-compare-file NAME|PATH` saves the labels, groups and resolved
filter options; `--compare-file NAME|PATH` runs from one. A NAME lives at
`$VCFCLICK_HOME/compare/<db>/<NAME>.json`; anything with a `/` or ending in
`.json` is a path. A typed flag wins over the file, and a preset wins over
the file's options (`preset_overrides_compare_option`). A file that names a
preset whose fingerprint changed warns `preset_changed`.

The shape is the case-file shape (`version`, `name`, `ingest_id`,
`calling`, `samples` with `label`, `group`, `hpo_terms`, `filters` with
`presets`, `options`, `explicit`, `shortlist`, `provenance`). Unknown keys
at any level are kept on a round trip. Refused: a newer `version`, a
duplicate sample, a label outside the three, a group on a compare sample, a
malformed shortlist variant.

A compare file holds sample identifiers. Do not commit or paste it;
`*.compare.json` is git-ignored.

## Output

`--format text` (default), `json`, `tsv` (one column per sample, `#`
header lines with the design and filters) or `bed`. Call glyphs: `0/1`,
`1/1`, `0/0` stored, `~` reference read from absence, `?` unresolved, `./.`
no-call; `*` marks an affected column.

The JSON has `design`, `keep_reference`, `reference_samples`, `calling`,
`absent`, `partial_calls`, `gates`, `rarity`, `rules`, `filters`,
`annotations`, `warnings`, `sort`, `funnel`, `classes`, `exclusions`,
`views`, `steps`, `notes`, `provenance`, plus `qc`, `identity`, `explain`,
and `preset` / `effective` / `scope` when a preset, compare file or scope is
in use. A row has `compare_class`, `status`, `calls` (one per labelled
sample: `sample`, `gt`, `state`, `evidence`, `gq`, `dp`, `ad_ref`,
`ad_alt`, `ab`), `carriers`, `groups`, `unresolved`, `excluded_by` and the
annotation fields.

`excluded_by` and `exclusions` name only the unaffected samples that void a
possible group: a global unaffected in every group, a grouped one in its own
group when its affected could pass, and under `--model recessive` only a
hom-alt call. `exclusions[].n_total` counts the excluded sites a sample voids;
`n_exclusive` the ones it alone voids (the `--compare` hint).

## Web and MCP

`POST /api/compare` ([WEB.md](WEB.md)) and the MCP `compare` tool
([MCP.md](MCP.md)) return the same JSON from plain arguments, read-only.
`filters` holds filter keys as typed flags (`{"min_gq": 30}`). They do not
read or write compare files and accept no SQL.

## Limits

No de novo, inheritance or penetrance claim. Variant level only (gene level
and flagged ClinVar rows are a later step). Structural variants, CNVs,
repeat expansions and heteroplasmy are not analysed.
