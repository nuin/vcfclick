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
  `partial`), `patterns`;
- `genes`: the gene-level hits (see [Gene level](#gene-level));
- `flagged`: ClinVar pathogenic variants an affected sample carries (see
  [Known pathogenic](#known-pathogenic-view-flagged));
- `phenotype`: every listed class ranked by the HPO match of its gene (see
  [Phenotype](#phenotype-view-phenotype));
- `all`: every view (`genes` only with `--level gene`, `phenotype` only
  when there are terms).

`views.genes`, `views.flagged` and `views.phenotype` are in the document
only when they ran.

`--class` lists only some classes. `patterns` is the carrier-pattern
table: for each exact set of carriers, the count and the classes.
`--view patterns --carrier-set S1,S2` lists the rows carried by exactly
those samples. `exclusions` names, per unaffected sample, the variants
only it excludes, with a hint to re-run it as `--compare`.

Rows sort by class, status, groups passing, affected hom-alt dosage,
INFO/AF and position (`--sort position` for position only).

## Gene level

`--level gene` asks the rule of a gene instead of one variant: each
labelled sample brings its own variants in the gene. A sample qualifies
for a gene with

- `--model any`: a variant it carries (het or hom-alt);
- `--model recessive`: a hom-alt variant, or two het variants;
- `--model comphet` (gene level only): a pair of het variants not proven
  to sit on one haplotype.

A group qualifies when `--min-affected` of its affected samples qualify
(comphet: carry the SAME pair). It passes when no unaffected sample that
counts there qualifies too (comphet: carries both variants of the pair).
On chrX an unaffected sample never excludes; recessive and comphet skip
chrX. A gene is `shared` when `--min-groups` groups pass and
`excluded_by_unaffected` when that many qualify but fewer pass. At gene
level `--min-groups` defaults to 2 when there are two or more groups (a
hit in the family AND in the unrelated patient), else 1;
`rules.gene_min_groups_effective` says which. The variant views keep their
own default of 1.

The gene level needs a rarity filter: the INFO/AF gate applied (or a typed
`--max-af`), `--gnomad-max-af` with gnomAD loaded, or `--max-other-alleles`.
Without one the `genes` view is blocked with `needs_rarity_filter`; without
gene annotations, with `needs_genes`. Every variant inside a gene's extent
counts, introns included (`consequence_unverified` is true on every gene,
and the run warns `gene_level_no_consequence`). A gene row has
`gene_length`, `n_variants` and `variants_per_kb`, so a long gene is not
read as enrichment; `frequently_variable` is null (no list is bundled).
Genes sort by groups passing, then qualifying samples, never by a score.
A gene row lists at most 200 of its variants (`truncated`), each with one
call per labelled sample. A gene is one symbol on one contig: a symbol with
loci on two contigs (PAR genes on chrX and chrY) gives two rows, and
duplicate loci of a symbol on one contig merge, a variant counted once.

Phase. A comphet pair is `possible` with `phase: unknown` unless the
database records read-backed phase (`genotypes.alt_hap` with a phase block
`ps`, from `db ingest --phasing`): two calls of one sample with `alt_hap`
in one block are `cis` or `trans`. A cis pair does not qualify that sample;
`trans` in every qualifying sample makes the pair `phased`.
`views.genes.phase_available` says whether the column exists. Relatives
who share a pair usually share its phase, so a family adds no phase
evidence.

`--explain-gene SYMBOL` (repeatable, case-insensitive) runs `--explain` on
every variant of the gene at which a labelled sample has a stored ALT call
(at most 500 per locus, counted after that filter, so a gene with many
variants of unlabelled samples still lists the labelled samples' sites).

## Known pathogenic (`--view flagged`)

`--view flagged` lists the ClinVar pathogenic or likely pathogenic records
an affected sample carries (any stored ALT call, whatever its quality),
whatever gate dropped them, each with `dropped_by` (the stages that remove
it elsewhere: `quality`, `af_gate`, `other_alleles`, `contig_scope`,
`scope`, `rules`) and `clinvar`, `review_stars`, `clinvar_id`. A record
counts when its significance is pathogenic or likely pathogenic and nothing
else (`Pathogenic|risk_factor` counts), it is not conflicting, and it has at
least `--rescue-min-stars` review stars (default 2). The view names the
ClinVar release and is never counted in the funnel or the classes. Without
ClinVar loaded it is blocked with `needs_clinvar`. On the web and MCP
sessions, which cannot write the ClinVar loci to a file, it is blocked with
`too_many_variants` when the affected samples carry more than
`--max-sql-rows` variants; the other views of `--view all` still return.
A P/LP record can be wrong for this phenotype, and a local release may be out of date.

## Phenotype (`--view phenotype`)

`--view phenotype` lists the rows of every class but `other` (`shared`,
`excluded_by_unaffected`, `near_shared`, `private`, `partial`), each with
its `compare_class`, ranked by the phenotype match of its gene. `--hpo-method`
selects `ic` (default: gene information-content ratio, 0..1), `resnik`
(ontology-aware Resnik similarity, 0..1; needs `annotations load-hpo-ontology`),
or `disease` (disease log10 likelihood ratio from `annotations/phenosim.py`;
needs `annotations load-gene-disease` and `load-hpo-ontology`, adding
`best_disease`, `matched_terms`, `unmatched_terms` per row), matching
`db trio --hpo` ([PHENOTYPE.md](PHENOTYPE.md)) after `annotations hpo-check`.
A row takes the best score of the genes at its position. Each row gains
`phenotype_score`, `phenotype_terms`, `phenotype_gene`, `moi_compatible` and
`per_sample`.

The query is `--hpo` (repeatable, comma lists, `@FILE`) and `--hpo-file
FILE` (one term per line, `#` starts a comment) together. Without them it
is the union of the affected samples' `hpo_terms` in the compare file
(`hpo.source` is `compare_file`). Each affected sample with terms of its
own in the compare file also gets its own score of the row's gene in
`per_sample` (`sample`, `carries`, `phenotype_score`, `phenotype_terms`),
whichever query ranks the rows. `--hpo-min` (alias `--hpo-min-score`,
0..1) drops the rows scoring below it (`n_below_min`).

`moi_compatible` reads the gene's inheritance modes (`gene_disease`, the
store `db rank` reads) against the affected carriers' genotypes:
`compatible` is true, false or null, with a `reason` and the gene's
`modes`. A het in a gene whose only modes are recessive (AR, XLR) is
`single_het_in_recessive_gene` and false, unless each het carrier has a
second het row in the gene (`possible_compound_het`, phase unknown). A
row where every affected carrier is hom-alt is `homozygous`. A gene with no
mode is `no_known_mode` and a chrX row `sex_chromosome` (both null: zygosity
is not interpreted on X). A row no affected sample carries (an
`excluded_by_unaffected` or `private` row of an unaffected sample) is
`no_affected_carrier` (null). Rows with a match come first, by score; an
incompatible one ranks after the compatible matches and before the rows
with no match. It is never dropped (`n_moi_incompatible` counts them).

The top-level `hpo` object has the query (`terms`, `unknown_terms`,
`hpo_release`, `min_score`, `method` = `ic` | `resnik` | `disease`,
`term_check` when a term was mapped), `source` and `per_sample` (each sample's terms, `usable`,
`problem`, `scored_terms`, `unknown_terms`; a sample's own terms print no
stderr notes). The view is blocked, never refused: `needs_hpo` without HPO
gene data (`annotations load-hpo`), `needs_hpo_terms` with no term or none
usable, `needs_genes` without gene annotations, `needs_rarity_filter` when
no rarity filter ran (as at gene level). More than `--max-sql-rows`
candidate rows refuse `--view phenotype`; when the view runs beside another
one (`--view all`, or `--hpo` with `--view shared`) it is blocked as
`too_many_variants` and the other views still return. Without a phenotype flag or
`--view phenotype` the document has no `phenotype` view and no `hpo` key.

HPO terms describe a patient. A typed `--hpo` is not written to the compare
file; the per-sample `hpo_terms` are kept there (written by the desktop
apps or by hand). A `hpo_terms` value that is not a list, or an entry that
is not an HPO id, never stops a run: it is left out and named in that
sample's `problem` (an entry is never read as a file). No phenotype option
can be in a preset.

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
- `--clinvar-exclude` drops variants whose ClinVar significance is Benign or
  Likely benign (non-conflicting, at least 1 review star) from `shared`,
  `different`, `genes`, and `phenotype` views (and records `clinvar_exclude`
  in `--explain`). Never drops `--view flagged`. Without ClinVar loaded,
  warns `clinvar_not_loaded` (refused under `--require-bound-gates`).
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

`--write-compare-file` also saves the run (`last_run`: when it ran, the
ClinVar release, and per listed view its rows with class and status).
`--since NAME|PATH` compares this run with that saved run, or with an
earlier `--format json` document, and adds `since`: per view the rows that
are `new`, `dropped` or `changed` (class or status). Rows are keyed by
`CHROM:POS:REF:ALT`, gene rows by `gene:SYMBOL:CHROM`. A view cut at
`--limit` in either run cannot say what is gone: it is in
`incomplete_views` and reports no dropped rows. When the earlier run cut
the view it reports no new rows either, since a row past the old cut may
have been there. A saved `--format json` document gives the ClinVar
release of its own flagged view, else null.

Shortlist. `--tag CHROM:POS:REF:ALT=TAG` (repeatable; `candidate`, `vus`,
`excluded`, `reviewed`, `needs_sanger`, or `none` to remove) and `--untag`
write the compare file's `shortlist` (`--write-compare-file`, else the
`--compare-file` itself), with `--note` and the time. Re-tagging a
variant without `--note` keeps its note; the same tag word keeps its first
time. The `db case` record
(M12) keeps its own tags: those need a proband and a variant of the case's
rank run, so a compare row is tagged here.

A compare file holds sample identifiers. Do not commit or paste it;
`*.compare.json` is git-ignored.

## Output

`--format text` (default), `json`, `tsv` (one column per sample, `#`
header lines with the design and filters; with `--view genes` one row per
gene), `bed` (a gene's variants too) or `html` (one self-contained page:
samples and relationships, checks and warnings, funnel, classes, the
shortlist by tag, the first rows of each view, `since`, provenance; every
value HTML-escaped). Call glyphs: `0/1`,
`1/1`, `0/0` stored, `~` reference read from absence, `?` unresolved, `./.`
no-call; `*` marks an affected column.

The JSON has `design`, `keep_reference`, `reference_samples`, `calling`,
`absent`, `partial_calls`, `gates`, `rarity`, `rules`, `filters`,
`annotations`, `warnings`, `sort`, `funnel`, `classes`, `exclusions`,
`views`, `steps`, `notes`, `provenance`, plus `qc`, `identity`, `explain`,
`explain_gene`, `since` and `hpo` when asked, and `preset` / `effective` / `scope`
when a preset, compare file or scope is in use. A row has `compare_class`, `status`, `calls` (one per labelled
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
`filters` holds filter keys as typed flags (`{"min_gq": 30, "clinvar_exclude": true}`). `hpo_terms`
(HPO ids only; an `@FILE` value is refused), `hpo_min_score` and `hpo_method`
(`ic`, `resnik`, `disease`) drive the
phenotype view. They do not read or write compare files and accept no SQL.
Sample ids and HPO terms sent to the MCP tool pass through the LLM client.

## Limits

No de novo, inheritance or penetrance claim. Structural variants, CNVs,
repeat expansions and heteroplasmy are not analysed.
