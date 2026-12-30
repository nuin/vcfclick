# Evidence records

`vcfclick db evidence` lists, for each candidate variant of a proband, the
evidence a variant classification reads: one item per code below. Each item
says whether its rule holds (`met`), does not hold (`not_met`), or cannot be
checked (`not_evaluable`, with the missing input named), and where its input
came from: the table, the release and the licence.

No ACMG/AMP criterion is decided by the items. The codes are vcfclick's
own, each names one input and one plain rule, and a classifier reads them.
`strength` and `points` are `null` on every item: no source read here
defines them. `--acmg` adds the ACMG criterion records, points and class
that the engine computes from these items ([ACMG.md](ACMG.md)).

Research preview, not for clinical use.

```bash
vcfclick db evidence fam1 --proband CHILD                       # a table
vcfclick db evidence fam1 --proband CHILD --format json
vcfclick db evidence fam1 --proband CHILD --variant chr1:1000:A:G
vcfclick db evidence fam1 --proband CHILD --hpo HP:0001250,HP:0001263
```

The MCP tool `variant_evidence` and the web route `POST /api/evidence`
return the same JSON, with the ACMG options of `db evidence` that need no
file ([ACMG.md](ACMG.md#remote-front-ends)). With inline `evidence`,
`acmg.settings.evidence_file` is `(inline records)` where the CLI gives the
file path.

## Which variants

Without `--variant`: every variant `db trio --proband CHILD` lists, under any
model, with the default gates (`--min-gq 20`, `--min-dp 10`, `--max-af 0.01`,
`--min-ab 0.25`, `--max-ab 0.75`, no gnomAD cap, the X guard on). The trio
run behind it is `db trio` itself with `--denovo-posterior` and `--parentage
check` turned on; `db trio` output is not changed by it. The command takes no
gate options and no preset: a run with other gates is `db trio`'s job.
It does take the `db trio` phase options (`--phase`, `--min-phase-pq`,
`--comphet-unphased`, `--max-gene-variants`, `--stat-min-ac`, `--close-bp`,
`--phaser-pedigree-aware`; [PHASE.md](PHASE.md)): the phase path runs when
the proband has phase data or one is given, and `--phase off` gives the
transmission-only run. The compound-het candidates and `INH_COMPHET` items
follow `models.comphet` of that run, as in `db trio`; with `--acmg`, PM3
reads the pair verdicts of the phase path, a daughter's non-PAR chrX
pairs included ([ACMG.md](ACMG.md#pm3-and-phase)).
`--limit` caps each model's listing as in `db trio`; a cut model is named in
`truncated_models`, and its items for a variant it did not list are
`not_evaluable`.

With `--variant CHROM:POS:REF:ALT`: that variant only. It need not be a
candidate (its record says `"candidate": false` and its `INH_*` items are
`not_met`), but it must be in the database.

## Codes

Every variant record lists exactly these codes, in this order.

| Code | Input | Met when |
|---|---|---|
| `INH_DENOVO` | `db trio` de novo model | the de novo model lists the variant |
| `INH_DOMINANT` | `db trio` dominant model | the dominant model lists the variant |
| `INH_RECESSIVE` | `db trio` recessive model | the recessive model lists the variant |
| `INH_COMPHET` | `db trio` compound-het model | a compound-het gene lists the variant |
| `INH_XLINKED` | `db trio` X-linked model (including its compound het genes) | the X-linked model lists the variant |
| `CALL_PROBAND` | `genotypes`: the proband's GT, GQ, DP, AD | GQ >= min_gq, DP >= min_dp, and a het call's alt fraction in [min_ab, max_ab] |
| `CALL_FATHER` | `genotypes`: the father's call | as `CALL_PROBAND` |
| `CALL_MOTHER` | `genotypes`: the mother's call | as `CALL_PROBAND` |
| `DENOVO_POSTERIOR` | P(de novo given the PL of the trio), `db trio --denovo-posterior` | posterior >= 0.9 |
| `PARENTAGE` | `db trio --parentage check`: KING-robust kinship and IBS0 per parent | every declared parent is `ok` |
| `SEGREGATION` | `db segregate` over the proband's sibship | a segregate model lists the variant as `consistent` or `consistent_inferred` |
| `CSQ_WORST` | `consequences`: the most severe entry over every transcript | impact HIGH or MODERATE |
| `CSQ_CANONICAL` | `consequences`: the entry on the canonical (MANE) transcript, with HGVS c. and p. | impact HIGH or MODERATE |
| `POP_COHORT_AF` | `variants.info_AF`, as `db trio` reads it | AF <= max_af |
| `POP_GNOMAD` | `gnomad_af`: af, af_grpmax, ac, an, nhomalt, faf95_grpmax, filters, dataset | gnomAD has a record for the allele |
| `POP_COVERAGE` | `gnomad_coverage`: the median depth at the site | median depth >= 20 |
| `CLINVAR` | `clinvar_variants`: significance, stars, conflict, review status, MC, submitters | ClinVar has a record for the allele |
| `GENE_MOI` | `gene_disease`: the gene's diseases and modes of inheritance | an assertion's mode fits a model that lists the variant |
| `GENE_DOSAGE` | `gene_dosage`: ClinGen haploinsufficiency and triplosensitivity | haploinsufficiency score 3 |
| `GENE_CONSTRAINT` | `gene_constraint`: LOEUF, pLI, missense z | LOEUF < 0.6 |
| `PHENOTYPE` | `hpo_gene_terms`: the gene's score against `--hpo` | score > 0 |
| `INSILICO_PATHOGENIC` | `predictor_scores`, else the cohort's INFO / CSQ predictor fields: the primary predictor (`--predictor`, default AlphaMissense) and every other score found | the primary score falls in a PP3 band (Pejaver 2022, Bergquist 2025); missense only |
| `INSILICO_BENIGN` | as `INSILICO_PATHOGENIC` | the primary score falls in a BP4 band; missense only |

`met` on a code is an observation, not a verdict. `POP_GNOMAD` met says
gnomAD holds the allele; whether its frequency argues for or against
pathogenicity is the classifier's question, and the value carries every
field it needs (`nhomalt`, `faf95_grpmax`, `an`).

### When an item is not evaluable

An item is never left out. It is `not_evaluable`, with `missing_input`
naming what was missing, when:

- its table holds no rows (`missing_input` is the table name, and
  `source_release` is `not loaded`): no gnomAD, ClinVar, coverage, gene-disease,
  dosage, constraint or HPO data loaded;
- a model cannot run for this trio: blocked (`needs_keep_reference` on a
  sparse ingest, `no_x_data`, `needs_genes`) or not applicable (a duo has no
  compound het);
- a member has no stored call at the site (0/0 is not stored without
  `--keep-reference`, or a no-call), or the call lacks GQ, DP or AD;
- `DENOVO_POSTERIOR` on a variant the de novo model does not list, or a trio
  member without PL;
- `PARENTAGE` without enough marker SNVs (1,000 over 10 Mb) or a declared
  parent;
- `SEGREGATION` for a plain trio (no sibling in the pedigree) or a sibship
  `db segregate` refuses (no affected child, a parent not in the data);
- `CSQ_*` when the ingestion has no consequence entries, or none for the
  allele; `CSQ_CANONICAL` when no entry is on a canonical transcript;
- `POP_COHORT_AF` when the variant has no INFO/AF, or INFO/AF looks like this
  cohort's own frequency (`db trio` skips its AF gate then too);
- `POP_GNOMAD` when gnomAD has no record and no `gnomad_coverage` bin shows the
  site was sequenced. A loaded gnomAD file may be a slice: absence is
  `not_met` only at a covered site;
- `GENE_*` and `PHENOTYPE` when the variant has no gene, `GENE_DOSAGE` for a
  gene ClinGen has not curated, `GENE_CONSTRAINT` for a gene without a
  LOEUF, `GENE_MOI` for a `--variant` no model lists (no mode to compare);
- `PHENOTYPE` without `--hpo`.

### Gene modes per model

`GENE_MOI` compares `gene_disease.moi` with the models that list the variant:

| Model | Modes that fit |
|---|---|
| denovo | AD, SD, XLD, XL |
| dominant | AD, SD |
| recessive | AR, SD |
| comphet | AR, SD |
| xlinked | XL, XLD, XLR |

A variant's genes are the genes `db trio` reports for it (gene table
overlap), else the gene table's genes at the position, plus the gene of a
canonical consequence entry.

### In silico items

`INSILICO_PATHOGENIC` and `INSILICO_BENIGN` carry the same value: the
primary predictor, its score, its calibrated band (`PP3_Supporting` ...
`BP4_Strong`, `indeterminate`, or null for a variant whose consequence
entries hold no missense entry), the citation, and `scores` with every
predictor found (score, band, origin, release). `strength` and `points`
stay null. A score read from `predictor_scores` has that table as its
source; one read from the cohort's INFO or CSQ has `variants.info_extra`
and the predictor's own licence (AlphaMissense: `LicenseRef-cohort-annotation`,
since the annotator's file is unknown). A CADD primary score on an allele
with no consequence entry makes both items `not_evaluable` with
`missing_input` `consequence (missense status)`. See
[PREDICTORS.md](PREDICTORS.md).

## Provenance

Every item carries `source_table`, `source_release` and `license`; none is
ever null.

- Cohort items (`INH_*`, `CALL_*`, `DENOVO_POSTERIOR`, `PARENTAGE`,
  `SEGREGATION`, `CSQ_*`, `POP_COHORT_AF`) name the cohort table, the release
  `ingest <ingest_id> (<ingest date>)` and the licence
  `LicenseRef-user-cohort-data`.
- Annotation items take release and licence from the store's
  `annotation_sources` row ([SOURCES.md](SOURCES.md)). A source loaded
  without a release reads `unversioned (loaded <date>)`; a store loaded
  before `annotation_sources` existed reads `unrecorded`; an empty table
  reads `not loaded`, with the licence from vcfclick's licence table.
- `GENE_MOI` may draw on several gene-disease sources at once; its release
  and licence then list each (`gencc 2026-12-01; hpo_genes_to_disease
  v2026-12-09`), and each row in its value carries its own `source` and
  `release`.

The document's `sources` lists the cohort and every annotation source an
item read, and `attribution` the notice each asks for:

- HPO (`hpo`, `hpo_genes_to_disease`): "This service/product is using the
  Human Phenotype Ontology (version ...)".
- Orphadata (`orphanet_genes`): Orphanet, product 6, its release, CC BY 4.0.
- MONDO, when a disease id shown is a `MONDO:` id: CC BY 4.0.
- GenCC (`gencc`) and its contributing sources.
- ClinGen (`clingen_validity`, `clingen_dosage`): "Clinical Genome Resource
  (www.clinicalgenome.org)" with the release.
- gnomAD (`gnomad`, `gnomad_coverage`, `gnomad_constraint`): "This tool
  includes data from the gnomAD ... release".
- ClinVar and GENCODE, with their releases.
- AlphaMissense, when a score is shown: Cheng et al. 2023, CC BY 4.0,
  with the release; REVEL, BayesDel, CADD and SpliceAI: a line saying
  the scores shown are for non-commercial use only
  ([PREDICTORS.md](PREDICTORS.md)).
- ClinGen CSpec (`cspec`), with `--acmg` when a specification was applied
  to any variant: "ClinGen CSpec registry (cspec.genome.network),
  Clinical Genome Resource, www.clinicalgenome.org, accessed DATE, CC0
  1.0." ([ACMG.md](ACMG.md#clingen-vcep-specifications-cspec)).

The table output prints these lines after the items; JSON carries them in
`attribution`, so stdout stays one JSON document.

## The document

```json
{
  "schema_version": "1.7",
  "proband": "CHILD",
  "trio": {"ingest_id": "g1", "father": "FATHER", "mother": "MOTHER", "siblings": ["SIB"]},
  "gates": {"min_gq": 20, "min_dp": 10, "min_ab": 0.25, "max_ab": 0.75, "max_af": 0.01, "af_gate": "applied"},
  "predictor": "alphamissense",
  "variant": null,
  "truncated_models": [],
  "notes": [],
  "counts": {"variants": 5, "met": 48, "not_met": 21, "not_evaluable": 36},
  "sources": [{"source": "cohort", "release": "ingest g1 (2026-12-14)", "license_spdx": "LicenseRef-user-cohort-data"}],
  "attribution": ["ClinVar (NCBI), release 2026-12-07."],
  "variants": [
    {
      "chrom": "chr1", "pos": 1000, "ref": "A", "alt": "G",
      "candidate": true,
      "models": ["denovo"],
      "genes": ["GENEA"],
      "items": [
        {
          "code": "CLINVAR",
          "category": "clinical",
          "value": {"clin_sig": "Pathogenic", "stars": 2, "conflict": false},
          "strength": null,
          "points": null,
          "met": "met",
          "missing_input": null,
          "source_table": "clinvar_variants",
          "source_release": "2026-12-07",
          "license": "LicenseRef-NCBI-public-domain",
          "reason": "Pathogenic, 2 star(s)"
        }
      ]
    }
  ]
}
```

`schema_version` follows the document: a key added is a minor bump, a key
removed, renamed or retyped a major one. 1.1 added the two `INSILICO_*`
codes and the document's `predictor` key. 1.2 added the `acmg` keys that
`db evidence --acmg` writes (docs/ACMG.md); without `--acmg` the document
is 1.1's. 1.3 added `phenotype_fit`, `segregation_file` and
`external_segregation_variants` to `acmg.settings`, and the family
criteria to each `acmg.criteria` list. 1.4 added `fasta` to `acmg.settings` and
the PVS1 record to each `acmg.criteria` list. 1.5 added
`pvs1_exclude_expert_panel` and `pvs1_critical_min_clinvar` to
`acmg.settings` and the record keys of docs/ACMG.md ("JSON": a capped BP4's
`inputs.capped_from`, PP1's reduced-penetrance inputs, the
`n_informative_affected` of each segregate hit). 1.6 added the BP7 record,
`predictor`, `spliceai_pp3` and `spliceai_bp4` to `acmg.settings`, and the
PP3 / BP4 route inputs of docs/ACMG.md ("Splice criteria"), the PS1,
PM5, PM4, BP3, PM1, PP2 and BP1 records, `protein_exclude_expert_panel`
to `acmg.settings`, a capped PM1's `inputs.capped_from`, `evidence_file`,
`user_evidence_rows` and `phenotype_assessment` to `acmg.settings`,
`acmg.unmatched_evidence` (with `--evidence-file`) and the user-asserted
PS3, BS3, PS4 and PP4 records. 1.7 added `acmg_generic` and `cspec` to
`acmg.settings`, `acmg.cspec` to each variant record when ClinGen
specifications are loaded, and `inputs.cspec` to a criterion record a
specification changed (docs/ACMG.md "ClinGen VCEP specifications").
PM3 on the phase path adds `basis`, `confidence` and `phase_flags` to each
`inputs.partners` reading (docs/ACMG.md "PM3 and phase") with no bump: a
store without phase data, and `--phase off`, keep 1.7's document byte for
byte.
The opt-in departures of docs/ACMG.md ("Opt-in departures") add keys
with no bump, and only when on: `splice_location_only: true` and
`lb_two_supporting: true` in `acmg.settings`, `inputs.splice_location_only`
on a BP7 or BP4 record the location route met, `lb_two_supporting`
`{from, rule}` on a variant's `acmg` the LB rule demoted to VUS, and the
two-point bounds in `acmg.classes`. Without the flags the document is 1.7's
byte for byte.
`--acmg-pp4-phenotype` (docs/ACMG.md "PP4 from the phenotype") adds keys
the same way, only when on: `pp4_phenotype` in `acmg.settings` (rule
version, constants, terms, HPO release), the computed PP4 record's
`inputs` (`rule_version`, `terms`, `genes`, ...), and `inputs.phenotype`
on a PP4 record an evidence-file row decided.
`db trio --format json` is
unchanged by this command; `tests/test_evidence_drift.py` maps every trio
field the collectors read to one code (`cli/evidence.py`
`TRIO_FIELD_CODES`).

## Not covered yet

- Same-codon ClinVar evidence (the other alleles sharing a `codon_key`).
- Gate options and presets: the trio run uses the defaults above.
