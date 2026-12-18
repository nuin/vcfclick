# Case report: gold

**RESEARCH PREVIEW, NOT FOR CLINICAL USE. A ranked list of candidates from stored data and public literature weights; it is not a diagnosis and not a variant classification.**

- Case: gold
- Database: t (ingest g1)
- Proband: CHILD
- Family: trio; father FATHER; mother MOTHER
- Mode: focused
- Preset: broad-first-pass (cd3726cc3853)
- Run: 1 of 1, 2026-12-18T10:00:00Z
- Versions: vcfclick=<version>, case\_schema=1.0, rank\_schema=1.0, evidence\_schema=1.7
- Status: open
- Criteria shown for: variants tagged reported or candidate

## HPO terms

| term | weight | term check |
|---|---|---|
| HP:0001250 | 1 | current |

## Top candidates

| rank | tier | gene | model | score | variants | disease | rank ACMG class | curator tag |
|---|---|---|---|---|---|---|---|---|
| 1 | most\_likely | GENEA | denovo | 13.0905 | chr1:1000:A:G | Disease one | VUS | reported |
| 2 | most\_likely | GENEB | recessive | 10.9265 | chr1:2000:C:T | - | VUS | - |
| 3 | most\_likely | GENEA | recessive | 4.6025 | chr1:2000:C:T | Disease one | VUS | - |
| 4 | most\_likely | GENEC | comphet | 1.9041 | chr1:6000:G:C, chr1:7000:C:G | Disease five | VUS | - |
| 5 | most\_likely | GENEA | dominant | -4.2545 | chr1:3000:G:A | Disease one | VUS | - |
| 6 | most\_likely | GENEC | dominant | -8.3341 | chr1:6000:G:C | Disease five | VUS | - |
| 7 | most\_likely | GENEC | dominant | -8.3341 | chr1:7000:C:G | Disease five | VUS | - |

## Criteria: chr1:1000:A:G (tag reported; engine 1 points, VUS; after curator overrides 0 points, VUS)

| code | strength | status | points | evidence source and release |
|---|---|---|---|---|
| BA1 | - | not met | 0 | gnomad\_af v4.1 |
| BS1 | - | not met | 0 | gnomad\_af v4.1 |
| PM2 | - | not met | 0 | curator override (classification log) |
| BS2 | - | not evaluable | 0 | gnomad\_af v4.1 |
| PP3 | - | not evaluable | 0 | predictor\_scores not loaded |
| BP4 | - | not evaluable | 0 | predictor\_scores not loaded |
| PP5 | - | not evaluable | 0 | clinvar\_variants 2026-12-07 |
| BP6 | - | not evaluable | 0 | clinvar\_variants 2026-12-07 |
| PS2 | - | not evaluable | 0 | genotypes ingest g1 (<date>) |
| PM6 | - | not evaluable | 0 | genotypes ingest g1 (<date>) |
| PM3 | - | not met | 0 | genotypes ingest g1 (<date>); clinvar\_variants 2026-12-07 |
| PP1 | - | not met | 0 | annotation store or user input (see Releases) |
| BS4 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| PVS1 | - | not evaluable | 0 | consequences ingest g1 (<date>) |
| BP7 | - | not evaluable | 0 | consequences ingest g1 (<date>); predictor\_scores not loaded |
| PS1 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| PM5 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| PM4 | - | not met | 0 | consequences ingest g1 (<date>) |
| BP3 | - | not met | 0 | consequences ingest g1 (<date>) |
| PM1 | - | not evaluable | 0 | consequences ingest g1 (<date>) |
| PP2 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| BP1 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| PS3 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| BS3 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| PS4 | - | not evaluable | 0 | annotation store or user input (see Releases) |
| PP4 | - | not evaluable | 0 | annotation store or user input (see Releases) |

## Curator classifications

| variant | tag | class | overrides | points | ACMG class | of run | curator | at |
|---|---|---|---|---|---|---|---|---|
| chr1:1000:A:G | reported | LP | PM2=not\_met | 0 | VUS | 1 | ana | 2026-12-18T10:00:00Z |

## Classification log

| seq | at | curator | action | variant | tag | class | criteria | note | hash |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 2026-12-18T10:00:00Z | ana | tag | chr1:1000:A:G | reported | LP | PM2=not\_met | de novo \<confirmed\> | 2964a4dd5716 |

## Releases

| source | release | licence | loaded at |
|---|---|---|---|
| clingen\_dosage | - | CC0-1.0 | <loaded_at> |
| clinvar | 2026-12-07 | LicenseRef-NCBI-public-domain | <loaded_at> |
| disease\_ic | hpoa=oracle;orphanet\_phenotypes=-;hpo\_ontology=v2026-10-01 | LicenseRef-HPO-license | <loaded_at> |
| gencc | 2026-12-01 | CC0-1.0 | <loaded_at> |
| gencode\_genes | v45 | LicenseRef-EMBL-EBI-terms-of-use | <loaded_at> |
| gnomad | v4.1 | CC0-1.0 | <loaded_at> |
| gnomad\_constraint | v4.1.2 | LicenseRef-gnomAD-terms | <loaded_at> |
| gnomad\_coverage | v4.0 | CC0-1.0 | <loaded_at> |
| hpo | v2026-12-09 | LicenseRef-HPO-license | <loaded_at> |
| hpo\_genes\_to\_disease | v2026-12-09 | LicenseRef-HPO-license | <loaded_at> |
| hpo\_ontology | v2026-10-01 | LicenseRef-HPO-license | <loaded_at> |
| hpoa | oracle | LicenseRef-HPO-license | <loaded_at> |
| orphanet\_genes | 2026-11-01 | CC-BY-4.0 | <loaded_at> |

## Attribution

- This service/product is using the Human Phenotype Ontology (version v2026-10-01).
- AlphaMissense predictions (Cheng et al. 2023, Science 381:eadg7492), CC BY 4.0, not loaded.
- Orphanet: Orphadata Science (products 4 and 6), CC BY 4.0, www.orphadata.com.
- This service/product is using the Human Phenotype Ontology (version v2026-12-09).
- GenCC (thegencc.org) and its contributing sources, 2026-12-01.
- Clinical Genome Resource (www.clinicalgenome.org): clingen\_dosage unversioned (loaded <date>).
- This tool includes data from the gnomAD v4.0, v4.1, v4.1.2 releases.
- ClinVar (NCBI), release 2026-12-07.
- GENCODE gene annotation, v45.

**RESEARCH PREVIEW, NOT FOR CLINICAL USE. A ranked list of candidates from stored data and public literature weights; it is not a diagnosis and not a variant classification.**
