# Annotation sources and licences

The annotation store (`annotations/annotations.duckdb`, or the file named by
`VCFCLICK_ANNOTATIONS_DB`) holds reference data that each user loads. vcfclick
ships none of it. Every loader writes one row to the `annotation_sources`
table; `vcfclick annotations sources` lists them ([CLI.md](CLI.md#annotations-sources)).

## What a row records

| Column | Type | Meaning |
|---|---|---|
| `source` | VARCHAR, key | The loader: `clinvar`, `gnomad`, `gnomad_coverage`, `gencode_genes`, `gencode_transcripts`, `hgnc_aliases`, `hpo`, `hpo_ontology`; for gene-disease, one per file: `hpoa`, `hpo_genes_to_disease`, `gencc`, `clingen_validity`, `orphanet_genes`, `orphanet_phenotypes`, `mondo_sssom`; `disease_ic` (derived, `annotations build-disease-ic`); `clingen_dosage`, `gnomad_constraint`; predictors: `alphamissense`, `revel`, `bayesdel`, `cadd`, `spliceai`; `repeats`, `domains`, `cspec`; fetched (no file): `pubtator3`, `litvar2` |
| `release` | VARCHAR | The source's release, read as the table below says. NULL when the file names none. |
| `license_spdx` | VARCHAR | An [SPDX](https://spdx.org/licenses/) id, or `LicenseRef-...` for a licence SPDX does not list |
| `redistribution` | VARCHAR | `allowed`, `attribution` or `no` (below) |
| `file_sha256` | VARCHAR | sha256 of the input file's bytes on disk (the compressed file when it is compressed) |
| `loaded_at` | TIMESTAMP | Load time, UTC |
| `loader_version` | VARCHAR | The vcfclick version that loaded it |

A reload replaces the source's row. `annotations load-gnomad` appends by
default and `--keep-existing` keeps earlier rows; in both cases the row
describes the file loaded last.

The sha256 costs a second read of the input file (about 1 GB/s). ClinVar and
gnomAD files are read by cyvcf2 in C, where a Python hash cannot see the
bytes, so every loader hashes the same way after parsing.

`redistribution` says whether the stored rows may be copied out of the user's
store:

- `allowed`: copy freely.
- `attribution`: copy only with the source's notice and citation.
- `no`: never copy; each user loads the source from its publisher.

The flags are conservative: a source that asks for attribution, even where its
licence does not require it, is `attribution`. No vcfclick command copies the
annotation store today: `db push` bundles hold only cohort tables (`variants`,
`genotypes`, `samples`, `ingestions`, `pedigree`, `missing_genotypes`,
`populations`, `consequences`).

## Sources

| Source (`source`) | Licence (`license_spdx`) | Redistribution | Release from | How to obtain |
|---|---|---|---|---|
| ClinVar (`clinvar`) | `LicenseRef-NCBI-public-domain` | `attribution` | `##fileDate` header | `annotations load-clinvar` downloads the weekly GRCh38 VCF, or `--vcf` a local copy |
| gnomAD (`gnomad`) | `CC0-1.0` | `attribution` | file name (`gnomad.genomes.v4.1...` is `v4.1`), else a header line naming it | `annotations load-gnomad <vcf>`, a sites VCF or a slice of one the user downloads |
| gnomAD coverage (`gnomad_coverage`) | `CC0-1.0` | `attribution` | file name (`gnomad.exomes.v4.0.coverage...` is `v4.0`) | `annotations load-coverage --file <tsv>`, a coverage summary the user downloads |
| GENCODE genes (`gencode_genes`) | `LicenseRef-EMBL-EBI-terms-of-use` | `attribution` | file name (`gencode.v47...` is `v47`) | `annotations load` downloads release 45 from EBI, or `--gff` a local GFF3 |
| GENCODE transcripts (`gencode_transcripts`) | `LicenseRef-EMBL-EBI-terms-of-use` | `attribution` | file name | `annotations load-transcripts`, the same GFF3 |
| HGNC (`hgnc_aliases`) | `CC0-1.0` | `attribution` | a date in the file name (`hgnc_complete_set_2024-01-01.txt`), else NULL | `annotations load-hgnc <tsv>`, the complete set from genenames.org |
| HPO annotations (`hpo`) | `LicenseRef-HPO-license` | `no` | `vYYYY-MM-DD` in the file name, else the load date (as `hpo_meta`) | `annotations load-hpo phenotype_to_genes.txt` from an HPO GitHub release |
| HPO ontology (`hpo_ontology`) | `LicenseRef-HPO-license` | `no` | `data-version` header, else the file name's date, else the load date (as `hpo_ontology_meta`) | `annotations load-hpo-ontology hp.obo` from an HPO GitHub release |
| HPO disease annotations (`hpoa`) | `LicenseRef-HPO-license` | `no` | `#version:` header (`v2026-12-09`), else the file name's date, else the load date | `annotations load-gene-disease --source hpoa --file phenotype.hpoa --file genes_to_disease.txt` from an HPO GitHub release |
| HPO genes to disease (`hpo_genes_to_disease`) | `LicenseRef-HPO-license` | `no` | the `phenotype.hpoa` loaded with it | the same command |
| GenCC (`gencc`) | `CC0-1.0` | `attribution` | a date in the file name, else the load date | `annotations load-gene-disease --source gencc` downloads the submissions export, or `--file` |
| ClinGen gene validity (`clingen_validity`) | `CC0-1.0` | `attribution` | `FILE CREATED:` line | `annotations load-gene-disease --source clingen` downloads the CSV, or `--file` |
| Orphadata genes (`orphanet_genes`) | `CC-BY-4.0` | `attribution` | the JDBOR `date` attribute | `annotations load-gene-disease --source orphanet` downloads `en_product6.xml`, or `--file` |
| Orphadata HPO frequencies (`orphanet_phenotypes`) | `CC-BY-4.0` | `attribution` | the JDBOR `date` attribute | the same command, `en_product4.xml` |
| MONDO mappings (`mondo_sssom`) | `CC-BY-4.0` | `attribution` | a date in the file name, else the load date | `annotations load-mondo-xref` downloads `mondo.sssom.tsv`, or `--file` |
| Disease IC (`disease_ic`) | `LicenseRef-HPO-license` | `no` | the releases of its inputs, `hpoa=...;orphanet_phenotypes=...;hpo_ontology=...`; `file_sha256` hashes their releases, file hashes and load times, so any reload makes it stale | `annotations build-disease-ic`, derived in the store from `hpoa`, `orphanet_phenotypes` and `hpo_ontology`; nothing is fetched |
| ClinGen dosage sensitivity (`clingen_dosage`) | `CC0-1.0` | `attribution` | the date line of the file (`#14 Dec,2026` is `2026-12-14`), else NULL | `annotations load-dosage` downloads the GRCh38 gene list from the ClinGen FTP site, or `--file` a local copy |
| gnomAD gene constraint (`gnomad_constraint`) | `LicenseRef-gnomAD-terms` | `attribution` | file name (`gnomad.v4.1.2.constraint_metrics...` is `v4.1.2`), else NULL | `annotations load-constraint --file <tsv>`, the constraint metrics TSV from the gnomAD downloads page; nothing is fetched |
| AlphaMissense (`alphamissense`) | `CC-BY-4.0` | `attribution` | `Zenodo 10813168` when the sha256 is the pinned one, else NULL or `--release` | `annotations load-predictor --source alphamissense` downloads the hg38 TSV from Zenodo 10813168 and checks its sha256, or `--file` |
| REVEL (`revel`) | `LicenseRef-REVEL-non-commercial` | `no` | file name (`revel-v1.3...` is `v1.3`) | `annotations load-predictor --source revel --file <zip or csv>`, your own download |
| BayesDel (`bayesdel`) | `LicenseRef-BayesDel-unverified-non-commercial` | `no` | a dbNSFP version or a `BayesDel_YYMMDD` date in the file name | `annotations load-predictor --source bayesdel --file <tsv>` |
| CADD (`cadd`) | `LicenseRef-CADD-non-commercial` | `no` | the `## CADD GRCh38-v1.7` header line | `annotations load-predictor --source cadd --file <tsv.gz>` |
| SpliceAI (`spliceai`) | `LicenseRef-SpliceAI-academic-non-commercial` | `no` | `SpliceAIv1.3` in the header | `annotations load-predictor --source spliceai --file <vcf.gz>` |
| Repeat mask (`repeats`) | `LicenseRef-UCSC-research-use` for a UCSC `simpleRepeat` or `rmsk` table, `LicenseRef-user-supplied` for a BED | `no` | NULL | `annotations load-repeats --file <file>`, your own copy; nothing is fetched |
| Domain BED (`domains`) | `LicenseRef-user-supplied` | `no` | NULL | `annotations load-domains --file <bed>`, your own file |
| ClinGen CSpec (`cspec`) | `CC0-1.0` | `attribution` | the snapshot's access date | `annotations load-cspec` fetches the Released specifications from cspec.genome.network, or `--dir` a saved snapshot |
| NCBI PubTator3 (`pubtator3`) | `LicenseRef-NCBI-public-domain` | `attribution` | the UTC date of the last fetch; `file_sha256` is NULL | `annotations fetch-literature --genes`: PMIDs, titles, years and journals per gene symbol, no abstracts ([LITERATURE.md](LITERATURE.md)) |
| NCBI LitVar2 (`litvar2`) | `LicenseRef-NCBI-public-domain` | `attribution` | the UTC date of the last fetch; `file_sha256` is NULL | `annotations fetch-literature --variants`: PMIDs per rsID or HGVS, titles from PubTator3 ([LITERATURE.md](LITERATURE.md)) |

### ClinVar

NCBI's policy page: "NCBI itself places no restrictions on the use or
distribution of the data contained therein." The same page warns that
submitters may claim rights in some records, which NCBI cannot assess. No SPDX
id covers this policy, hence `LicenseRef-NCBI-public-domain`. The flag is
`attribution`: cite ClinVar and its release date.

Columns read beyond significance, review status, id and condition:

- `stars`: 0 to 4 from `CLNREVSTAT`, as ClinVar's review-status page assigns
  them: `practice_guideline` 4, `reviewed_by_expert_panel` 3,
  `criteria_provided,_multiple_submitters,_no_conflicts` 2,
  `criteria_provided,_conflicting_classifications` and
  `criteria_provided,_single_submitter` 1, the `no_assertion...` and
  `no_classification...` statuses 0. A record with no `CLNREVSTAT` (a
  somatic-only record) or an unlisted status stores NULL.
- `conflict`: true when `CLNSIG` or `CLNREVSTAT` says conflicting.
- `mc`: `INFO/MC` as given (`SO:0001583|missense_variant,...`).
- `n_submitters`, `last_evaluated`: from `variant_summary.txt`
  (`--summary`, in <https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/>),
  the GRCh38 rows joined on `VariationID` (the VCF `ID`). The VCF carries
  neither, so both are NULL without `--summary`. A VariationID with several
  GRCh38 rows takes the largest count and the latest date. `load-clinvar
  --summary` without `--vcf` downloads the current weekly VCF, which can be
  newer than the summary file given; the load warns when fewer rows match
  than were loaded.
- `codon_key`: `<transcript_id>:<codon>` for an SNV inside the CDS of exactly
  one MANE Select transcript in the store (`annotations load-transcripts`
  before `load-clinvar`). The codon is counted from the CDS start in
  transcription order: CDS length before the segment, plus the offset in it
  (from the segment's 3' end on the minus strand), divided by 3. A transcript
  is used only when every segment's GFF3 phase agrees with that count, so a
  CDS with an incomplete 5' end gives no key. Indels, MNVs, SNVs outside every
  MANE Select CDS and SNVs inside two (overlapping genes) get NULL. The key
  does not say the change is missense; `mc` does. A codon is the same codon
  for two alleles exactly when their keys are equal, which is what a
  same-codon comparison needs; amino-acid identity (the M1 consequence step)
  is not checked here.

- Policy: <https://www.ncbi.nlm.nih.gov/home/about/policies/> (section "Molecular Data Usage")
- Download: <https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/>

### gnomAD

The gnomAD terms: "The primary data from the gnomAD exomes and genomes are
available free of restrictions under the Creative Commons Zero Public Domain
Dedication", with a request to acknowledge the gnomAD project. The store keeps
only primary data (`AF` and the group-max AF). The flag is `attribution`
because gnomAD asks for it. Prediction scores that some gnomAD VCFs carry in
INFO (SpliceAI, CADD, REVEL, Pangolin) keep their own non-commercial terms;
the loader does not read them.

The loader reads INFO through an explicit allowlist (`INFO_ALLOWLIST` in
`annotations/loaders/gnomad.py`); `tests/test_gnomad_allowlist.py` pins the
set and fails when a stored column is fed by any other key, or when a
record's restricted scores reach the store.

| Column | INFO key | Meaning |
|---|---|---|
| `af` | `AF` | allele frequency |
| `af_grpmax` | `AF_grpmax` (v4), `AF_popmax` (v2.1.1, v3) | highest genetic-ancestry-group AF |
| `ac` | `AC` | allele count |
| `an` | `AN` | alleles called at the site |
| `nhomalt` | `nhomalt` | homozygous individuals |
| `faf95_grpmax` | `fafmax_faf95_max` (v4 exomes and genomes) | highest group filtering AF, Poisson 95% CI; NULL before v4 |
| `filters` | FILTER | `PASS`, or the labels joined by `;` (`AC0`, `AS_VQSR`, `InbreedingCoeff`) |
| `dataset` | none | `exomes` or `genomes`, from the file name or `--dataset` |

A multi-allelic record is split: each ALT takes its own value of a Number=A
key and shares `AN` and FILTER.

The exomes and the genomes load into the same table, one row per allele.
When the second dataset loaded holds an allele the first stored, one row is
kept whole. A row whose `filters` is `PASS` beats a row that fails a gnomAD
filter (`AS_VQSR`, `AC0`, `InbreedingCoeff`), whatever the AF; a `.` FILTER
(NULL) ranks with `PASS`. Between two rows of the same filter status the
higher AF wins. The kept row's `ac`, `an`, `nhomalt`,
`faf95_grpmax` and `filters` all come from the dataset `dataset` names. The
other dataset's values are dropped, not summed, so `ac` and `an` are never
a mix of the two cohorts. An AF tie goes to the larger `an`, then to the
stored row. A NULL AF loses. Outside a full tie (same filter status, AF and
`an`) the kept row does not depend on load order. A reload of the same dataset replaces its rows, so
reloading one dataset after the merge cannot bring back an allele's row from
the other dataset that it now beats; reload both (`--replace`, then each
dataset) to rebuild the merge exactly.

One consequence of choosing a whole row: `popmax` (what `db trio
--gnomad-max-af` reads) is the winning row's `af_grpmax`, which can be lower
than the other dataset's `af_grpmax`. A PASS row with a low AF beats a
failing row with a high AF, so a rarity filter reads the PASS frequency.
`filters` says which row was kept.

### gnomAD coverage

The licence is inferred: the coverage summaries are gnomAD primary data, so
the terms page's CC0 clause for "the primary data from the gnomAD exomes and
genomes" covers them. The page names no exception for them, the files carry
no third-party scores, and the README in the coverage Hail table only names
the Hail version. The bucket holds
`release/4.0/coverage/exomes/gnomad.exomes.v4.0.coverage.summary.tsv.bgz`
(4.1 GB) and `release/3.0.1/coverage/genomes/gnomad.genomes.r3.0.1.coverage.summary.tsv.bgz`
(81 GB). On 2026-12-14 the bucket listed no `release/4.1/coverage/` and no
`release/4.0/coverage/genomes/`. Neither file has a tabix index. v2.1
files in a `chrom`/`pos`/`median` layout, which the loader also reads.

`annotations load-coverage` stores fixed bins of `--bin-size` bases (100 by
default) in `gnomad_coverage(chrom, start_pos, end_pos, dataset, n_sites,
median_depth, mean_depth, over_20)`. `median_depth` is the lowest per-base
`median_approx` (or `median`) in the bin and `over_20` the lowest share of
samples above 20x, so a bin reads `median_depth >= 20` only when every base
the file lists in it does. `n_sites` counts those bases; a base the file
does not list counts as unknown, not as zero. 100-base bins hold about 31
million rows for the genome-wide genomes file. `annotations.db.coverage_at`
returns the bins holding a position, one per dataset.

- Terms: <https://gnomad.broadinstitute.org/policies>, source text in
  <https://github.com/broadinstitute/gnomad-browser/blob/main/browser/about/policies/terms.md>
- Download: <https://gnomad.broadinstitute.org/downloads>

### GENCODE

The GENCODE data page says "All the GENCODE project data is open access"; its
"Terms of use" link is the EMBL-EBI terms, under which EMBL-EBI "places no
additional restrictions on the use or redistribution of the data" and
"expects attribution". The flag is `attribution`.

- Data access: <https://www.gencodegenes.org/pages/data_access.html>
- Terms: <https://www.ebi.ac.uk/about/terms-of-use/>

### HGNC

HGNC data are under the Creative Commons CC0 licence: "any form of reuse of
the content is permitted". HGNC recommends citing genenames.org and its RRID
(SCR_002827). The flag is `attribution` because HGNC asks for it.

- Licence: <https://www.genenames.org/about/license/>
- Download: <https://www.genenames.org/download/archive/>

### Human Phenotype Ontology

The HPO licence lets anyone use the files on three conditions: acknowledge and
cite the HPO Consortium, display the version of any HPO file shown publicly,
and do not alter the content or the logical relationships of the files. A
service or product must state "This service/product is using the Human
Phenotype Ontology (version information)". The licence names no Creative
Commons licence and says nothing about redistribution. The stored tables are
altered (the disease column is dropped, rows are deduplicated, obsolete terms
are skipped), so the flag is `no`: each user loads the files from an HPO
release.

- Licence: <https://human-phenotype-ontology.github.io/license.html>. The
  repository's [LICENSE.md](https://github.com/obophenotype/human-phenotype-ontology/blob/master/LICENSE.md)
  links to `https://hpo.jax.org/app/license`, which returned 404 on
  2026-12-12.
- Download: <https://github.com/obophenotype/human-phenotype-ontology/releases>

## Gene-disease sources

`annotations load-gene-disease` and `annotations load-mondo-xref`
([CLI.md](CLI.md#annotations-load-gene-disease)). Pages read on 2026-12-14.
A source under CC0 or CC BY is downloaded when no `--file` is given; the HPO
files are never downloaded.

### HPO disease annotations

`phenotype.hpoa` and `genes_to_disease.txt` are HPO release files under the
HPO licence above ([Human Phenotype Ontology](#human-phenotype-ontology)):
credit, version display, no alteration, nothing said about redistribution. The
loader alters them (inheritance rows become a mode column, one row per mode),
so both rows are `no` and the user supplies the files. 8,495 of the
`phenotype.hpoa` diseases are OMIM entries (its `#description` line), and
`genes_to_disease.txt` takes its OMIM rows from NCBI `mim2gene_medgen`;
`--exclude-omim-derived` drops every `OMIM:` disease row. In the 2026-12-09
release no row of a non-OMIM disease cites an `OMIM:` reference, so the
disease id catches every OMIM-sourced row. The test fixtures
use invented `OMIM:9000xx` ids and names, no OMIM row.

- Download: <https://github.com/obophenotype/human-phenotype-ontology/releases>

### GenCC

The GenCC terms: "The GenCC data are available free of restriction under a
CC0 1.0 Universal (CC0 1.0) Public Domain Dedication", and "The GenCC
requests that you give attribution to GenCC and the contributing sources
whenever possible and appropriate". The flag is `attribution`. Each
submitter's name is kept in `submitter`. A submission made against an OMIM
id (16,736 of 31,853 on 2026-12-14) is stored under GenCC's MONDO id and
MONDO title; the OMIM id and title GenCC also lists are not stored, and
`--exclude-omim-derived` keeps these rows.

- Terms: <https://thegencc.org/terms>
- Download: <https://search.thegencc.org/download/action/submissions-export-tsv>

### ClinGen gene-disease validity

The ClinGen terms of use: "All curated content published by ClinGen is
available free of restriction under a CC0 1.0 Universal (CC0 1.0) Public
Domain Dedication", and "ClinGen requests that you give attribution to
ClinGen and provide the date accessed whenever possible and appropriate".
The flag is `attribution`; the release is the CSV's `FILE CREATED` date.

The host's certificate chains to GlobalSign Root R46, which some trust stores
lack (the macOS `/private/etc/ssl/cert.pem` that a uv-managed Python reads,
on 2026-12-14): the download then fails with `CERTIFICATE_VERIFY_FAILED`.
Run it with `SSL_CERT_FILE="$(python -m certifi)"`, or download the CSV and
pass `--file`.

- Terms: <https://www.clinicalgenome.org/docs/terms-of-use/>
- Download: <https://search.clinicalgenome.org/kb/gene-validity/download>

### ClinGen Evidence Repository (benchmark only)

`benchmark-acmg truth` reads a user-fetched ERepo export; nothing is loaded
into the annotation store and no `annotation_sources` row is written. The
same ClinGen terms cover it: CC0 1.0, with attribution and the access date
requested (checked at clinicalgenome.org/about/terms-of-use on 2026-12-14).
`truth.json` records `license_spdx` `CC0-1.0`, the attribution line
"Clinical Genome Resource (www.clinicalgenome.org)", the file's sha256 and
the `--accessed` date. The committed test fixture
(`tests/fixtures/acmg`) is synthetic and holds no ERepo row.

- Terms: <https://clinicalgenome.org/about/terms-of-use/>
- Download: <https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed>

### Orphadata Science

The Orphanet scientific knowledge files page: "All files are available under
the Commons Attribution 4.0 International (CC BY 4.0) licence." Each file
also names it in an `<Availability><Licence>` element
(`<ShortIdentifier>CC-BY-4.0</ShortIdentifier>`), and the loader refuses a
file without it. Orphadata Products are a separate set under a Data Transfer
Agreement or Service Contract (Orphadata legal notice); none of them is read.
Product 6 is "Genes associated with rare diseases", product 4 "Clinical
signs and symptoms in rare diseases" (HPO frequencies).

- Licence: <https://sciences.orphadata.com/orphanet-scientific-knowledge-files/>
- Products and agreements: <https://www.orphadata.com/legal-notice/>
- Download: <https://www.orphadata.com/data/xml/en_product6.xml>,
  <https://www.orphadata.com/data/xml/en_product4.xml>

### MONDO

The MONDO repository's LICENSE is Creative Commons Attribution 4.0
International. The `mondo.sssom.tsv` header declares
`license: https://w3id.org/sssom/license/unspecified`; the repository licence
covers the release files, so the row is `CC-BY-4.0`, flag `attribution`.

- Licence: <https://github.com/monarch-initiative/mondo/blob/master/LICENSE>
- Download: <https://purl.obolibrary.org/obo/mondo/mappings/mondo.sssom.tsv>

## Dosage and constraint sources

### ClinGen dosage sensitivity

The ClinGen terms of use: "All curated content published by ClinGen is
available free of restriction under the CC0 1.0 Universal (CC0 1.0) Public
Domain Dedication", naming dosage sensitivity among that content. ClinGen
"requests that you give attribution to ClinGen and provide the date accessed",
so the flag is `attribution`. The release recorded is the file's date line,
which serves as the date accessed. Because the licence is CC0, `annotations
load-dosage` downloads the file itself.

- Terms: <https://clinicalgenome.org/docs/terms-of-use/> (read 2026-12-14)
- Download: <https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv>

Every gene row of the file is stored (1,546 on 2026-12-14). Scores keep
ClinGen's numbers, for haploinsufficiency (`hi_score`) and triplosensitivity
(`ts_score`) alike:

| Score | Meaning |
|---|---|
| 0 | No evidence available |
| 1 | Little evidence for dosage pathogenicity |
| 2 | Some evidence for dosage pathogenicity |
| 3 | Sufficient evidence for dosage pathogenicity |
| 30 | Gene associated with an autosomal recessive phenotype (a recessive disorder: one lost copy is not expected to cause disease) |
| 40 | Dosage sensitivity unlikely |
| NULL | Not yet evaluated, or a token outside this set |

A score of 30 or 40 is a category, not a stronger 3: a query for
haploinsufficient genes is `hi_score = 3`, never `hi_score >= 3`. The file's
own token stays in `hi_score_text` / `ts_score_text` (on 2026-12-14 one gene,
VCAN, has TS `-1` with no description, stored as NULL). `ncbi_gene_id` is the
file's `Gene ID`, an NCBI Gene id; the file carries no HGNC id.

### gnomAD gene constraint

The gnomAD terms put "the primary data from the gnomAD exomes and genomes"
under CC0. Constraint metrics are derived from those data, and the terms name
no licence for derived files; their general sentence is "All data here are
released openly and publicly for the benefit of the wider biomedical
community. You can freely download and search the data". The AWS Open Data
registry lists gnomAD as "MIT; terms of use", where MIT is the licence of the
gnomad_methods code. No SPDX id covers this, hence `LicenseRef-gnomAD-terms`.
The flag is `attribution` because gnomAD asks tools to state "This tool
includes data from the gnomAD v4.1 release". Until gnomAD states a licence for
constraint data, `annotations load-constraint` fetches nothing and reads the
TSV from `--file`.

- Terms: <https://gnomad.broadinstitute.org/policies>, source text in
  <https://github.com/broadinstitute/gnomad-browser/blob/main/browser/about/policies/terms.md>
  (read 2026-12-14)
- Registry: <https://registry.opendata.aws/broad-gnomad/>
- Download: <https://gnomad.broadinstitute.org/downloads#v4-constraint>
  (default: v4.1.2, `gnomad.v4.1.2.constraint_metrics.tsv.bgz`, which adds
  chrX and chrY; the older v4.1 file
  `release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv` also loads)

The file has one row per transcript. The table has one row per Ensembl gene:

1. RefSeq rows (`gene_id` an NCBI Gene id) are skipped: 110,556 of 211,523
   rows in v4.1, 115,252 of 221,898 in v4.1.2. They repeat the genes on
   another annotation and carry their own `mane_select` flags.
2. The gene's MANE Select transcript is used; a gene without one uses its
   canonical transcript (`mane_select` false). gnomAD ranks LOEUF over the
   same choice (README of `lof.oe_ci.upper_rank`).
3. A gene with neither is dropped: 5 genes in each release.

v4.1 gives 18,623 genes (17,481 MANE Select, 1,142 canonical), chr1 to chr22
only. v4.1.2 gives 20,076 (18,411 MANE Select, 1,665 canonical) and adds chrX
and chrY. A gene with no row was not assessed; that is not "unconstrained".
`gene_symbol` is NULL where the file says `NA` (508 genes in v4.1, 560 in
v4.1.2), and a few symbols (MATR3, TBCE, ...) name two Ensembl genes. `loeuf`
is `lof.oe_ci.upper`, `pli` is `lof.pLI` (high-confidence pLoF), `mis_z` is
`mis.z_score`; `NA` values are NULL.

## ClinGen SVI BA1 exception list

Table `acmg_ba1_exceptions`: the nine variants of Ghosh R, et al. Hum Mutat
2018;39:1525-1530 (doi:10.1002/humu.23642), Table 1, which the ClinGen SVI
page posts as "BA1 Exception List" (2018-07-30). Nine alleles with their
gene, HGVS, ClinVar variation ID and ClinGen allele ID: facts cited from
the paper, shipped in `annotations/acmg_ba1.py` and written by every writer
connection to the store. No loader and no `annotation_sources` row. See
[ACMG.md](ACMG.md#ba1-exception-list).

## ClinGen CSpec

Tables `cspec_specs` and `cspec_rules`: the Released ClinGen Variant Curation
Expert Panel specifications of the CSpec registry
(https://cspec.genome.network/cspec/, JSON API `/cspec/api/svis` and
`/cspec/SequenceVariantInterpretation/id/GNxxx`). ClinGen curated content
is CC0 1.0 (clinicalgenome.org/docs/terms-of-use); attribution requested,
"Clinical Genome Resource, www.clinicalgenome.org", with the access date.
The hand-read thresholds ship in `annotations/cspec_curated.json` (CC0 1.0
too), each entry with its specification, version, quote and registry URL.
See [ACMG.md](ACMG.md#clingen-vcep-specifications-cspec).

## Rank benchmark inputs

`vcfclick benchmark-rank` ([BENCHMARK.md](BENCHMARK.md#rank-benchmark))
reads these files. None is loaded through an `annotation_sources` loader
except the HPO and HGNC files above. Only the chr22 smoke fixture
(`tests/fixtures/rank/`) is committed.

| Input | Licence | Redistribution | Release | Committed | How to obtain |
|---|---|---|---|---|---|
| Phenopacket Store | `BSD-3-Clause` (Copyright (c) 2022, Monarch Initiative) | `attribution` | 0.1.27 (`all_phenopackets.zip`, sha256 `d0c70005…edf205a`) | `cases_chr22.jsonl`, `phenotype_to_genes.txt`, `hp_flat.obo` (derived; licence in `LICENSE-phenopacket-store.txt`) | https://github.com/monarch-initiative/phenopacket-store/releases |
| 1000 Genomes high-coverage phased panel and pedigree | `LicenseRef-IGSR-terms` (IGSR data reuse statement; EMBL-EBI terms of use) | `no` (each user fetches it) | `20220422_3202_phased_SNV_INDEL_SV`; `20130606_g1k_3202_samples_ped_population.txt` | nothing; the smoke background is synthetic | `scripts/fetch_1kgp_exome_background.sh` from https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/ |
| GENCODE gene lines | `LicenseRef-EMBL-EBI-terms-of-use` | `attribution` | v45 | `genes_chr22.gff3` (chr22 gene lines, four attributes; attribution in the fixture README) | https://www.gencodegenes.org |
| Exomiser (optional) | `AGPL-3.0` (its data carry CADD and REVEL terms) | `no` | 14 | nothing | the user installs it and passes `--exomiser-jar` |

IGSR states no single licence: rights vary by data subset, and use should
cite the 1000 Genomes Project and the IGSR paper (Nucleic Acids Research
48, D941). The flag is `no` because vcfclick never copies the panel.

## Older stores

A store made before `annotation_sources` existed has no rows until a source is
loaded again. It opens without error: a loader's `get_connection` creates the
table and adds any declared column an existing table lacks (`ALTER TABLE ...
ADD COLUMN`, existing rows NULL); a read-only lookup (`read_connection`) sees a
missing table as an empty temporary table and a missing column as NULL,
through a temporary view on that connection, and never writes the file.

### UCSC repeat tables and the domain BED

`annotations load-repeats` reads your own UCSC `simpleRepeat` or `rmsk`
table. The two UCSC pages disagree. The hg38 `database/README.txt` says
"All the files and tables in this directory are freely usable for any
purpose". The Genome Browser conditions page
(genome.ucsc.edu/conditions.html) says "Data on the Genome Browser is meant
for research purposes only" and that some tracks carry their own
restrictions. vcfclick follows the narrower page: nothing is downloaded,
the source is recorded as `LicenseRef-UCSC-research-use` with
redistribution `no`, and a BED is recorded as `LicenseRef-user-supplied`.
The domain BED of `annotations load-domains` is your own file, recorded the
same way.

### Predictor scores

Read on 2026-12-14. AlphaMissense: [Zenodo 10813168](https://zenodo.org/records/10813168)
and the [AlphaMissense README](https://github.com/google-deepmind/alphamissense)
license the predictions CC BY 4.0 (code Apache 2.0). The hg38 TSV's own header
still says CC BY-NC-SA 4.0, from the first release; its bytes match the md5 the
CC BY 4.0 record lists. REVEL: the REVEL site says non-commercial, the
[Zenodo 7072866](https://zenodo.org/records/7072866) copy says ODbL 1.0;
treated as non-commercial. BayesDel: no licence found; treated as
non-commercial. CADD: free for non-commercial use, a licence for commercial
use. SpliceAI precomputed scores: academic and not-for-profit use (Illumina),
models CC BY-NC 4.0. See [PREDICTORS.md](PREDICTORS.md).
