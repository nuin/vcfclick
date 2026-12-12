# Annotation sources and licences

The annotation store (`annotations/annotations.duckdb`, or the file named by
`VCFCLICK_ANNOTATIONS_DB`) holds reference data that each user loads. vcfclick
ships none of it. Every loader writes one row to the `annotation_sources`
table; `vcfclick annotations sources` lists them ([CLI.md](CLI.md#annotations-sources)).

## What a row records

| Column | Type | Meaning |
|---|---|---|
| `source` | VARCHAR, key | The loader: `clinvar`, `gnomad`, `gencode_genes`, `gencode_transcripts`, `hgnc_aliases`, `hpo`, `hpo_ontology` |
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
| GENCODE genes (`gencode_genes`) | `LicenseRef-EMBL-EBI-terms-of-use` | `attribution` | file name (`gencode.v47...` is `v47`) | `annotations load` downloads release 45 from EBI, or `--gff` a local GFF3 |
| GENCODE transcripts (`gencode_transcripts`) | `LicenseRef-EMBL-EBI-terms-of-use` | `attribution` | file name | `annotations load-transcripts`, the same GFF3 |
| HGNC (`hgnc_aliases`) | `CC0-1.0` | `attribution` | a date in the file name (`hgnc_complete_set_2024-01-01.txt`), else NULL | `annotations load-hgnc <tsv>`, the complete set from genenames.org |
| HPO annotations (`hpo`) | `LicenseRef-HPO-license` | `no` | `vYYYY-MM-DD` in the file name, else the load date (as `hpo_meta`) | `annotations load-hpo phenotype_to_genes.txt` from an HPO GitHub release |
| HPO ontology (`hpo_ontology`) | `LicenseRef-HPO-license` | `no` | `data-version` header, else the file name's date, else the load date (as `hpo_ontology_meta`) | `annotations load-hpo-ontology hp.obo` from an HPO GitHub release |

### ClinVar

NCBI's policy page: "NCBI itself places no restrictions on the use or
distribution of the data contained therein." The same page warns that
submitters may claim rights in some records, which NCBI cannot assess. No SPDX
id covers this policy, hence `LicenseRef-NCBI-public-domain`. The flag is
`attribution`: cite ClinVar and its release date.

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

## Older stores

A store made before `annotation_sources` existed has no rows until a source is
loaded again. It opens without error: a loader's `get_connection` creates the
table and adds any declared column an existing table lacks (`ALTER TABLE ...
ADD COLUMN`, existing rows NULL); a read-only lookup (`read_connection`) sees a
missing table as an empty temporary table and a missing column as NULL,
through a temporary view on that connection, and never writes the file.
