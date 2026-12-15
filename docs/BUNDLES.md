# Bundles: `db push` and `db pull`

`db push NAME OUT.tar.gz` exports every table of a database to Parquet
and packs the files into one tar.gz. `db pull NAME SOURCE` restores it
from a local file or an HTTPS URL. Both commands are listed in
[CLI.md](CLI.md#db-push).

## Restricted predictor keys

A VCF annotated before ingest can carry predictor scores in INFO
(dbNSFP through SnpSift, the REVEL or SpliceAI files, gnomAD's embedded
copies, VEP plugins). Keys without a typed column land in
`variants.info_extra`. Several of these sources forbid redistribution or
commercial use, so by default `db push` keeps only the keys declared
open and removes every other key from the bundle. The database on disk
is not changed: the removal runs on the exported copy of
`variants.parquet` in a temporary directory.

### Open keys

`ingest/routing.py` `OPEN_INFO` lists the keys a bundle keeps, by exact
name:

- VCF reserved keys and the typed INFO routing (`AC`, `AF`, `DP`, ...).
- Caller site annotations from GATK, bcftools, freebayes and vt
  (`VQSLOD`, `culprit`, `AS_*` names, `DP4`, `MQ0F`, `TYPE`, ...).
- `BCSQ` (bcftools csq), and SnpEff `LOF` and `NMD`.
- ClinVar VCF keys (public domain): `CLNSIG`, `CLNREVSTAT`, `CLNDN`,
  `GENEINFO`, `MC`, ...
- AlphaMissense (CC BY 4.0): `AlphaMissense`, `am_pathogenicity`,
  `am_class`.
- gnomAD frequency fields (CC0) under the prefixes `gnomad`, `gnomAD`,
  `gnomADe`, `gnomADg`, `gnomad_exomes` and `gnomad_genomes`: `AF`,
  `AC`, `AN`, `nhomalt`, `faf95_grpmax`, `AF_grpmax`, per-population
  `AF_nfe` and the like. gnomAD's embedded predictor fields are not
  listed.

Open names match exactly, so `gnomad_AF` is kept and `gnomad_cadd_phred`
is not. A test fails if an open name contains a restricted family token.

### Removed keys

Every other key is removed. The push report names the source and licence
of a removed key from its name:

| Family | Licence id printed | A key belongs when a name token starts with |
|---|---|---|
| REVEL | LicenseRef-REVEL-noncommercial | `revel` |
| CADD | LicenseRef-CADD-noncommercial | `cadd` |
| SpliceAI | LicenseRef-SpliceAI-noncommercial | `spliceai` |
| BayesDel | LicenseRef-BayesDel-unverified | `bayesdel` |
| Pangolin | LicenseRef-Pangolin-noncommercial | `pangolin` |
| dbNSFP | CC-BY-NC-ND-4.0 | `dbnsfp` |
| undeclared | not declared open | (any other key that is not open) |

- Tokens are the lower-cased name split on `_`, `.` and `-`. So
  `dbNSFP_REVEL_score`, `REVEL`, `gnomad_revel_max`, `CADD_PHRED`,
  `cadd_phred`, `SpliceAI`, `spliceai_ds_max` and `pangolin_largest_ds`
  are reported under their family. The first family in the table wins.
- Every `dbNSFP_*` key goes, its `AlphaMissense_score` copy included:
  dbNSFP academic releases are CC BY-NC-ND 4.0 as a compilation.
- A key no family names, such as `PrimateAI_score`, `MPC_score`,
  `FATHMM_score`, a bare `SIFT_score` or an unknown caller tag, is
  removed and reported as `undeclared`. To keep such a key, add its
  exact name to `OPEN_INFO` once its licence allows redistribution.
- The rules live in `ingest/routing.py` (`OPEN_INFO`, `OPEN_SUBFIELDS`,
  `RESTRICTED_INFO_FAMILIES`, `info_key_family`).

### Raw CSQ and ANN strings

`info_extra` also keeps the raw VEP `CSQ` string, a SnpEff or
VEP-written `ANN` string, and any other INFO key whose header declares a
`Format: a|b|...` layout (VEP's `--vcf_info_field vep`, for example).
Subfield names come from the VCF header, which the database does not
store, so `db push` reads the header of each ingest's source VCF
(`ingestions.vcf_path`). Each ingest uses its own layout.

- A readable layout: subfields in `OPEN_SUBFIELDS` (VEP core output,
  its 1000 Genomes and gnomAD frequencies, `CLIN_SIG`, `am_class`,
  `am_pathogenicity`, the SnpEff `ANN` fields) are kept. Every other
  subfield is blanked: VEP plugin fields such as `REVEL`, `CADD_PHRED`,
  `SpliceAI_pred_DS_AG`, `BayesDel_addAF_score`, `MPC_score`, and VEP's
  `SIFT` and `PolyPhen`. The `|` positions stay, so the string still
  parses with the original layout.
- No readable source VCF, or an entry whose field count differs from the
  layout: the whole raw string is removed. The `consequences` table
  keeps the parsed columns (gene, transcript, HGVS, impact), none of
  them restricted.
- A NULL or empty raw string carries no value and is kept.
- `BCSQ` (bcftools csq) has a fixed layout without score fields and is
  kept whole.

### The printed list

Every push prints one line per family found, with its licence, the
number of distinct keys (a CSQ subfield counts as `CSQ:<name>`), the
number of values and the key names:

```
restricted annotations stripped: 16 keys, 64 values (pass --include-restricted-annotations to keep them)
  BayesDel   LicenseRef-BayesDel-unverified         2 keys          8 values  CSQ:BayesDel_addAF_score, dbNSFP_BayesDel_noAF_score
  CADD       LicenseRef-CADD-noncommercial          4 keys         16 values  CSQ:CADD_PHRED, dbNSFP_CADD_phred, dbNSFP_CADD_raw, gnomad_cadd_phred
  ...
open info_extra keys kept: 3  CLNSIG, CSQ, gnomad_AF
```

An `undeclared` line names each removed key that no family claims. A raw
string removed whole is counted on a `layout unknown` line. The last
line names the open keys the bundle keeps.

A database without such keys prints
`restricted annotations: none found (0 keys stripped)`.

### Keeping them

`--include-restricted-annotations` writes `info_extra` unchanged, open
or not, and
prints the same list with `kept`. Use it only for a bundle that stays
inside the licence terms of each source, for example a copy for your
own machine.

### Not covered

- `db dump` and `db export` write local files and are not filtered.
- `format_extra` (per-sample FORMAT overflow) is not filtered.

A stripped bundle pulls like any other: `db pull` reads whatever keys
`info_extra` holds.
