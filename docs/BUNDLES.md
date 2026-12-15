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
commercial use, so `db push` removes them from the bundle by default.
The database on disk is not changed: the removal runs on the exported
copy of `variants.parquet` in a temporary directory.

| Family | Licence id printed | A key belongs when a name token starts with |
|---|---|---|
| REVEL | LicenseRef-REVEL-noncommercial | `revel` |
| CADD | LicenseRef-CADD-noncommercial | `cadd` |
| SpliceAI | LicenseRef-SpliceAI-noncommercial | `spliceai` |
| BayesDel | LicenseRef-BayesDel-unverified | `bayesdel` |
| Pangolin | LicenseRef-Pangolin-noncommercial | `pangolin` |
| dbNSFP | CC-BY-NC-ND-4.0 | `dbnsfp` |

- Tokens are the lower-cased name split on `_`, `.` and `-`. So
  `dbNSFP_REVEL_score`, `REVEL`, `gnomad_revel_max`, `CADD_PHRED`,
  `cadd_phred`, `SpliceAI`, `spliceai_ds_max` and `pangolin_largest_ds`
  are all removed. The first family in the table wins.
- Every `dbNSFP_*` key goes, its `AlphaMissense_score` copy included:
  dbNSFP academic releases are CC BY-NC-ND 4.0 as a compilation.
- Keys named in `ingest/routing.py` `UNRESTRICTED_INFO` are kept even
  when a token matches. Keys that no family names (`gnomad_AF`, `CLNSIG`,
  `VQSLOD`) are kept and counted on the "other info_extra keys" line.
- The rules live in `ingest/routing.py` (`RESTRICTED_INFO_FAMILIES`,
  `restricted_family`).

### Raw CSQ and ANN strings

`info_extra` also keeps the raw VEP `CSQ` (or VEP-written `ANN`) string.
Its subfield names come from the VCF header, which the database does not
store, so `db push` reads the header of each ingest's source VCF
(`ingestions.vcf_path`).

- A readable layout: subfields the rules above restrict (VEP plugin
  fields such as `REVEL`, `CADD_PHRED`, `SpliceAI_pred_DS_AG`,
  `BayesDel_addAF_score`) are blanked. The `|` positions stay, so the
  string still parses with the original layout.
- No readable source VCF, or an entry whose field count differs from the
  layout: the whole raw string is removed. The `consequences` table
  keeps the parsed columns (gene, transcript, HGVS, impact), none of
  them restricted.
- `BCSQ` (bcftools csq) has a fixed layout without score fields and is
  kept. SnpEff `ANN` has no score fields and is kept when the source VCF
  is readable.

### The printed list

Every push prints one line per family found, with its licence, the
number of distinct keys (a CSQ subfield counts as `CSQ:<name>`), the
number of values and the key names:

```
restricted annotations stripped: 16 keys, 64 values (pass --include-restricted-annotations to keep them)
  BayesDel  LicenseRef-BayesDel-unverified          2 keys          8 values  CSQ:BayesDel_addAF_score, dbNSFP_BayesDel_noAF_score
  CADD      LicenseRef-CADD-noncommercial           4 keys         16 values  CSQ:CADD_PHRED, dbNSFP_CADD_phred, dbNSFP_CADD_raw, gnomad_cadd_phred
  ...
other info_extra keys kept (no restricted family): 2  CLNSIG, gnomad_AF
```

The last line names every kept key that no family claims, so a
restricted field under an unexpected name is visible before the bundle
is shared.

A database without such keys prints
`restricted annotations: none found (0 keys stripped)`.

### Keeping them

`--include-restricted-annotations` writes `info_extra` unchanged and
prints the same list with `kept`. Use it only for a bundle that stays
inside the licence terms of each source, for example a copy for your
own machine.

### Not covered

- `db dump` and `db export` write local files and are not filtered.
- Restricted fields that dbNSFP writes without a `dbNSFP_` prefix and
  without a family token (for example a bare `SIFT_score`) are kept: the
  key name does not say where the value came from.
- `format_extra` (per-sample FORMAT overflow) is not filtered.

A stripped bundle pulls like any other: `db pull` reads whatever keys
`info_extra` holds.
