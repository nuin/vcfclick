# Sample QC (`vcfclick db qc`)

`vcfclick db qc <name>` reports per-sample quality-control metrics over a
cohort, computed from the genotypes, variants and missing_genotypes
tables. It works on
both backends and needs no external data.

```bash
vcfclick db qc my-cohort
vcfclick db qc my-cohort --format json   # for pipelines
```

| Column | Meaning |
|---|---|
| `variants` | stored non-reference calls for the sample |
| `het` / `hom` | heterozygous (`gt=1`) / homozygous-alt (`gt=2`) counts |
| `het/hom` | het-to-hom-alt ratio (a standard genotyping sanity check) |
| `ti/tv` | transition/transversion ratio over SNVs with A/C/G/T REF and ALT (≈2.0–2.1 for WGS, ≈3 for exomes; low values suggest false positives); `NA` for a sample with neither, `inf` with no transversions |
| `call` | call rate, 1 - no-calls / sites (JSON `call_rate`, with `sites` and `no_calls`); `n/a` (null, reason in `call_rate_unavailable`) when the no-calls were not recorded |
| `chrX-het` | heterozygous fraction on chromosome X |
| `sex` | sex inferred from chrX heterozygosity (`male` if low, `female` if high), `*` when it disagrees with the pedigree |

## Sex check

Males are hemizygous on the non-PAR X, so their chrX heterozygous
fraction is near zero; females sit near 0.3–0.6. When a pedigree is
loaded (`vcfclick db ped`), the inferred sex is compared to the declared
sex and a mismatch is flagged (`female*`) with a warning — the classic
signal of a sample swap or mislabel. Samples with too few chrX calls to
decide are reported as `unknown`.

By default the fraction is taken over the whole of chrX, PAR included, so
a male's pseudo-autosomal hets raise it a little. `--x-nonpar` takes it on
sure non-PAR X only, the region `db trio` infers sex on, so the two
commands report the same sex:

```bash
vcfclick db qc fam1 --x-nonpar                 # build from the data
vcfclick db qc fam1 --x-nonpar --build GRCh37
```

`--build auto` (the default) uses GRCh38 when a chrX position exceeds the
GRCh37 chrX length (155,270,560), and otherwise only the region that is
non-PAR on both builds; an explicit `GRCh37` or `CHM13` that the data contradicts is an
error. `--build CHM13` takes the T2T-CHM13v2.0 PAR (chrX 1-2,394,410 and
153,925,835-154,259,566) and is never auto-detected. The output keys are the same with or without the flag; a note on
stderr says which region was used. See [TRIO.md](TRIO.md#chromosome-x) for the
regions.

## Relatedness

`vcfclick db relatedness <name>` estimates kinship for every pair of
samples in an ingestion with the KING-robust estimator (Manichaikul et
al. 2010), over biallelic SNVs where both samples are called. The
denominator is the one PLINK 2 `--make-king-table` uses:

```
kinship = 0.5 - (H_a + H_b - 2 x sites both het + 4 x sites with opposite homozygotes) / (4 x min(H_a, H_b))
```

`H_a` is the number of het sites of A among the sites where both are
called. Parent-child is still 0.25, so the thresholds below are unchanged.
The earlier form divided by `H_a + H_b` and read about 0.02 higher for a
pair whose heterozygosity differs (samples of different ancestry in one
cohort); the new values equal PLINK 2's to 5 decimals on the same sites.

| Kinship | Relationship |
|---|---|
| > 0.354 | duplicate sample or MZ twin |
| 0.177 – 0.354 | first degree: `parent-child` if opposite homozygotes (IBS0) are < 0.5% of sites, else `full-siblings` |
| 0.088 – 0.177 | second degree |
| 0.044 – 0.088 | third degree |
| below | unrelated |

The IBS0 cut needs markers on many chromosomes. Full siblings share no
allele IBD on about a quarter of the genome, but on one chromosome they
can share at least one allele everywhere and then look like parent and
child. On 1000 Genomes chr22 alone the siblings HG00658 and HG00702 have
IBS0 0.0021 and kinship 0.322, inside the parent-child range of the four
trios there (IBS0 0.0006 to 0.0020); plink2 `--make-king-table` gives the
same values. When the markers come from fewer than 10 autosomes,
`markers.first_degree_note` says so (the table prints it as a NOTE) and
`markers.autosomes` gives the count.

By default only related pairs are listed; `--all` lists every pair, and a
`--min-kinship` below the third-degree cutoff (0.0442) lists every pair at
or above it, `unrelated` ones included. When a
pedigree is loaded, every declared parent is checked against the
genotypes, and a declared parent who isn't a first-degree `parent-child`
match is flagged `mismatch` (sample swap, mislabel or non-paternity).

**Scoring some samples.** On a large cohort, `--samples a,b,c` (repeatable;
`@ids.txt` reads one id per line; a `#` at line start or after a space begins
a comment, so `S#1` stays an id) and
`--family FAMID` (repeatable; the samples of that pedigree family) score only
those samples, and a union of both is used when both are given. The marker
set, MAF floor and `--max-sites` thinning are still computed over the whole
cohort and only the selected samples' genotype rows are read, so a pair's
kinship, IBS0 and site count equal the same pair's numbers in a full run, at
a fraction of the time and memory. Pedigree checks cover only parent-child
pairs with both members selected. With several ingestions, each is restricted
to the requested ids it has; an id found in none of them, or a family in no
pedigree, is an error, and an ingestion left with fewer than two samples
reports no pairs. JSON results carry `sample_filter` (`null` when unfiltered,
else `samples`, `families` and `n_cohort_samples`); `n_samples` counts the
selected samples.

```bash
vcfclick db relatedness cohort --family 1463 --samples HG00096,HG00097
```

Two limits come from the data:

- **It needs genome-wide markers.** Within one gene or a small region,
  markers are inherited together, so unrelated people who share a common
  haplotype look like duplicates. Below 1,000 SNVs or a 10 Mb span, pairs
  are left unclassified with a warning (`--force` classifies anyway).
- **No-calls.** For a sample whose `0/0` calls are stored (`--keep-reference`,
  or listed in `--keep-reference-samples`), an absent
  genotype is a real no-call and is skipped for that pair. The JSON `mode` is
  `keep-reference` when every sample is kept, `sparse` when none is and
  `mixed` otherwise (each sample is read by its own rule). For any other sample only
  non-reference calls were stored, so absent is read as `0/0`, except the
  full no-calls (`./.`) that `db ingest` records in `missing_genotypes` by
  default: those are skipped too, so both modes give the same kinship. An
  ingestion made with `--no-record-missing` has no such record; its
  no-calls look hom-ref, which pulls kinship down and adds IBS0 next to a
  hom-alt call.

**Marker set.** Kinship is counted on:

- A/C/G/T SNVs only (a `*` spanning-deletion ALT is not an SNV).
- Autosomes only, by the rule `db popgen` uses: chrX, chrY, chrM and
  unplaced or decoy contigs are left out, because a male's haploid calls
  there are stored as `1/1` or not at all and would read as opposite
  homozygotes.
- Sites with FILTER `PASS` or unset (`--pass-only`, the default).
  `--all-filters` counts every site. Sites that failed a filter such as
  VQSR carry a heterozygote excess: on 1000 Genomes chr22 (100 samples)
  they raised every unrelated pair by about 0.09 and put a pair of
  unrelated parents at 0.127 (second degree) instead of 0.046.
- Sites with a cohort minor-allele frequency of at least `--min-maf`
  (default 0.01), from `variants.ac_called` / `an_called` over all samples of
  the ingestion. A rare allele shared by two unrelated people of one
  subpopulation counts as a het-het site and inflates their kinship;
  `--min-maf 0` counts every site, monomorphic ones included. Sites with no
  allele counts (a database ingested before those columns existed) are
  kept and counted in `markers.maf_unknown_sites`.
  The floor stops at 0.05: parent-child and full siblings are told apart
  by the share of sites where the pair shares no allele (IBS0 below
  0.005), and a higher floor removes so many sites that this share rises
  past the cut for a true parent-child pair.

Thinning to `--max-sites` runs after these filters. Earlier releases
counted all FILTER values with no MAF floor; `--all-filters --min-maf 0`
restores that marker set (the denominator stays the new one). The table output names the marker set in one line; the
JSON `markers` object holds it (`pass_only`, `min_maf`, `n_sites`,
`sites_used`, `excluded_by_maf`, `maf_unknown_sites`, `note`).

Kinship is computed with dense matrix products, one ingestion at a time,
and SNVs are thinned evenly to `--max-sites` (default 200,000) to bound
memory. Cohorts above 20,000 samples are refused.

To cross-check relatedness and the sex call against somalier, see
[Validation](VALIDATION.md#relatedness-and-sex-cross-check-with-somalier-optional).

## Call rate

The call rate of a sample is `1 - no-calls / sites`. `sites` is the number
of variants in the sample's ingestion. `no-calls` is the sample's row count
in `missing_genotypes`, where `db ingest` records every full no-call
(`./.`) by default. Partially missing calls (`./1`) are not counted as
no-calls and do not affect the availability check below. JSON
adds `sites`, `no_calls`, `call_rate` (4 decimals) and
`call_rate_unavailable` to each sample.

The rate is null, with the reason in `call_rate_unavailable` and on stderr,
for an ingestion where the no-calls were not recorded: one made with
`--no-record-missing`, or one older than the table or the per-site
`variants.n_called` column (re-ingest to get a rate). `db qc` detects this
by comparing the full no-calls the per-site counts imply (samples x sites
minus the sum of `n_called` minus the partial calls, `an_called` - 2 x
`n_called` per site) with the rows in `missing_genotypes`. A haploid call
(chrX in males) next to a partial call at the same site can hide that
partial call, which can only turn a rate off, never give a wrong one. A sample with
no stored non-reference call has no QC row, so it has no call rate either.

## What it does not report

The het, hom and Ti/Tv counts use the stored non-reference calls only.
