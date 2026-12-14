# Trio analysis validation

vcfclick's trio inheritance models are validated against **real published
benchmark data** with an **independent ground truth**, not only
hand-built fixtures — and cross-checked against an established external
tool. All of this runs in CI from small checked-in fixtures
(`tests/fixtures/giab/`); this page records the methodology and the
genome-wide numbers behind it.

## Data and ground truth

- **Trio**: the Genome in a Bottle (GIAB) Ashkenazi trio — **HG002**
  (son / proband), **HG003** (father), **HG004** (mother).
- **Calls**: the NIST **v4.2.1** GRCh38 small-variant benchmark VCFs,
  fetched directly from the GIAB FTP (the fixture headers record the
  exact URLs).
- **Ground truth for parent hom-reference**: each sample's v4.2.1
  high-confidence BED (`*_benchmark_noinconsistent.bed`). Inside its BED
  a sample with no variant call is a **confident hom-reference (0/0)**;
  outside it, absence is a **no-call (./.)**. This is the independent
  signal — vcfclick never sees the BED.
- **External tool**: `bcftools +mendelian2` (htslib), the standard
  Mendelian-consistency checker.

## 1. De-novo recovery and the `--keep-reference` defensibility claim

De novo means the child carries a variant **neither parent has** — which
requires the parents to be *provably* hom-reference, not merely absent
from a sparse genotype table. We tested this on real data.

In `chr20:1,000,000–6,000,000` (5 Mb), HG002 carries **50** variants
absent from both parents' benchmark calls — every one a candidate de novo
under the naive "neither parent carries" rule. Classifying each by the
parents' BEDs:

| | sites |
|---|---:|
| HG002-only ("naive de novo") | 50 |
| both parents **in-BED** (confident hom-ref → real de novo) | **4** |
| ≥1 parent **out-of-BED** (no-call → unsupported) | 46 |

The naive rule over-calls de novo by **~12×**. The 50/46 split is from a
one-time scan, reproducible by intersecting the HG002 variant calls with
the parents' BEDs:

```bash
B=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio
# HG002-only SNVs in the region, then keep those inside both parents' BEDs
tabix $B/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz chr20:1000000-6000000
tabix $B/HG003_NA24149_father/NISTv4.2.1/GRCh38/HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz chr20:1000000-6000000
# parent confident-hom-ref regions:
curl -s $B/HG003_NA24149_father/NISTv4.2.1/GRCh38/HG003_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
```

The **checked-in CI test** exercises a representative 7-site subset.
`tests/fixtures/giab/denovo_trio.vcf.gz` encodes the 4 confident + 3
no-call sites with real HG002 `GT:GQ:DP:AD`. On that fixture:

- `vcfclick db trio --category denovo` **(ingested `--keep-reference`)**
  returns **exactly the 4** confident sites and **excludes the 3**
  no-call ones.
- The **same data without `--keep-reference`** returns **0** — vcfclick
  refuses to call de novo when it cannot prove a parent is 0/0.

## 2. External cross-checks — `bcftools +mendelian2` and `slivar`

Two independent, established tools were run on the same fixtures and
agree with vcfclick **site-for-site**. The `bcftools +mendelian2` check
is asserted in CI; the `slivar` comparison is a documented one-time run
(slivar ships a Linux binary only), captured below.

`bcftools +mendelian2 -m e` flags as Mendelian-erroneous **exactly the 4
sites** vcfclick calls de novo, and — like vcfclick — does not flag the 3
no-call sites (a missing parent genotype is undecidable). Asserted in CI
(`test_giab_denovo_matches_bcftools_mendelian`, skipped where bcftools is
absent).

[slivar](https://github.com/brentp/slivar), the de-facto standard for
rare-disease trio filtering, was run on the same fixtures:

```bash
# de novo — reports HG002: 4, exactly the confident sites
slivar expr --vcf denovo_trio.vcf.gz --ped denovo_trio.ped --pass-only \
    --trio "denovo:kid.het && dad.hom_ref && mom.hom_ref" -o out.vcf

# recessive — reports HG002: 2 (chr7:117,488,888 and 117,507,446)
slivar expr --vcf cftr_trio.vcf.gz --ped cftr_trio.ped --pass-only \
    --trio "recessive:kid.hom_alt && dad.het && mom.het" -o out.vcf
```

slivar's de-novo expression flags the same **4** confident sites and
excludes the 3 no-call ones (its `dad.hom_ref` / `mom.hom_ref` is false
for a `./.` parent — the same defensibility logic), and its recessive
expression flags the same **2** sites. So vcfclick, bcftools, and slivar
produce identical trio calls on real benchmark data. (slivar ships a
Linux binary only, so this comparison is documented rather than run in
CI; the bcftools cross-check above is the CI-runnable one.)

### Sibling segregation (`db segregate`)

`tests/test_segregate.py` checks the `consistent` set of each row model on a
seven-sample family (two affected, two unaffected, one unknown child, 139
sites with planted edge cases) two independent ways, on both backends: against
`bcftools query -i` expressions that never run vcfclick code (genotype classes,
GQ, DP, allele-balance bands and the parental alt-read ceiling written as
filter expressions; sites with a partial call are removed from bcftools'
answer, because their reference is deliberately not proven), and against a
pure-Python reading of the VCF text. A third test evaluates the SQL pruning
predicate in DuckDB over every combination of member states and requires it to
agree with the status verdict. Compound-het pairs are checked against a hand
table, since bcftools cannot express gene pairs. Real trios and the pivot
timing are in [section 4](#4-real-families-1000-genomes-high-coverage-trios).
Sibships are still checked on the synthetic family only: the 1000 Genomes
pedigree has 2 families with two children.

## 3. Recessive / dominant / compound-het on real genotypes

`tests/fixtures/giab/cftr_trio.vcf.gz` holds real GIAB trio genotypes at
CFTR sites. The models reproduce on real data:

- **recessive** — chr7:117,488,888 and 117,507,446: HG002 hom-alt, both
  parents heterozygous carriers.
- **dominant** — three single-origin hets (proband het, exactly one
  parent carrying).
- **compound het** — **CFTR** is a genuine candidate gene: a
  paternal-origin het (chr7:117,489,437) plus maternal-origin hets, in
  trans.

## 4. Real families: 1000 Genomes high-coverage trios

`db trio` agrees with `bcftools +mendelian2` and with an independent pass over
the VCF text on 20 real trios, on chDB and DuckDB. The de novo gates cut the
raw candidates from a median of 1,129 per child to 4.5.

**Data.** The 1000 Genomes 3,202-sample high-coverage callset (raw GT, GATK
joint calls, VQSR filter) has 602 trios. 20 complete trios with no shared
person were picked round robin over the 5 superpopulations
(`scripts/select_1kgp_trios.py`). The slice is chr22:20,000,000-36,300,000
(GRCh38, 16.3 Mb) for those 60 samples, streamed with `bcftools view -r -S`
from the FTP site and split with `bcftools norm -m -`
(`scripts/fetch_1kgp_trio_slice.sh`): 63 minutes with 8 parallel requests,
323 MB on disk, 746,552 records, 852,894 biallelic variants. Ingest used
`--keep-reference-samples` for all 60 samples: 50,707,814 genotype rows, 48.6
million of them 0/0. INFO/AF is the 3,202-sample frequency, so the rarity gate
is a real population gate (`af_gate: applied`).

**Mendelian errors.** Three counts agree for all 20 trios: `bcftools
+mendelian2 -m c`, a pass over `bcftools query` in
`scripts/validate_real_families.py`, and SQL over the stored `genotypes` table
(`db query`, both backends). Sites with a no-call in the trio are not in the
table: `+mendelian2` still reports a definite error there when the called
members rule it out (a child 1/1 under a 0/0 parent and a ./. parent), 40 to
140 sites per trio, and the script counts those the same way.

| per trio, 16.3 Mb | median | range |
|---|---:|---:|
| sites with all three called | 838,000 | 827,000-841,000 |
| Mendelian errors, all called | 2,194 | 1,877-3,276 |
| error share of called sites | 0.26% | 0.22-0.39% |
| sites with a no-call in the trio | 14,900 | 12,300-25,400 |

**De novo funnel.** "Raw" is the child carrying an ALT allele with both parents
a stored 0/0. Each later row adds one gate to the one above
(`--min-gq 20 --min-dp 10`, then `--min-ab 0.25 --max-ab 0.75`, then
`--pass-only`, then `--max-af 0.01`, then `--parent-alt-screen`). `db trio`
returned the same sites as the independent pass for all 20 children at every
stage, on both backends.

| stage | median | range | total (20 trios) |
|---|---:|---:|---:|
| raw | 1,129 | 913-1,590 | 23,405 |
| GQ >= 20, DP >= 10 (all three) | 284 | 162-605 | 5,803 |
| child allele balance 0.25-0.75 | 52 | 22-356 | 1,315 |
| FILTER PASS | 37.5 | 19-341 | 1,043 |
| INFO/AF <= 0.01 | 4.5 | 1-32 | 158 |
| parent alt-read screen (< 5%) | 4.5 | 1-31 | 154 |

The default `db trio` run (GQ, DP, allele balance, AF; no `--pass-only`) lists
a median of 6 de novo candidates per child (range 1-33).

The mutation rate gives about 1.2e-8 x 2 x 16.3 Mb = 0.4 true de novo
variants per child in this slice, if every base were callable. The filtered
median of 4.5 is about 10 times that, and no orthogonal truth (parental
resequencing, transmission to a grandchild) was used, so the remaining
candidates are not classified as true or false. One child, HG00420, carries 341
of the 1,043 FILTER-PASS candidates and 32 of the 158 rare ones, and the
other 19 have 1 to 25. The gates remove 99.3% of the raw candidates, and the
GQ and DP gate removes the most (75%).

**Pivot timing.** Apple M3 Max, 64 GB, `db trio` (JSON, all models, default
gates) on the 50.7-million-row store, 3 runs:

| | chDB | DuckDB |
|---|---:|---:|
| one proband, all models | 1.14 s | 0.68 s |
| 20 probands, all models | 11.9-12.2 s | 8.2-8.6 s |
| one proband, de novo only | 0.67 s | 0.35 s |
| full scan of `genotypes` (`count`, `sum`) | 0.36 s | 0.19 s |
| ingest, 60 samples, 852,894 variants | 74 s | 84 s |

One proband costs 3 to 3.6 times a scan of the table. The whole script,
including both ingests and the bcftools passes, peaked at 9.4 GB resident.

Not measured: a whole-genome keep-reference store. This slice is 0.5% of the
genome. At the same cost per row, 190 times the rows would put one proband at
about 3.6 minutes on chDB and 2.2 minutes on DuckDB. That is an extrapolation.
`db segregate` was not run on real data, because a real sibship is missing:
the 1000 Genomes pedigree has 2 families with two children, and this slice has
none.

### Parentage

`db trio --parentage` was checked on the same 20 trios and slice
(`scripts/validate_parentage.py`), on chDB and DuckDB, with every sample's
0/0 rows stored (as above) and with a default sparse ingest. The marker set
is 83,831 SNVs over 16,299,655 bp of chr22. Each check ran without the
cache. The slice is one autosome, so `db trio` reports an edge that meets
the parent rule as `not_evaluable` (a full sibling could read as a parent
there); the table counts the rule's verdict (`parent_rule`).

| | result |
|---|---|
| true parent edges (20 x 2) | 39 of 40 meet the rule (39 `not_evaluable`, 1 `fail`) |
| swapped edges: each child with the father and mother of the 19 other trios (380 trios, 760 edges) | 0 meet the rule, 760 `fail`, 0 `not_evaluable` |
| true edges: kinship / IBS0 | 0.142-0.304 / 0.0004-0.0053 |
| swapped edges: lowest IBS0 / highest kinship | 0.0174 / 0.0945 |
| one check (both parents), max of 400 | 0.16 s chDB, 0.27 s DuckDB (keep); 0.08 s, 0.09 s (sparse) |
| `db trio --proband`, JSON, all models: without / with `--parentage check`, median of 3 alternating runs after a warm-up | chDB 1.18 / 1.27 s, DuckDB 0.73 / 0.92 s (keep); chDB 0.65 / 0.74 s, DuckDB 0.26 / 0.32 s (sparse) |

The script checks, and the run passed: kinship, IBS0 and site count of all
800 edges are identical across the two backends and the two storage modes,
and equal `db relatedness --all` on the same database for every edge
(within 1e-4). It exits 1 on a true edge off the rule that is not named
with `--allow-true-miss`, on a swapped edge on the rule, or on a mismatch.

The one miss is HG00420 against its father HG00418: IBS0 0.0053 (439 of
83,285 sites). By a manual look at those sites (not in the script), 232
lie in chr22:23,900,000-24,100,000 and 183
in chr22:22,400,000-22,900,000 (the immunoglobulin lambda locus, which V(D)J
recombination rearranges in the cell lines these genomes were sequenced
from); the other 24 give 0.0003, inside the other edges' range. The rule of
`db relatedness` (kinship above 0.177) would also fail HG00639's mother
HG00638 (kinship 0.142): 38 of 40. HG02492 against HG00640, a swapped pair, has
kinship 0.0945, above the 0.0884 floor, and fails on IBS0 (0.0203) alone.
The kinship floor was set on these trios; no full siblings are in the set,
so the 0.005 IBS0 cut, which separates parents from full siblings, was not
moved.

Reproduce:

```bash
python3 scripts/select_1kgp_trios.py 20130606_g1k_3202_samples_ped_population.txt 20 trios.ped samples.txt
scripts/fetch_1kgp_trio_slice.sh samples.txt 20000000 36300000 slice 8
uv run python scripts/validate_real_families.py --vcf slice/slice.norm.vcf.gz \
    --ped trios.ped --work work --backends chdb,duckdb --out results.json
uv run python scripts/validate_parentage.py --vcf slice/slice.norm.vcf.gz \
    --ped trios.ped --work work --backends chdb,duckdb --modes keep,sparse \
    --out parentage.json --allow-true-miss HG00420:HG00418
```

The pedigree file is at
<https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt>
and the callset under `.../working/20201028_3202_raw_GT_with_annot/`. The script
exits 1 on any disagreement. `tests/test_validate_real_families.py` runs it on
the GIAB trio fixture.

## Reproducing

```bash
# de-novo cross-check
bcftools +mendelian2 -P tests/fixtures/giab/denovo_trio.ped \
    tests/fixtures/giab/denovo_trio.vcf.gz -m e        # → the 4 de-novo sites

# vcfclick on the same data
vcfclick db create dn
vcfclick db ingest dn tests/fixtures/giab/denovo_trio.vcf.gz \
    --cohort fam --ingest-id g1 --serial --keep-reference
vcfclick db ped  dn tests/fixtures/giab/denovo_trio.ped
vcfclick db trio dn --proband HG002 --category denovo --max-af 1.0
```

The full validation lives in `tests/test_trio.py`
(`test_giab_*`). GIAB data: Zook et al., *Sci. Data* (2016) and the
NIST/GIAB v4.2.1 benchmark; see
<https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/>.

# Relatedness and sex cross-check with somalier (optional)

`vcfclick db relatedness` (KING-robust kinship) and the `db qc` chrX sex
call can be cross-checked against [somalier](https://github.com/brentp/somalier),
the standard sample-swap / relatedness QC tool. This is a documented,
optional procedure, not a CI test: somalier ships a Linux binary and needs
its sites file and the reference FASTA. No results are recorded here yet.

somalier reports *relatedness* (about 2 x kinship: 0.5 for first degree)
and IBS0 as a count over `n` sites. `scripts/compare_somalier.py` rescales
both to vcfclick's kinship and IBS0 fraction, then classifies each pair
with the **same thresholds** vcfclick uses (`cli.db_relatedness.classify`),
and infers somalier's sex from `X_het / (X_het + X_hom_alt)` with the
same rule as `db qc`. So the two sides differ only in their markers, not
in the decision rules. Pairs or samples either side cannot call
(`insufficient-data`, `unknown`) are shown but not compared.

```bash
# somalier (Linux), on the same joint-called VCF that was ingested
somalier extract -d extracted/ --sites sites.hg38.vcf.gz -f GRCh38.fa cohort.vcf.gz
somalier relate --ped cohort.ped extracted/*.somalier    # → somalier.pairs.tsv, somalier.samples.tsv

# vcfclick, one ingestion (sample IDs are matched across the two tools)
vcfclick db relatedness my-cohort --all --format json > rel.json
vcfclick db qc my-cohort --format json > qc.json

uv run python scripts/compare_somalier.py \
    --vcfclick-relatedness rel.json --somalier-pairs somalier.pairs.tsv \
    --vcfclick-qc qc.json --somalier-samples somalier.samples.tsv
```

The script prints both kinships and relationship calls side by side and
exits 1 if any compared pair or sample disagrees, or if somalier finds
relatives in a pair vcfclick did not report. Expect small kinship
differences (somalier uses ~17k curated common sites, vcfclick every
biallelic SNV in the ingestion, thinned to `--max-sites`); the
relationship class and sex should match on genome-wide data. The script's
parsing and rescaling are tested in `tests/test_compare_somalier.py`.

# Benchmarking (`vcfclick benchmark`)

`vcfclick benchmark` compares a query VCF against a truth VCF over a
reference FASTA, restricted to a confident-region BED, and reports
TP/FP/FN with precision/recall/F1 in a GA4GH-shaped `summary.csv`.

Two engines:

- **`normalized`** — reference normalization (left-align + trim + optional
  MNP decomposition) and a genotype-aware, allele/locus-keyed match.
  Resolves representation-shifted indels but not cross-representation
  rewrites (an MNP vs two SNPs), so its INDEL numbers are a conservative
  lower bound.
- **`haplotype`** — adds a vcfeval/xcmp-style local-haplotype pass that
  rescues representation-different but sequence-equivalent calls.

Provenance is explicit: `summary.csv` is the strict canonical shape; the
engine and inputs are stamped in `run_meta.json`, `vcfclick.summary.csv`
(which carries an `Engine` column), and the HTML report.

```bash
vcfclick benchmark \
  --truth truth.vcf.gz --query calls.vcf.gz \
  --ref genome.fa --regions confident.bed -o report/ --engine haplotype
```

## Conformance against hap.py

The `haplotype` engine's **matching** was checked directly against real
hap.py (Illumina `hap.py` v0.3.12, `--engine=xcmp`, run from the
`jmcdani20/hap.py` Docker image) on a purpose-built representation-
equivalence case: a synthetic reference with (a) a truth MNP `AC>GT`
written in the query as two SNPs `A>G` + `C>T`, and (b) a single-base
deletion in an 8-bp homopolymer written right-shifted in the truth and
left-aligned in the query. Both are cases a naive keyed match miscounts
as FP+FN.

| stratum | hap.py (xcmp) | vcfclick `--engine haplotype` |
|---|---|---|
| INDEL recall / precision | 1.0 / 1.0 | 1.0 / 1.0 |
| SNP precision | 1.0 (0 FP) | 1.0 (0 FP) |
| SNP recall | 1.0 | 0.0 default · **1.0 with `--decompose-mnp`** |

Both tools agree the calls are **concordant — zero FP, zero FN** — on
both the MNP-vs-two-SNP rescue and the shifted-homopolymer deletion. The
one default divergence is *quantification, not matching*: hap.py
decomposes the truth MNP into SNPs for BVT counting, so it lands in the
SNP recall denominator; vcfclick keeps it whole (typed `UNK`, surfaced in
`run_meta.json` `unsummarized_types`), so SNP recall reads 0/0. Running
with `--decompose-mnp` makes vcfclick bin it the same way and the numbers
match hap.py exactly (SNP and INDEL 1.0 / 1.0).

### Real GIAB HG002 / GRCh38 (chr20 and chr1)

Beyond the synthetic case, the same hap.py build was run against vcfclick
on **real GIAB data**, in two independent 5-Mb windows: the HG002 v4.2.1
benchmark truth over GRCh38 `chr20:1,000,000–6,000,000` (8,288 variants)
and `chr1:1,000,000–6,000,000` (7,984 variants), each inside the real
high-confidence BED, reference streamed from the GIAB
`no_alt_analysis_set`. The query is a controlled perturbation of that
truth (~4% of variants dropped → known FN, ~2% of genotypes flipped →
known errors) so both tools score the same real, messy call set.
Per-stratum, `ALL` filter:

| region | stratum | metric | hap.py (xcmp) | vcfclick | Δ |
|---|---|---|---|---|---|
| chr20 | SNP | recall / prec | 0.9402 / 0.9796 | 0.9414 / 0.9795 | +0.001 / −0.000 |
| chr20 | SNP | FN / FP | 405 / 133 | 410 / 138 | +5 / +5 |
| chr20 | INDEL | recall / prec | 0.9344 / 0.9747 | 0.9453 / 0.9791 | +0.011 / +0.005 |
| chr20 | INDEL | FN / FP | 75 / 29 | 76 / 28 | +1 / −1 |
| chr1 | SNP | recall / prec | 0.9414 / 0.9803 | 0.9423 / 0.9800 | +0.001 / −0.000 |
| chr1 | SNP | FN / FP | 403 / 130 | 410 / 137 | +7 / +7 |
| chr1 | INDEL | recall / prec | 0.9258 / 0.9715 | 0.9355 / 0.9761 | +0.010 / +0.005 |
| chr1 | INDEL | FN / FP | 56 / 21 | 59 / 21 | +3 / +0 |

Both chromosomes reproduce the same picture. **SNP concordance is
essentially exact** (recall and precision within 0.1%; FN/FP within ~7 of
~6,900 variants). **INDEL agrees within ~1%**, vcfclick reading slightly
higher on both — attributable to counting convention: vcfclick decomposes
multiallelics into more biallelic rows. (These numbers predate the
confident-region gating fix described below; the version-0.8.0 columns
here undercounted UNK — vcfclick reported UNK = 0 where hap.py bucketed a
few hundred out-of-region calls as not-assessable. The gating fix aligns
vcfclick's UNK with hap.py's and shifts these matched out-of-region calls
out of TP into UNK, moving the metrics still closer to hap.py.)

### Independent caller (GIAB T2T-Q100 assembly) vs v4.2.1 truth

The controlled runs above perturb the truth, so they don't stress
cross-representation matching at scale. This one does: the query is a
genuinely **independent HG002 call set** — the assembly-based
`GRCh38_HG2-T2TQ100-V1.1` dipcall (a different method entirely, and
*phased*) — scored against the v4.2.1 truth over the same `chr20:1–6M`
confident regions with both tools.

| stratum | metric | hap.py (xcmp) | vcfclick v0.8.0 | vcfclick (fixed) | Δ fixed |
|---|---|---|---|---|---|
| SNP | recall / precision | 1.0000 / 1.0000 | 0.9993 / 0.9990 | 0.9999 / 0.9996 | −0.000 / −0.000 |
| INDEL | recall / precision | 1.0000 / 0.9991 | 0.9604 / 0.9603 | 0.9975 / 0.9975 | −0.002 / −0.002 |

**Both strata now match hap.py to ~0.2%** on a fully independent, phased
assembly caller. Getting there took chasing the INDEL gap through three
successive causes — the first two real bugs, the third the actual driver:

1. **Not normalization.** vcfclick's `left_align` matches `bcftools norm
   -f` exactly on all 1,214 query indels (0 divergences); after identical
   normalization 1,211 / 1,217 indels share an exact key.
2. **Het-alt multiallelic indels** (`1/2` spelled as two `0/1` records)
   were scored `am`, and the `haplotype` engine *skipped* `am` rows.
   Fixed by feeding `am` rows through the diplotype-equivalence check
   (representation-equal het-alts resolve to TP; genuine zygosity errors
   stay `am`). INDEL recall 0.85 → 0.96.
3. **Confident-region gating (the real driver).** The residual after (2)
   was *not* an algorithm limit — the remaining ~50 indels were all
   **outside the confident BED**, where GIAB truth is unknown and hap.py
   marks them UNK. `classify`'s "both sides present" branch never checked
   `in_conf` (only the single-sided branches did), so out-of-region
   matches were scored as FN+FP instead of UNK. Gating that branch lifts
   INDEL recall 0.96 → **0.9975** and — the same bug — turns the earlier
   "vcfclick UNK = 0 vs hap.py ~370" discrepancy into a match (vcfclick
   now reports UNK ≈ hap.py). The residual is 3 INDEL FN of 1,217.

**Bug found and fixed by this run.** The independent phased caller also
surfaced a genotype-matching bug: the keyed verdict compared the raw GT
string, so a phased query `1|0` never matched an unphased truth `0/1` and
every shared heterozygote scored as a spurious mismatch (8,142
bcftools-shared variants → 0 TP before the fix). Genotype comparison is
now phase-insensitive (a real `0/1`-vs-`1/1` zygosity error still
mismatches). Every prior test used matching phase, so only real
independent data caught it.

**Bottom line.** On a fully independent, phased assembly caller, vcfclick's
`haplotype` engine tracks hap.py to **~0.2% on both SNPs and INDELs**,
after fixing the three issues this exercise surfaced (phase-insensitive
genotypes, het-alt rescue, and confident-region gating on matched pairs).
The residual is a handful of individual variants, not a systematic gap.
Reproduce with the `jmcdani20/hap.py:v0.3.12` image; hap.py/vcfeval are
dev-only oracles, never runtime dependencies.

The self-benchmark invariant (truth == query ⇒ Recall = Precision =
F1 = 1.0 for every stratum) is asserted in
`tests/benchmark/test_pipeline.py`; the module unit tests live under
`tests/benchmark/`.
