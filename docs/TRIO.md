# Trio / family analysis

vcfclick can report candidate variants under Mendelian inheritance
models for a trio (affected child + two parents), with the genotype
quality gates and population-frequency rarity filter that rare-disease
analysis uses in practice.

This is **candidate filtering, not variant calling**. It works
downstream of your caller, over an already-genotyped cohort. Quality
gating is only as strong as the FORMAT fields your VCF carries
(`gq`, `dp`, `ad`); where they are absent the gates pass through.

## The pipeline

```bash
# 1. Trios usually arrive as three per-sample VCFs. Combine them into
#    one joint multi-sample VCF (decomposed, ingest-ready).
vcfclick merge proband.vcf.gz father.vcf.gz mother.vcf.gz -o trio.vcf.gz

# 2. Ingest as ONE cohort. Use --keep-reference so a parent's
#    confident 0/0 calls are stored (see "Why --keep-reference" below).
vcfclick db create fam1
vcfclick db ingest fam1 trio.vcf.gz \
    --cohort trio --ingest-id fam1 --keep-reference

# 3. Load the pedigree (standard PED/FAM).
vcfclick db ped fam1 fam1.ped

# 4. Report candidates.
vcfclick db trio fam1 --proband PROBAND
vcfclick db trio fam1 --proband PROBAND --category denovo
vcfclick db trio fam1 --proband PROBAND --category recessive,comphet
vcfclick db trio fam1 --proband PROBAND --preset rare-recessive
```

If your trio was already joint-called into one multi-sample VCF, skip
step 1 and ingest it directly.

## The PED file

Standard six-column PED/FAM, whitespace-delimited:

```
# family  individual  paternal  maternal  sex  phenotype
FAM1  CHILD   FATHER  MOTHER  1  2
FAM1  FATHER  0       0       1  1
FAM1  MOTHER  0       0       2  1
```

- paternal/maternal `0` = no parent declared (a founder, or the unknown side
  of a duo)
- sex: 1 = male, 2 = female
- phenotype: 1 = unaffected, 2 = affected, `0` or `-9` = unknown (stored as
  NULL, which is *unknown*, not unaffected)

`db ped` validates that every individual and named parent is a real
sample in the cohort, and that the pedigree has no cycle, no one who is
their own parent and no parent in a different family, before it changes
anything. Loading a PED file replaces the prior pedigree; the family column
lets one file (or several `--merge` loads) hold more than one family, and a
family can span generations. See [Families, generations and
probands](#families-generations-and-probands).

## Inheritance models

`db trio` reports, per model, candidate variants where the proband and
parent genotypes fit the pattern. Genotype encoding: `gt` 0 = hom-ref,
1 = het, 2 = hom-alt.

| Model | Pattern | Needs 0/0 rows for the parents? |
|---|---|---|
| `denovo` | proband carries; both parents provably hom-ref | yes |
| `recessive` | proband hom-alt; both parents heterozygous carriers | no |
| `dominant` | proband het; exactly one parent carries, other hom-ref | yes |
| `comphet` | two rare proband hets in the same gene, one from each parent | yes |
| `xlinked` | sex-aware patterns on non-PAR chrX (see [Chromosome X](#chromosome-x)) | for its de novo and het-daughter patterns |
| `mosaic` | proband het with a low allele balance; both parents 0/0 with no alt read (opt-in, see [Mosaic de novo](#mosaic-de-novo)) | yes |

`--category all` (default) prints per-model counts; a specific
`--category` prints the variants. The `xlinked` line of `all` is printed only
when the trio has chrX genotype rows. `all` includes `mosaic` only with
`--mosaic`.

### Compound heterozygous

`--category comphet` finds genes where the proband carries **two** rare
heterozygous variants in *trans* — one inherited from the father, one
from the mother — so both copies of the gene are hit (a recessive
mechanism that per-variant filters miss). Each candidate variant is a
rare proband het with a clear parent-of-origin (one parent carries, the
other is provably hom-ref, hence `--keep-reference`); a gene is reported
only when it has both a paternal and a maternal one. Results are grouped
**per gene**, not per variant.

Because genes live in the annotation store (separate from the cohort),
this needs gene coordinates loaded first:

```bash
vcfclick annotations load          # GENCODE gene coordinates
vcfclick db trio fam1 --proband CHILD --category comphet
```

Parent-of-origin here is genotype-based. A paternal-only and a
maternal-only het must sit on different parental copies, so a pair the
model reports is in *trans* by Mendelian transmission (barring a wrong
parental genotype). What genotypes cannot place is a variant both parents
carry, a de novo partner or a variant with a missing parental call. The
annotation store path can be overridden with `VCFCLICK_ANNOTATIONS_DB`.

**Read-backed phase** (`--phase`, [PHASE.md](PHASE.md)) places those: when
the proband's VCF carries phased calls with a FORMAT/PS phase set (WhatsHap,
a long-read caller) and the ingest recorded them (`genotypes.alt_hap`,
`db ingest --phasing`), each pair gets a relation (`trans`, `cis`,
`unknown`), a confidence (`confirmed`, `probable`, `possible`) and a basis,
and a read-backed phase that disagrees with transmission is listed as a
`CONFLICT`, never dropped. Every gene the model above reports is still
listed with its `paternal` and `maternal` halves. On a store or a proband
without phase data, and with `--phase off`, the output is the one above,
byte for byte.

| Option | Default | |
|---|---|---|
| `--phase auto\|read-backed\|off` | `auto` | `read-backed` ignores statistical phase; `off` is the model above |
| `--min-phase-pq N` | off | split a phase block at each call with PQ < N |
| `--comphet-unphased` | off | also list pairs that are only `possible` (unphased, unresolved) |
| `--max-gene-variants N` | 50 | variants judged per gene (best evidence first), and pairs listed |
| `--stat-min-ac N` | off | statistical phase may reach `probable` when both variants have cohort AC >= N |
| `--close-bp N` | 50 | flag pairs closer than N bp; statistical phase is not used for them |
| `--phaser-pedigree-aware` | off | the statistical phaser used the pedigree (not a preset key) |

## Consequence gate

`--consequence` and `--min-impact` read the `consequences` table
([SCHEMA.md](SCHEMA.md#consequences)), which `db ingest` fills from a VEP
`CSQ`, SnpEff `ANN` or bcftools csq `BCSQ` field. vcfclick does not run an
annotator; [CONSEQUENCES.md](CONSEQUENCES.md) gives the commands that produce
the field before ingest.

- Each flag is a site predicate: some entry for the row's ALT, from any source,
  matches. The two flags are ANDed, and the same entry need not satisfy both
  (`--consequence missense_variant --min-impact HIGH` keeps a site with a
  missense entry and, possibly on another transcript, a HIGH entry).
- Every model reads the gate, X-linked included. It sits with the rarity and
  FILTER gates: it removes a site before any quality gate, so the effective-gate
  counts of GQ, DP and AD are taken over the sites that pass it.
- Compound het shares the filter: it narrows each het before pairing, so a pair
  whose partner has no matching entry is lost. A gene is then a pair of the
  remaining variants only.
- A database with no consequence rows for the ingest applies nothing. The run
  prints a `consequence_not_loaded` warning, lists the candidates it would list
  without the flag, and `--require-bound-gates` refuses. Without that flag the
  run exits 0 with an unfiltered list, so a script that reads only the
  candidates must check `effective.warnings` or pass `--require-bound-gates`.
  The same applies when no variant inside the run's scope has an entry.
- A variant with no entry is removed by the gate. When some variants have none,
  a `gate_partial` note says how many.
- `genes` on a candidate come from the GENCODE table by position, and compound
  het groups by them. `consequence.gene` comes from the annotator. The two can
  disagree, and neither overrides the other.
- The built-in presets do not set either key.

## Genes and regions

`--genes`, `--region` and their exclusions limit every model of a run (the
four classic models, compound het and X-linked) to a gene panel or a set of
regions:

```bash
vcfclick annotations load                       # GENCODE gene coordinates, once
vcfclick db trio fam1 --proband CHILD --genes C9orf72,C19orf12,ENSG00000111678
vcfclick db trio fam1 --proband CHILD --gene-file id_panel.txt --gene-flank 500
vcfclick db trio fam1 --proband CHILD --region chr7:117100000-117400000
vcfclick db trio fam1 --proband CHILD --region-file capture.bed
vcfclick db trio fam1 --proband CHILD --exclude-genes HLA-A --exclude-region chr6:28510120-33480577
```

**Gene tokens.** A current HGNC symbol in any case (`c9orf72` is `C9orf72`)
or an Ensembl gene id (`ENSG00000147894`, version ignored). After the optional
`vcfclick annotations load-hgnc hgnc_complete_set.txt` (the HGNC complete-set
TSV you download from genenames.org), also a previous symbol, an alias, an
HGNC id (`HGNC:28337`) or an Entrez id; a token that names two genes is not
resolved. A gene HGNC renamed after the GENCODE release in the store (the
store has the old symbol) resolves by its current symbol too, through HGNC's
previous-symbol row, and counts as `previous` in `resolved_by`. `--genes` takes a comma list and repeats; `--gene-file` reads one
token per line (`#` starts a comment); typed together, the two are joined.

**Unresolved genes are an error** for a list of 20 tokens or fewer with any
miss, and for a longer list with more than 5% missing: a panel that quietly
lost a gene is a narrower search than the one asked for. Below that, or with
`--allow-unresolved-genes`, the run goes ahead with a `WARNING:` line on
stdout and the tokens in `scope.genes.unresolved`. Without
`vcfclick annotations load` a gene list is an error.

**A gene is its GENCODE span**, start to end, introns and UTRs included, so a
splice-region variant is inside it; a promoter is not, which is what
`--gene-flank BP` is for. The annotation store is GRCh38 with one locus per
symbol and contig: a pseudo-autosomal gene (SHOX, XG) is matched on chrX and
chrY and counts as one gene. A store loaded before vcfclick kept both copies
holds the chrX one only (the run says so; `vcfclick annotations load` again
stores both). A database known to be GRCh37 or CHM13 (`--build`) refuses a gene
list. When the
build cannot be told from the data, the run notes that it is not verified.

**Regions** are `chrN:FROM-TO`, 1-based and inclusive, in either contig
spelling (`chr7:` matches a VCF that says `7`); `--region-file` reads a BED
(0-based half-open, converted). Genes and regions together: a variant inside
either is in scope. `--exclude-genes` and `--exclude-region` take out what
they name.

**Compound het** applies exclusions before grouping by gene and inclusions
after: a gene is kept when it is a listed gene or has at least one variant in
a listed region, and each of its variants then carries `in_scope`, so a
partner just outside a capture edge is shown (text: `(outside the scope)`),
not lost. A variant inside a listed and an unlisted gene is reported under the
listed one only.

The scope goes into every model's SQL (exact up to 64 merged intervals, as a
coarse bucket filter up to 500) and is re-applied in Python to every row, so
no model can ignore it. With a preset, the effective-gate report judges the
gates on the rows inside the scope only, exactly in every mode. That includes
the variant-level gates: the `INFO/AF` share behind `info_af.bound` and
`gate_partial`, `filter_column.non_pass_variants` behind `pass_only_no_labels`,
and the gnomAD chromosome coverage and probe are counted over the variants
inside the scope, so a region with no `INFO/AF` and no `FILTER` label reports
both gates unbound however the rest of the cohort looks.
The classic compound-het pool also holds the partners the run keeps just
outside a listed region (`in_scope: false`), so their GQ / DP / AD count in the
rows the gates are judged on. The X-linked female compound-het pool still holds
the rows inside the scope only. The text output gains a
`  scope: 3 genes; gene spans only ...` line under `trio:`; the JSON a
`scope` object (see [Machine-readable output](#machine-readable-output)). A
preset can carry `genes`, `genes_label`, `exclude_genes`, `gene_flank`,
`regions`, `exclude_regions` and `regions_build` ([Presets](PRESETS.md#genes-and-regions)).

## Chromosome X

A male has one X. On the non-PAR part of chrX (NPX) his call is haploid, and
vcfclick stores it like a diploid one: a lone `1` as `gt = 2`, a lone `0` as
`gt = 0` (see [SCHEMA.md](SCHEMA.md#identity--genotype-encoding)). So
hemizygosity is never read from the data. It comes from three things: the
chromosome (`chrX`, `X`, `chr23`, `23`), the position, and the sex. No schema
change and no re-ingest are needed.

### Regions and the build

| Build | non-PAR X (hemizygous in a male) |
|---|---|
| GRCh38 | 2,781,480-155,701,382 |
| GRCh37 | 2,699,521-154,931,043 and 155,260,561-155,270,560 |
| CHM13 (T2T-CHM13v2.0) | 2,394,411-153,925,834 |
| unknown | 2,781,480-154,931,043 and 155,260,561-155,701,382 (non-PAR on both) |

Everything else on chrX is PAR and is treated exactly like an autosome. The
build is never assumed:

- `--build GRCh37|GRCh38|CHM13` sets it (`build_source: option`).
- Otherwise a chrX position above 155,270,560 (the GRCh37 chrX length) proves
  GRCh38 (`build_source: data`).
- Otherwise the build is `unknown`. The two bands where the builds disagree
  (2,699,521-2,781,479 and 154,931,044-155,260,560, about 410 kb) are left
  out of the X model and of the X guard. The proband's calls there are counted
  (`context.excluded.ambiguous_band`) and a `build_unknown` warning says so.
- `--build GRCh37` with a position above 155,270,560, or `--build CHM13` with
  one above 154,259,566 (the CHM13 chrX length), blocks the X model
  (`build_conflict`).

CHM13 uses the T2T-CHM13v2.0 (GCA_009914755.4) PAR: chrX PAR1 1-2,394,410 and
PAR2 153,925,835-154,259,566. CHM13 is never detected: its chrX is shorter
than GRCh37's, so without `--build CHM13` its data resolves to `unknown` and
the GRCh37/GRCh38 bands are applied to CHM13 coordinates. Pass `--build CHM13`
for a T2T database. A CHM13 database refuses a gene list (the annotation store
is GRCh38); use `--region` with CHM13 coordinates and `--regions-build CHM13`.
No liftover is done. A site is classified by its POS, so an indel that
straddles a PAR edge is classified by its start.

### Sex

Each member of the trio is analysed as, in this order:

1. the pedigree's sex (`male`/`female`; `db ped --father/--mother` record the
   role, `--sex ID=male|female` any listed sample);
2. a confident chrX inference on non-PAR X: het fraction at most 0.10 is male,
   at least 0.20 female, from at least 20 non-reference calls (the thresholds
   of `db qc`). For an undeclared child the inference is checked against X
   transmission: at sites where the father is hemizygous ALT and the mother a
   stored 0/0, a daughter must be het and a son 0/0. With at least 5 such sites,
   a het share of 0.75 or more reads female and 0.25 or less male (provisional
   values). A disagreement makes the child's sex ambiguous (`sex_ambiguous`), so
   a daughter with long runs of homozygosity is not called male;
3. for a parent, the role (father male, mother female);
4. otherwise unknown.

A declared sex that a confident inference contradicts wins, with a
`sex_conflict` warning (a possible swap). A parent whose declared or
confidently inferred sex contradicts the role blocks the X model
(`parent_sex_conflict`): the father's single X is what the daughter patterns
rest on. This also blocks a 47,XXY father or a 45,X mother. An unresolved
proband is `needs_sex`. The classic models run in both cases.

### Patterns

On NPX, with stored genotypes (`*` = any or absent):

| Proband | Pattern | Proband | Father | Mother | Mode |
|---|---|---|---|---|---|
| son | `xlr_son` | 2 | * | 1 | recessive |
| son | `x_denovo_son` | 2 | * | 0 | denovo |
| daughter | `xlr_hom_daughter` | 2 | 2 | 1 | recessive |
| daughter | `xhet_paternal` | 1 | 2 | 0 | female_het |
| daughter | `xhet_maternal` | 1 | 0 | 1 or 2 | female_het |
| daughter | `x_denovo_daughter` | 1 | 0 | 0 | denovo |
| daughter | `x_denovo_daughter_mat` | 2 | 2 | 0 | denovo |
| daughter | `x_denovo_daughter_pat` | 2 | 0 | 1 or 2 | denovo |

A de novo pattern needs exactly one new ALT allele: in a hom-alt daughter
it is the maternal one (`_mat`) or the paternal one (`_pat`). A daughter who
needs two new alleles, or who lost one, is `mendel_error_other`.

- A son's X is his mother's, so his patterns read the proband and the mother
  only. The father is shown (`father_flag`: `hemizygous_alt` or
  `anomalous_het`) and never filters a row.
- A daughter's father must be hemizygous (0 or 2). A het father there is an
  artefact: the site is excluded and counted (`father_het_calls`).
- A male het on NPX (including a partial `./1`, stored as `gt = 1`) is an
  artefact: excluded and counted (`male_het_calls`).
- Every other combination is counted, not reported:
  `mendel_consistent_unpatterned` (Mendelian, but no pattern claims it, such as
  a son or daughter of a hom-alt mother, or a het daughter of two carriers) and
  `mendel_error_other`.
- Female compound het: genes with a het from a hemizygous-ALT father (mother
  0/0) and a het from a carrier mother (father 0/0), on NPX, grouped by gene as
  `comphet` is (`models.xlinked.genes`). On the phase path each gene gains
  its pairs' read-backed phase verdicts ([PHASE.md](PHASE.md#chromosome-x)).

### Gates and rarity

The X model applies the quality gates only to the roles a pattern reads:

- `--min-gq` to every role it reads;
- `--min-dp` to a diploid call, `--min-male-x-dp` (default half of
  `--min-dp`, rounded down) to a hemizygous one: a son, and a daughter's father;
- `--min-ab`/`--max-ab` to a het proband and a het mother;
- `--min-hemi-ab` (default 0.75): a son's ALT call with allele depths must have
  at least this alt fraction;
- `--max-parent-alt-reads` (default 1): a parent's 0/0 in a de novo pattern may
  carry at most this many alt reads (missing AD passes; the cap is per parent,
  so a daughter with two 0/0 parents may have 2 in all, where slivar sums);
- rarity: INFO/AF at most min(`--max-af`, `--max-af-x`), default 0.001. A
  hemizygous male is affected at the allele frequency q, not q squared. A
  cohort-derived INFO/AF skips this gate as it skips `--max-af` (see
  [Cohort-derived `INFO/AF`](#cohort-derived-infoaf)). `--gnomad-max-af` and
  `--pass-only` apply as for the other models. gnomAD hemizygote counts are not
  in the annotation store, so this is a stand-in, not a prevalence-derived cap.

The effective-gate report of a preset run judges the X model on its own
candidate rows: the non-PAR chrX sites that match its patterns for the
proband's sex and pass its rarity and FILTER gates, before any quality gate
(one grouped count over the same pivot the model runs). Of those rows it reads
the roles its gates read: the proband, the father (hemizygous 0 or 2) and the
mother, whose het calls are held to the allele-balance band. A son's father is
judged too, which can only make the report stricter. A blocked X model (no
chrX data, unknown sex, a build conflict) has no pool, and its gates fall back
to the sample's stored rows, as for any model with no candidate rows. A `--strict-missing` run counts what it dropped
from `xlinked` after the run, as for the other models. The female compound
het uses the X model's gates (the father at the male DP floor).

### Phenotype

The patterns are genotype statements. A het daughter row is `female_het`: a
carrier daughter, a manifesting or skewed-XCI heterozygote, or X-linked
dominant. It is relabelled `dominant` only when the pedigree marks the proband
**and** the transmitting parent affected, which only a PED file can say
(`db ped --father/--mother` leave the parents' phenotype unknown). A
hemizygous son of an affected carrier mother stays `recessive`; the candidate's
`parent_affected` says the mother is affected.

### The X guard on the classic models

On sure NPX, `denovo`, `recessive`, `dominant` and `comphet` drop a het father
and, for a male proband, a het proband: both are physically impossible there.
It is on by default; `--no-x-guard` restores the unguarded models, and each
classic model reports `x_guard_excluded`, how many candidates (genes for
comphet) the guard removed. With a proband of unknown sex only the father term
applies. The guard is not applied in the ambiguous bands or in PAR. This
changes counts only for data with chrX calls.

### Reported twice

X de novo candidates are in both `denovo` and `xlinked`; a daughter's X het
candidates are in both `dominant` and `xlinked`; female X compound-het genes
are in both `comphet` (which also covers PAR) and `xlinked.genes`. Do not sum
counts across models.

### Text

```
trio: proband=XSON father=XDAD mother=XMUM
  denovo          6
  recessive       3
  dominant        0
  comphet         0  genes
  xlinked        29  (recessive 18, denovo 11)
```

A sparse ingest prints `xlinked 18  (recessive 18; denovo needs
--keep-reference)`; an unresolved sex `xlinked - (needs proband sex: ...)`.
`--category xlinked` lists the candidates with their mode and pattern, the
sexes and the build with their sources, the X compound-het genes of a
daughter, and an `excluded:` line. Warnings go to stderr.

## Quality gates

Defaults follow common rare-disease practice and are all tunable:

| Flag | Default | Meaning |
|---|---|---|
| `--min-gq` | 20 | genotype quality (≈99% accurate) |
| `--min-dp` | 10 | read depth |
| `--min-ab` / `--max-ab` | 0.25 / 0.75 | het allele balance `ad_alt/(ad_ref+ad_alt)`, expected ≈0.5 |
| `--max-af` | 0.01 | keep variants with the VCF's own `info_AF` at or below this (a site exactly at the threshold is kept; see [below](#cohort-derived-infoaf)) |
| `--gnomad-max-af` | off | additionally drop candidates whose **gnomAD popmax** AF exceeds this; needs `vcfclick annotations load-gnomad`. Variants absent from the loaded gnomAD slice are kept as rare. |
| `--strict-missing` | off | a missing GQ, DP or (for a het call) AD on the proband or a parent counts as a **fail**, not a pass, for each gate that is asked for (`--min-gq` / `--min-dp` above 0, an allele-balance band narrower than 0..1, the parent-allele screen); a field nobody asked about is not held against a call |
| `--pass-only` | off | keep only variants whose VCF `FILTER` is `PASS` or unset (on a VCF that labels no variant otherwise it removes nothing, and says so) |
| `--parent-alt-screen` / `--max-parent-alt-frac` | off / 0.05 | de novo only: a parent's stored 0/0 is trusted only while its alt reads stay under the fraction (two or more alt reads and a higher fraction exclude the site); shows the parents' read counts |
| `--consequence` | off | keep a site with at least one stored consequence entry for its ALT carrying one of these Sequence Ontology terms (a comma list: `stop_gained,frameshift_variant`); see [Consequence gate](#consequence-gate) |
| `--min-impact` | off | keep a site with at least one stored consequence entry for its ALT at this impact or higher (`HIGH`, `MODERATE`, `LOW`, `MODIFIER`) |
| `--require-bound-gates` | off | an error, instead of a warning, when a requested gate cannot bind in this data (see [Presets](PRESETS.md#does-the-gate-actually-bind)) |

`--max-af` filters on the cohort VCF's `info_AF` (often missing on small
cohorts); `--gnomad-max-af` adds a true population-frequency filter from
gnomAD, the defensible way to require a variant be rare in the general
population. Load gnomAD AFs for your regions of interest first:

```bash
# pull a region from the public gnomAD bucket and load it
tabix https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr7.vcf.bgz \
    chr7:117480000-117670000 | bgzip > cftr.gnomad.vcf.gz
vcfclick annotations load-gnomad cftr.gnomad.vcf.gz
vcfclick db trio fam1 --proband CHILD --gnomad-max-af 0.001
```

Gates are lenient on NULL: a VCF lacking `gq`/`dp`/`ad` is not silently
zeroed out — the gate simply doesn't filter on the missing field. (That is
the CLI's rule. The generic `gq >= 20 AND dp >= 10` an SQL query would write
drops those rows instead; to reproduce a `db trio` count by hand, use
`(gq IS NULL OR gq >= 20) AND (dp IS NULL OR dp >= 10)`.)

Whether a gate does anything depends on the data: with no GQ, DP or allele
depths the tolerant gates remove nothing. A run that uses a [filter
preset](PRESETS.md) (`--preset NAME`) says, per gate, whether the field it
reads exists in this data, and the opt-in `--strict-missing` and
`--require-bound-gates` turn that into a refusal. The four built-in presets are
starting points, not validated standards.

### The `--max-af` boundary

`variants.info_AF` is a 32-bit float on chDB and a `REAL` on DuckDB. A site
whose AF is exactly `--max-af` (say `0.01`) is stored as `0.0099999998`.
The gate compares the column with `CAST(--max-af AS REAL)`, so both engines
compare two 32-bit floats: a site **at** the threshold is kept (the gate is
`AF <= --max-af`), a site one printed digit above it (`0.0101`) is dropped,
on both backends. The Python-side gate of `db segregate` rounds both sides
to 32 bits the same way.

### Cohort-derived `INFO/AF`

`--max-af` assumes `INFO/AF` is a *population* frequency. A VCF joint-called
from just the family (GATK-style) instead carries the callset's own
frequency, and a private het in a trio is `1/6 = 0.167`. The default
`--max-af 0.01` would then silently remove every private candidate, which
is most of them.

`db trio` checks for this from the called-genotype counts stored at ingest
(`ac_called / an_called`): if `INFO/AF` equals the cohort's own frequency at
90% or more of at least 20 sites, it is treated as cohort-derived. "Equals"
is relative, to 1% of the cohort's frequency, plus 0.0005 for a frequency
of 0.01 or more (a writer that prints three decimals turns 1/6 into
0.167). It has to be relative: in a cohort of a hundred or more samples
the cohort's own frequency of a rare site is 0.005 or less, and a real
population frequency such as 0.0001 must not be mistaken for it. Then:

- without `--max-af` on the command line (a `--max-af` that a preset supplies
  does not count as typed), the AF gate is **skipped** and a
  `note:` on stderr says so (and points at `--gnomad-max-af`, which is a real
  population frequency);
- with `--max-af` given explicitly, the gate is **applied as asked** and the
  note says it may remove real candidates;
- with `--max-af-x` given explicitly and `--max-af` not, the X model applies
  the typed `--max-af-x` alone (the skipped `--max-af` default does not join
  it), a note says so, and `gates.af_gate_x` is `cohort_derived_suspected`
  while `gates.af_gate` stays `skipped_cohort_derived`.

The outcome is reported as `gates.af_gate` in the JSON (see below):
`applied`, `cohort_derived_suspected` (looks cohort-derived, applied because
`--max-af` was explicit), `skipped_cohort_derived`, or `unavailable` (the
probe could not run: fewer than 20 sites carry `INFO/AF` and called counts,
or the database was ingested before those columns existed; the gate runs as it
always did). The web Trio tab does the same: leave *max AF* blank for the
default and the auto-skip, or enter a value to always apply it.

## Why `--keep-reference` (and the de-novo caveat)

vcfclick's `genotypes` table is **sparse** — only non-reference calls
are stored, so a sample absent at a site is `0/0` (reference) **or**
`./.` (no-call), indistinguishable. De novo means "the child carries a
variant neither parent has," which requires the parents to be
*confidently* hom-reference. Absence alone can't prove that: a no-call
parent is not evidence.

`--keep-reference` additionally stores confident `0/0` calls (gt=0) at
variant sites, while still dropping no-calls and half-calls (`./0`,
`0/.`: a missing allele is never a proven `0/0`). Then de-novo's join
(`f.gt = 0 AND m.gt = 0`) matches only when both parents have a stored
reference call — a no-call or half-called parent has no row, so that site is correctly
**excluded** from de novo rather than falsely reported.

Without `--keep-reference`, `db trio` still runs but de-novo and
dominant return nothing (no stored parent reference rows) and print a
note to re-ingest with the flag. Recessive works either way.

`--keep-reference-samples IDS` stores `0/0` rows for the
listed samples only, which is what a trio inside a large cohort needs. The
check is per trio: a trio runs the 0/0 models when both parents have stored
`0/0` rows, and is blocked (`needs_keep_reference`, count 0) when either
parent has none, so two trios in one database can differ. The JSON key
`keep_reference` stays a boolean and now says whether this trio's parents
are kept. The note names the parents without `0/0` rows. The proband needs
none. On the 3,202-sample chr22 20 to 36.3 Mb slice, `--keep-reference` adds
about 808,600 rows per sample (1.45 billion for all trio members), while
keeping 3 trio members adds 2,434,657 rows (119,352,757 genotype rows against
116,918,100 sparse). `db segregate` applies the same test per sibship, on the
parents only.

The default de novo list is candidate filtering: it reads genotypes, not
their likelihoods. `--denovo-posterior` adds a likelihood-based score.

### De novo posterior

`db trio --denovo-posterior` adds `denovo_posterior` (0 to 1, or `null`) to
each de novo candidate, and `--min-denovo-posterior P` keeps only candidates
with `denovo_posterior >= P`. The score is P(de novo | PL of child, father,
mother), the trio model of DeNovoGear and GATK PossibleDeNovo:

- Parent genotypes follow Hardy-Weinberg at the alt allele frequency `q`.
- A parent passes an alt allele with probability 1e-8 (0/0), 0.5 (0/1) or
  1 - 1e-8 (1/1). The mutation rate is fixed.
- Each sample's genotype likelihood is 10^(-PL/10).
- The posterior is the share of the joint probability in which a homozygous
  parent passes the other allele (a mutation).

`q` is INFO/AF, else the cohort's own `ac_called / an_called`, held to
[1e-6, 0.5]. A variant with neither gets 1e-6.

A site where the child or a parent has no PL gets `null`, the document gains
a `denovo_posterior` block (`candidates_without_pl`, `warning`) and the text
run prints a `WARNING` line. Under `--min-denovo-posterior` such a candidate is
kept, since the gate cannot judge it. PL is stored in `pl_ref_ref`,
`pl_ref_alt`, `pl_alt_alt` at ingest, with no flag. A parent's PL is read from
its stored 0/0 row, so the posterior needs `--keep-reference` like the model
itself. Example: both parents PL `0,60,600`, child PL `600,0,600`, AF 0.001
gives 0.909; with the father at `0,6,60` it falls to 7.95e-5.

The score is a prior-weighted summary of three PL triples. It does not model
mapping artefacts, low-level mosaicism or a miscalled parent, and the fixed
rate suits germline single-nucleotide sites only.

## Mosaic de novo

`db trio --category mosaic` lists post-zygotic (mosaic) de novo candidates:
a proband het call whose allele balance is too low for the de novo model,
with two parents that show no alt read. It is opt-in. `--category all` runs
it only with `--mosaic`, and a run without `mosaic` in the category and
without `--mosaic` prints and returns exactly what it did before.

```bash
vcfclick db trio fam --proband P --category mosaic
vcfclick db trio fam --proband P --mosaic            # every model, mosaic included
vcfclick db trio fam --proband P --preset mosaic-screen
```

**Expect false positives.** Low-allele-fraction calls from a diploid caller
are mostly artefacts: mapping errors in paralogous or low-complexity
sequence, strand-specific errors, contamination. vcfclick has no
mappability, segmental-duplication or repeat mask. Treat the list as
candidates to confirm by deep amplicon sequencing or ddPCR.

### The partition with de novo

The model reads the de novo allele balance with the same expression, so a
het call sits in de novo or in mosaic, never both:

| Model | Proband allele balance |
|---|---|
| `denovo` | `--min-ab` ≤ AB ≤ `--max-ab` |
| `mosaic` | `--mosaic-min-ab` ≤ AB < ceiling |

The ceiling is `--min-ab` (0.25 by default). `--mosaic-max-ab` lowers it;
a value above `--min-ab` is capped at `--min-ab`. A window that is empty
(`--mosaic-min-ab` at or above the ceiling) is a usage error, but only when
the mosaic model runs. Lowering `--min-ab` instead does not find mosaics: at
0.10 the de novo list also takes chrX and chrM calls, calls with 4 alt reads
and calls whose parents have no allele depths, all of which the mosaic gates
refuse.

### Gates

| Option | Default | Gate |
|---|---|---|
| `--mosaic-min-ab` | 0.05 | lowest proband AB (inclusive) |
| `--mosaic-max-ab` | `--min-ab` | AB ceiling (exclusive), capped at `--min-ab` |
| `--mosaic-min-dp` | 30 | proband depth, ref + alt allele depths |
| `--mosaic-min-alt` | 5 | proband alt reads |
| `--mosaic-min-gq` | 0 | proband GQ (a call without GQ passes) |
| `--mosaic-parent-max-alt` | 0 | alt reads in each parent's 0/0 |
| `--mosaic-parent-min-dp` | 20 | depth of each parent's 0/0 |
| `--mosaic-parent-evidence` | `ad` | `ad`: both parents' 0/0 carry allele depths; `any`: a 0/0 without them is accepted |

The proband call is a het (GT 0/1) on chr1-22 (or 1-22), and on chrX
with `--mosaic-chrx` (see [chrX](#chrx---mosaic-chrx)). The parents are
stored 0/0 calls, so the model needs `--keep-reference` like de novo, and
`--min-gq` applies to them. The shared gates apply as for de novo:
`--max-af`, `--gnomad-max-af`, `--pass-only`, `--consequence` /
`--min-impact`, and `--genes` / `--region` scopes.

The model ignores `--min-dp` and `--max-ab`. The gate report of a run that
selects only `mosaic` marks both `gate_not_applicable` (bound false, never a
refusal), so `--require-bound-gates` does not count them as enforced.
`--min-gq` is judged on the parents' 0/0 rows only.

The proband GQ gate is off by default because a caller's GQ for a 10% call
is low by construction: the call is only a weak het. A candidate with GQ or
PL(0/0) under 10 carries the `low_gq` warning instead.

Under `--mosaic-parent-evidence any` a parent's 0/0 from a gVCF reference
block (no allele depths) is accepted on its DP. Such a candidate carries
`parent_alt_unchecked`, and the model's caveats say that a block's depth is
a minimum, not proof that no alt read was seen.

### Blocked

A model that cannot run reports `blocked: true` and a `blocked_reason`, with
a note on stderr and zero candidates. The checks run in this order:

| `blocked_reason` | Meaning |
|---|---|
| `needs_parents` | the trio has no two parents (a duo) |
| `needs_keep_reference` | a parent has no stored 0/0 calls (ingested without `--keep-reference`) |
| `needs_ad` | no proband call carries allele depths |
| `no_autosomes` | no proband call on chr1-22 (with `--mosaic-chrx`: on chr1-22 or chrX) |
| `needs_parent_ad` | under `ad`: a parent has no autosomal 0/0 call with allele depths (reference blocks `0/0:.:.`); with `--mosaic-chrx` a chrX 0/0 call counts too |

The GIAB trio of the validation below is `needs_parent_ad`: its parents'
0/0 calls come from reference blocks without AD. With
`--mosaic-parent-evidence any` it runs and finds no candidates, so GIAB
cannot exercise this model at its defaults.

### Output

The JSON document gains `models.mosaic` with `count`, `blocked`,
`blocked_reason`, `truncated`, `params` (the resolved gates and the
constants the warnings use), `caveats`, `qc` and `candidates`. Each
candidate has the de novo keys plus:

| Key | Meaning |
|---|---|
| `ab` | proband alt reads / (ref + alt reads) |
| `est_cell_fraction` | min(1, 2·AB), assuming a heterozygous mosaic |
| `alt_reads`, `depth` | proband read counts |
| `father_alt_reads`, `mother_alt_reads`, `father_depth`, `mother_depth` | parent read counts (null without allele depths) |
| `parent_ab_max` | one-sided 95% upper bound on a parent's alt fraction, the worse parent (Clopper-Pearson) |
| `p_het` | P(alt reads ≤ observed) under a germline het with p = 0.45 (binomial) |
| `proband_gq`, `pl_ref` | proband GQ and PL of 0/0 |
| `siblings` | full siblings that carry the alt: sample, gt, alt reads, depth, AB |
| `warnings` | in this order: `low_gq`, `strand_bias`, `indel`, `weak_parent_evidence`, `parent_alt_unchecked`, `consistent_with_het`, `sibling_germline`, `sibling_low_af`, `multiallelic_locus`, `chip_gene` |

The warnings are flags, not gates:

- `strand_bias`: two-sided Fisher test on ADF / ADR below 0.05.
- `weak_parent_evidence`: `parent_ab_max` above 0.10 (a parent depth of 20
  with no alt read bounds the fraction at 0.139 only).
- `consistent_with_het`: `p_het` of 0.05 or more.
- `sibling_germline`: a full sibling carries the variant as a germline-looking
  call (hom-alt, or a het at `--min-ab` or above): contamination or a missed
  parental call. `sibling_low_af`: a sibling carries it below `--min-ab`.
- `multiallelic_locus`: another alt allele at the same position.
- `chip_gene`: the variant is in a clonal-hematopoiesis gene (DNMT3A, TET2,
  ASXL1, JAK2, PPM1D, TP53, SF3B1, SRSF2; uncurated list, needs gene
  annotations).

`p_het` is an idealised screening score with no overdispersion. A small
value says the reads fit a germline het badly; it is not strong evidence of
mosaicism.

`qc` covers the whole list before any `--limit`: `candidate_count`, an
`ab_histogram` over the window in 0.05 bins, `ab_mode`,
`sibling_germline_fraction`, `contamination_suspected` and `diagnostics`
(`dropped_by_af`, `af_cohort_singletons`, `dropped_by_parent_evidence`: the
candidates each gate removed).

The text listing prints one line per candidate with AB, estimated cell
fraction, alt / depth, the parents' alt reads, `parent_ab_max` and the
warnings, then a `qc:` line. The summary line of `--category all --mosaic`
reads `mosaic N (low-AF, expect false positives)`.

### Contamination and other checks

`contamination_suspected` is true, with a caveat first in `caveats` and a
`warning: contamination_suspected` line on stderr, when:

- 30 or more candidates fall in one 0.05-wide AB window and hold half the
  list (a contaminating or swapped sample gives a cluster at its fraction),
- or the list has 500 or more candidates,
- or 5 or more candidates, and 30% or more of the list, are a
  germline-looking call in a sibling.

The rule is advisory. Confirm parentage (`db relatedness`) and check
contamination with a dedicated tool such as VerifyBamID.

The `--max-af` gate reads INFO/AF. When a candidate removed by it has an
INFO/AF equal to 1/(2N) for the ingest's N samples, the AF is likely the
cohort's own and `af_cohort_singletons` counts it; the caveats then advise
`--max-af 1` with `--gnomad-max-af`. vcfclick does not change the gate on
its own.

### chrX (`--mosaic-chrx`)

`--mosaic-chrx` extends the model to chrX. It is off by default; without it
the SQL, the rows and the document are what they were. It changes nothing
unless the mosaic model runs (`--category mosaic`, or `--mosaic`), and the
built-in `mosaic-screen` (revision 1) does not set it.

```bash
vcfclick db trio fam --proband P --category mosaic --mosaic-chrx
```

The regions come from `--build` and the chrX data as for the X-linked model
([Chromosome X](#chromosome-x)); the proband's sex from the pedigree and chrX,
as cli/sex.py resolves it.

| Region, proband | Read as | Proband call | Parents |
|---|---|---|---|
| autosome, any sex | diploid | het (gt 1), `--mosaic-min-ab` ≤ AB < ceiling | both 0/0 with read evidence |
| PAR, any sex | diploid | the same | both |
| NPX, female | diploid | the same | both |
| NPX, male | hemizygous | stored gt 1 or gt 2, `--mosaic-min-ab` ≤ AB ≤ `--mosaic-male-max-ab` (0.8); under `--no-x-guard` a gt 1 call below the ceiling | the mother's 0/0 with read evidence; the father is annotated only (`father_flag`), with or without a stored row |
| NPX, unknown or conflicting sex | skipped | | |
| an unknown build's ambiguous bands | skipped | | |

A germline hemizygous call has AB near 1.0, so the male ceiling sits below
it. A son's X is his mother's: her 0/0 is the evidence, and `--min-gq`,
`--mosaic-parent-max-alt` and `--mosaic-parent-min-dp` apply to her alone.
The father is annotated (`father_flag`), never a filter. A father with
no stored row at the site (a no-call `.`, kept in `missing_genotypes`, or
no row at all) does not drop it: the candidate reads `father_gt` -1, null
`father_alt_reads` and `father_depth`, and `father_flag` `no_call`. His
row is still required on the autosomes and PAR, where both parents are
read. The effective-gate report still judges
`--min-gq` on both parents' 0/0 rows, as for the autosomes.

The sex is unknown when the pedigree gives none and chrX does not decide it.
It is conflicting when the pedigree and a confident chrX call disagree, or
the chrX het fraction and X transmission do. The X-linked model keeps the
pedigree sex in the first case; this model skips NPX in both.

Each candidate gains three keys:

| Key | Meaning |
|---|---|
| `region` | `autosome`, `PAR` or `NPX` |
| `ploidy_model` | `diploid`, or `hemizygous` for a male proband's NPX call |
| `father_flag` | on a hemizygous call, the father's call: `hemizygous_alt` (gt 2), `anomalous_het` (gt 1) or `no_call` (no stored row, `father_gt` -1); null otherwise |

On a hemizygous call `est_cell_fraction` is AB (the germline fraction is
1.0, against 0.5 for a het), `p_het` is the binomial P(alt reads ≤ observed)
under a germline hemizygous call with p = 0.9 (the het's 0.45 with the same
reference skew), and `parent_ab_max`, `weak_parent_evidence` and
`parent_alt_unchecked` read the mother only. The warning keeps its name,
`consistent_with_het`: on a hemizygous call it means the reads fit a
germline hemizygous call.

`params` gains `chrx: true`, `male_max_ab` and `hemizygous_null_p` (0.9), and
`autosomes_only` turns false. The model block gains `chrx` (null when the
model is blocked):

| Key | Meaning |
|---|---|
| `build`, `build_source` | the NPX intervals' build and where it came from (null without chrX data) |
| `proband_sex` | the sex the model read; null when unknown or conflicting |
| `regions` | candidates per region (`autosome`, `PAR`, `NPX`), before any `--limit` |
| `skipped` | proband non-reference calls not read, in the scope: `sex_unknown` (NPX, sex unknown or conflicting), `ambiguous_band` (an unknown build's bands) |
| `father_no_call` | candidates whose father has no stored row at the site (`father_flag` `no_call`), before any `--limit` |

For a male proband the `ab_histogram` runs up to `--mosaic-male-max-ab`.
The text listing adds `region=<region>/<ploidy_model>` (and
`father=<father_flag>`) to each line and a `chrx:` line after `qc:`
(regions, skipped counts, `father no_call` count).

A low-AB male het on NPX can be listed here and is also counted by the
X-linked model as an artefact (`context.excluded.male_het_calls`). The two
read the same call differently: the X-linked model looks for germline
hemizygous calls, this model for a post-zygotic one. That counter does not
change with `--mosaic-chrx`.

A male NPX call is in the de novo list or here, not both, for a gt 1 call.
The X guard (on by default) drops a male proband's gt 1 on NPX from de
novo, so this model reads gt 1 up to `--mosaic-male-max-ab`. Under
`--no-x-guard` de novo keeps those calls in its `--min-ab`/`--max-ab` band,
so this model reads gt 1 below the ceiling, as on the autosomes. A male NPX
call stored gt 2 with a low AB can be in both lists: de novo reads gt 2
without an AB band.

`skipped` counts every proband non-reference call in the skipped region,
before the model's depth, AB and parent gates: it is an upper bound on the
candidates lost, usually far above it.

`--max-af` applies on chrX as on the autosomes; the X-linked model's
`--max-af-x` is not read.

### `--mosaic` on the de novo model

With `--mosaic`, each de novo candidate also gains `ab`, `alt_reads`,
`depth`, `p_het` (null without allele depths), `siblings` and `warnings`:
`skewed_het` (`p_het` below 0.01, a het whose reads fit a germline het
badly) and `shared_with_sibling` (a sibling carries it: the pattern of
parental gonadal mosaicism). The other models are unchanged.

### Blind spots

- Autosomes only by default. chrX is read with `--mosaic-chrx`; chrY and
  chrM are never read.
- A caller that emits 0/0 below about 10% allele fraction never stores a
  het there; the model cannot see those variants. No search of sub-threshold
  0/0 calls is made.
- Parental blood reads do not exclude parental gonadal mosaicism.
- Mosaic fraction differs between tissues. The model is meant for
  primary-tissue trios (e.g. pediatric blood), not adult blood (clonal
  hematopoiesis) or cell lines.
- ACMG PS2 / PM6 assume a germline de novo event; applying them to a mosaic
  call is the curator's decision.
- Phenotype ranking (`--hpo`) is not applied to mosaic rows.

## Validation against the GIAB benchmark trio

The inheritance models are tested against **real** genotypes from the
Genome in a Bottle Ashkenazi trio — HG002 (son), HG003 (father), HG004
(mother) — taken from the NIST v4.2.1 GRCh38 small-variant benchmark, not
hand-built fixtures. In a CFTR slice the benchmark genotypes reproduce
every model: two recessive sites (proband hom-alt, both parents het), a
paternal-origin and maternal-origin het that together make CFTR a
compound-het candidate gene, and no de novo. The golden fixture
(`tests/fixtures/giab/cftr_trio.vcf.gz`) records its GIAB source URLs in
the header.

De novo is validated harder, against an **independent** truth: GIAB's
high-confidence BED. A one-time scan of a 5 Mb chr20 region found HG002
carries 50 variants absent from both parents (naive de novos), but only
**4** have both parents confidently hom-ref per the BED; the other 46
have a no-call parent. The checked-in test exercises a representative
7-site subset — vcfclick's `--keep-reference` de novo recovers exactly
the 4 confident sites and excludes the 3 sampled no-call sites, and
`bcftools +mendelian2` independently flags the same 4. See
[Validation](VALIDATION.md).

## Families, generations and probands

A pedigree can hold several families, and a family can span generations:
a child's parents may have parents of their own in the pedigree. Each
individual is one row of `pedigree` (`family_id`, `father_id`, `mother_id`,
`sex`, `affected`); `0` means no parent declared. Every individual and
every named parent must be a sample ingested under the same `ingest_id`.
Each proband is analysed as its own trio against its own parents, so a de
novo call in one sibling and not the other is the expected picture. What the
siblings share, and what the unaffected ones rule out, is
[`db segregate`](#sibling-segregation).

### Declaring a family without a PED file

```bash
# a trio, or siblings who share the same parents
vcfclick db ped fam1 --proband SIB1 --proband SIB2 --father DAD --mother MUM

# grandparents, an unaffected sibling and an affected half sibling, in a
# named family
vcfclick db ped fam1 --family famA --proband C1 --father F --mother M \
    --parents F=PGF,PGM --parents C2=F,M --parents H1=F,M2 \
    --unaffected C2 --affected H1 --sex C1=male
```

| Flag | Meaning |
|---|---|
| `--proband S` | an affected child of `--father` and `--mother` (repeatable) |
| `--father F`, `--mother M` | the parents of the probands; `0` for a parent that is not known (a *duo*), never both |
| `--family FID` | the family every listed sample joins (default `fam1`) |
| `--parents CHILD=F,M` | the parents of any other member, for grandparents and half siblings (repeatable; `0` for an unknown side) |
| `--affected S`, `--unaffected S`, `--unknown S` | set the phenotype of any listed sample (repeatable) |
| `--sex ID=male\|female\|unknown` | set the sex of any listed sample (repeatable); `--proband-sex` does the same for a single proband |
| `--merge` | change only the people this call names and keep everybody else as stored (see below) |

Probands are stored as affected and **everyone else as unknown**, parents
included: a parent's status is an assertion (it decides reduced
penetrance), so only a PED file or an explicit `--affected`/`--unaffected`
makes one. A father is stored male and a mother female unless `--sex` says
otherwise (reported as a warning). A PED file carries each individual's sex
and phenotype itself. (Under `--merge`, these are what a person who is not
stored yet gets; someone already stored keeps what is stored unless a flag
says otherwise.)

Everything is checked before the stored pedigree is touched: a sample that is
not in the cohort, an individual who is their own parent, a cycle of
ancestors, a parent in a different family, or a sample moving to another
family under `--merge` is refused, and nothing is changed. The error names
the family it is in. Under `--merge` only a problem the call would *introduce*
refuses it: a cycle that an earlier vcfclick let into another family (or
into this one, somewhere the call does not touch) is reported as a `warning:`
and left as it is, so one broken family does not make the rest unreadable
to edit; `db families` lists what is wrong.

### Replacing and merging

A PED file is a whole pedigree: loading one replaces what is stored for the
`ingest_id`. The flags describe **a few people** of one family, so `db ped`
treats them more carefully:

- `--merge` with flags rewrites **only the people the flags name**, and only
  what the flags say about them. Everybody else, in the same family or
  another, stays exactly as stored. A person the flags name without saying
  more (a father given only by `--father`) keeps their own parents, sex and
  phenotype, so `--family famA --merge --proband C1 --father F --mother M`
  on a family of 13 rewrites C1, F and M as they were and changes nothing.
  What the flags do say wins: the proband's parents, `--parents`,
  `--affected`/`--unaffected`/`--unknown`, `--sex`. Those last flags may also
  name a person who is stored but not otherwise in the call
  (`--unaffected K2`), to change just that. A sample that is stored in one
  family cannot join another this way; a person cannot be removed with flags
  either (use a PED file).
- `--merge` with a PED file replaces the families the file lists **as
  wholes** and keeps every other family. A member of such a family that the
  file does not list is removed, and `db ped` says so
  (`removed from famB: K2, XB`).
- Without `--merge`, a flag call that would delete individuals it does not
  name **fails** and says which, and what to add (`--family FID --merge`
  when the samples it names already live in one family). The desktop apps
  show nothing from a call that succeeds, so a quiet replace would lose
  people without anyone noticing. There is no exception for a small family:
  an unaffected sibling the call does not name is as protected as a
  grandparent, and so is the stored proband when a call names another one.
  To change the people a call names, add `--merge`; to replace everything on
  purpose, load a PED file. A call that names every stored individual
  replaces them and removes nobody.
- When a flag call does replace the stored phenotype of an individual that was
  marked affected or unaffected with a different one it was not asked for
  (probands default to affected, others to unknown), a `warning:` on stderr
  names them.

### Probands and `db families`

A **proband** is an analysable child, that is a child with both parents
declared and in the data (a trio), who is **not marked unaffected** and who
**either has no children of their own or is affected**. Two consequences: in
a three-generation family the parents in the middle are trios but not
probands unless they are affected, and a child marked unaffected (a healthy
sibling) is not a proband. One rule is used everywhere: `db families`,
`db trio` without `--proband`, and the proband list of the web UI.

```bash
vcfclick db families fam1                  # text
vcfclick db families fam1 --format json    # what other programs read
```

`db families` is read-only. It lists each family's members by generation
(founders are generation 0), the probands, every trio with its siblings and
why a child is not a proband, and any problem it finds in the pedigree: an
error (a cycle, a parent in another family, an individual as their own
parent), a warning (a father recorded as female, an individual that is not a
sample in the data) or an info (a duo). It reads tolerantly, so a pedigree
that an older vcfclick let in is described, not refused, and the command exits
0 either way. JSON shape:

```json
{"ingest_id": "i1",
 "families": [{"family_id": "famA",
               "members": [{"sample_id": "C1", "family_id": "famA", "father": "F",
                            "mother": "M", "sex": "male", "affected": "affected",
                            "genotyped": true, "generation": 2}],
               "probands": ["C1"],
               "trios": [{"child": "C1", "father": "F", "mother": "M",
                          "kind": "trio", "is_proband": true,
                          "siblings": [{"sample": "C2", "kind": "full"}]}]}],
 "problems": [{"family_id": "famA", "level": "info", "code": "duo",
               "message": "..."}]}
```

`sex`, `affected`, `father`, `mother` and `generation` are `null` when unknown
(a member on or below a cycle has no generation). `problems[].code` is one of
`cycle`, `self_parent`, `same_parent`, `cross_family_parent`, `parent_sex`,
`not_genotyped`, `parent_without_row` or `duo`.

### Running `db trio` over a family

```bash
vcfclick db trio fam1                      # the probands of every family
vcfclick db trio fam1 --family famB        # the probands of one family
vcfclick db trio fam1 --all-trios          # every child with both parents declared
vcfclick db trio fam1 --proband SIB2       # one
```

Reports are ordered by family and then sample id; with more than one family
the text output names the family above each trio. A note on stderr lists the
children that are not probands (and why) and the duos that were skipped, and
points at `--all-trios`. `--family` and `--all-trios` cannot be combined with
`--proband`. If a family has trios but no proband (every child is marked
unaffected, say) the error says so and names `--all-trios`.

Before probands were defined, `db trio` without `--proband` ran every child
with both parents declared. A PED file with an unaffected sibling, or with a
middle generation, now gets fewer reports by default, and `--all-trios`
restores the old set. A one-generation family whose children are not marked
unaffected gets exactly the output it always did.

### Siblings

Siblings share a declared parent: **full** siblings share both,
**half** siblings one (`half_paternal` or `half_maternal`). Each trio of a
`db trio --format json` document carries its siblings (see below), so a
consumer reading shared candidates across reports knows who is related how.
A half sibling is evidence about a variant only if it is a child of the
parent the variant came from; a half sibling who lacks the allele says nothing
about an allele from the other parent.

### Duos

A child with one parent declared (`--father 0`, or a PED row with a `0`
parent) is a **duo**. It is stored, shown by `db families` (`kind: "duo"`, an
`info` problem) and not offered as a proband. `db trio` skips duos without
`--proband` and says so; naming one with `--proband` analyses it.

On a duo, `denovo`, `recessive` and `dominant` read the one sequenced parent
and report the other parent's genotype (`father_gt` or `mother_gt`) as `null`
(`.` in text). The missing parent cannot be checked, so the hits are weaker
than a trio's:

| Model | Duo rule (P = the sequenced parent) | What stays unproven |
|---|---|---|
| `denovo` | proband carries, P is 0/0 | the other parent may carry it, so the hit is only a possible de novo |
| `recessive` | proband hom-alt, P het | the other parent's allele is assumed |
| `dominant` | proband het, P carries | the other parent is not shown hom-ref |

`comphet` needs both parents to give each allele an origin: `--category all`
leaves it out with a note, `--category comphet` is refused. `xlinked` reports
`blocked_reason: "needs_parents"`. The quality gates (GQ, DP, allele balance,
`--parent-alt-screen`) judge the proband and P only. A pedigree that declares a
parent who is not a sample in the data is not a duo; it runs as a trio and
finds nothing.

### Parentage

`db trio --parentage check` tests each declared parent before the models
run. Per edge (proband, parent) it counts, over the sites where both are
called, the heterozygous sites of each, the sites where both are
heterozygous and the opposite-homozygote sites (IBS0), in one grouped SQL
query per trio, and computes the KING-robust kinship of `db relatedness`
from them. The markers are `db relatedness`'s defaults: autosomal A/C/G/T
SNVs, FILTER PASS or unset, cohort MAF >= 0.01. On those sites the kinship,
IBS0 and site count equal `db relatedness`'s numbers for the pair.

| Status | Rule |
|---|---|
| `ok` | IBS0 fraction below 0.005, kinship above 0.0884 and at most 0.354, markers from 10 or more autosomes |
| `fail` | anything else: unrelated, second or third degree, full siblings (IBS0 too high), a duplicate sample (kinship above 0.354) |
| `not_evaluable` | the proband or parent has no genotypes, fewer than 1,000 marker SNVs or a span under 10 Mb, fewer than 20 heterozygous sites for the pair, or an edge that meets the `ok` rule with markers from fewer than 10 autosomes |

IBS0 decides: a parent shares an allele with the child at every site, so
only genotype errors and deletions give it opposite homozygotes. A full
sibling has about a quarter of an unrelated pair's IBS0, a second-degree
relative about half. The kinship floor is the second-degree cut (0.0884),
not the first-degree cut of `db relatedness` (0.177): over one 16 Mb region
of chr22 a true parent's KING-robust kinship ranged from 0.142 to 0.304 on
the 20 1000 Genomes trios of [VALIDATION.md](VALIDATION.md#parentage), so
`relationship`, KING's reading of the same numbers, can say `second-degree`
on an `ok` edge.

Over fewer than 10 autosomes a full sibling can share an allele at every
site and read as a parent. There an edge that meets the rule is
`not_evaluable`, its `reason` and the block's `warning` say why, and
`parent_rule: true` keeps the rule's verdict (`false` for an edge that does
not meet it, `null` when there are no numbers to judge). A `fail` stays a
`fail`. A duo has one edge. `--parentage require` exits with an error
naming each edge that is not `ok` (a `fail` or a `not_evaluable`), so
nothing is reported for a trio whose parentage is not confirmed; with
several probands, one such trio refuses the run.

The JSON document gains a top-level `parentage` object (absent without the
flag). On the one-chromosome slice of VALIDATION.md:

```json
"parentage": {
  "mode": "check",
  "status": "not_evaluable",
  "edges": [
    {"parent": "FATHER", "role": "father", "status": "not_evaluable",
     "kinship": 0.2483, "ibs0": 0.00061, "n_sites": 83285,
     "relationship": "parent-child", "parent_rule": true,
     "reason": "markers come from 1 autosome (fewer than 10): a full sibling can read as parent-child there"},
    {"parent": "MOTHER", "role": "mother", "status": "not_evaluable", ...}
  ],
  "markers": {"snvs": "acgt", "autosomes_only": true, "pass_only": true,
              "min_maf": 0.01, "sites": 83831, "span_bp": 16299655,
              "autosomes": 1},
  "warning": "markers come from 1 autosome (fewer than 10): a full sibling can read as parent-child there"
}
```

Over 10 or more autosomes the same edges read `"status": "ok"` with
`"reason": null`, and `warning` is null.

`status` is the worst edge: `fail` over `not_evaluable` over `ok`. The text
output prints one `parentage:` line under `trio:`.

The counts are cached per edge in `<db>/cache/parentage.json` (the
database directory, no table), keyed by the ingest_id, the pair, the marker
rules and a fingerprint of the ingestion: each sample's ingest time,
reference mode and genotype row count, and the marker site count. A
re-ingest under the same `--ingest-id` changes the fingerprint and misses
the cache (the ingest time has whole-second resolution: a re-ingest of the
same rows within the same second would hit). A cache file that cannot be
read or has another shape is ignored and rewritten. Deleting the file is
always safe.

### Grandparent lineage

`db trio --lineage` labels each dominant candidate, and each allele of a
compound-het gene, with the grandparent it came through. It needs the
grandparents declared in the pedigree (`db ped --parents F=PGF,PGM`, or a PED
row for the parent) and sequenced in the same ingestion, and stored 0/0 rows
(`--keep-reference`). It is off by default; a run without it prints what it
always did.

```bash
vcfclick db trio fam1 --proband C1 --lineage
vcfclick db trio fam1 --proband C1 --lineage --format json
```

The candidate's parent X is the one who carries it (`father_gt` or
`mother_gt` above 0). Each of X's parents is read at the site as one class:

| Class | Rule |
|---|---|
| zero | a stored 0/0 with GQ >= `--lineage-min-gq` (30) and DP >= `--lineage-min-dp` (20), both present, and no alt read (`ad_alt` 0 or absent) |
| carrier | a stored 0/1 or 1/1 that passes the run's `--min-gq` / `--min-dp` (a missing value passes); a 0/1 with allele depths must sit inside `--min-ab`..`--max-ab` |
| unknown | anything else, with a reason: `no_call` (no stored row), `weak_reference` (a 0/0 under the zero gate, or with alt reads), `low_quality_carrier`, `low_ab_carrier`, `low_mq` (a recorded MQ under 40), `not_sequenced` |

The zero gate is stricter than the variant gate because tens of true new
mutations per genome sit among thousands of inherited candidates: one missed
grandparent call in a few hundred would outnumber them. The absence of a row
is never proof of 0/0, even where the sparse store could say so, because only
a stored row carries GQ, DP and AD.

| X | Grandparents | Status |
|---|---|---|
| any | both unknown | `unknown` (`grandparents_unknown`) |
| 0/1 | one carrier, the other zero | `confirmed`, that grandparent |
| 0/1 | a 1/1 carrier (it must have passed the alt) | `confirmed`, that grandparent; both 1/1 is `inconsistent` |
| 0/1 | both zero | `arose_in_parent_candidate` |
| 0/1 | otherwise | `ambiguous`, with the origins left in `candidates` (a grandparent, or `arose_in_parent`) |
| 1/1 | either zero | `inconsistent`, `note: deletion_or_upd_possible` |
| 1/1 | both carriers | `confirmed`, `grandparent: both` |
| 1/1 | otherwise | `ambiguous`, with the verified `carriers` |

Before that rule, in order: a candidate off the autosomes (chrX, chrY, chrM)
is `unknown` (`sex_chromosome`); every candidate is `unknown`
(`parentage_suspect`) when the proband's own trio fails the Mendelian-error
check below; a side without a sequenced grandparent is `unknown`
(`no_grandparents`); in a duo every candidate is `unknown`
(`other_parent_absent`: the duo models never read the absent parent, who may
have transmitted the allele, so no grandparent is credited); a side where X or a grandparent has no stored 0/0 rows
is `unknown` (`needs_keep_reference`); a side whose own trio (X; grandfather,
grandmother) fails the check is `unknown` (`parentage_suspect`). X's own 0/1
outside the allele-balance band adds `possible_parental_mosaic: true`.

**The Mendelian-error check.** For the proband's trio and each parent's trio,
over the autosomal sites where every member has a stored call (0/0, 0/1 or
1/1) passing the run's GQ / DP gate and one of them carries the alt, it counts
the sites no transmission explains: a carrier child of two 0/0 parents, a 0/0
child of a 1/1 parent, a 1/1 child of a 0/0 parent, a 0/1 child of two 1/1
parents (the autosomal rules of `bcftools +mendelian2`). `ok` below 2%, `warn`
from 2%, `suspect` from 5% with at least 10 errors, `insufficient` under 100
informative sites, `unverified` when a member has no stored 0/0 rows. A true
trio sits near 0.1-0.5% (new mutations plus genotyping errors); a wrong parent
gives tens of percent. The cuts are this feature's choice, not published
values. This check is separate from `--parentage` (KING-robust kinship, above)
and works on a gene panel where kinship cannot be judged.

**What the labels are not.** A trio already gives the parent of origin and
the cis / trans phase of a compound het; lineage does not change either. It
checks the transmission chain one generation up and offers a candidate
germline origin. It is never de novo evidence (PS2/PM6) or in-trans evidence
(PM3): those need confirmed parentage and review. `db evidence --acmg`,
`db rank` and the web and MCP trio routes do not compute or read it; when a
preset sets `lineage`, the web `/api/trio` answer and the MCP `resolve_preset`
answer carry a `note` saying no label was computed.
`arose_in_parent_candidate` is expected in the tens per genome; hundreds point
to grandparent call quality or a parentage problem.

JSON (additive; `models` keeps its keys). A dominant candidate gains
`lineage` when the proband has at least one sequenced grandparent:

```json
"lineage": {"parent": "paternal", "status": "confirmed",
            "grandparent": "paternal_grandfather", "sample": "PGF",
            "reason": null}
```

`candidates` appears on `ambiguous`, `carriers` on an `ambiguous` 1/1 parent,
`note` on an `inconsistent` 1/1 parent, `possible_parental_mosaic` only when
true. Each compound-het allele gains the same object and each gene a
`lineage_status`: `confirmed` when every allele is, else the first of
`inconsistent`, `arose_in_parent_candidate`, `ambiguous`, `unknown` that an
allele has. A gene whose status is `arose_in_parent_candidate` is still an
in-trans pair. `models.dominant` and `models.comphet` gain
`lineage: {enabled, reason, summary, note}` (`reason`: `no_grandparents`,
`parentage_suspect`, `other_parent_absent`, `needs_keep_reference` or null; `summary`: the count of
each status over every candidate, not only the listed ones). The document
gains `lineage: {grandparents, links, note}`, one link per checked trio
(`child`, `father`, `mother`, `n_informative`, `n_errors`, `rate`,
`verdict`, `reason`), and `gates` gains `lineage_min_gq` and
`lineage_min_dp`. Text: a `lineage=...` suffix on each line of
`--category dominant`, and after the counts one `lineage (dominant):` and one
`lineage (comphet alleles):` line of status counts, a `lineage parentage:`
line per link and the note above.

`lineage`, `lineage_min_gq` and `lineage_min_dp` are preset keys. None of
them narrows a run. Because every registered key is resolved, a `db trio --preset NAME
--format json` run without `--lineage` now lists these three keys under
`preset.resolved` (`from: default`); nothing else in that document changes.

### Older databases

A database that predates the pedigree table says `no pedigree loaded` (from
`db families`, `db trio` and the web UI) instead of failing in SQL.

## Sibling segregation

`db trio` reads one proband against its parents. `db segregate` reads a
**sibship**, the children of one family with the same declared father and
mother, and asks, for each model, which variants every affected child carries
and no unaffected child contradicts.

`db trio --affected-only` does not exist: `db trio` without `--proband` already
skips unaffected children, and `--all-trios` restores them. A preset category
that lists `xlinked` (rare-recessive) runs the [X-linked model](#x-linked-in-a-sibship)
here too. Text output marks a listing cut by `--limit`.

```bash
vcfclick db ped fam1 fam1.ped            # S1 S2 affected, S3 S4 unaffected, S5 unknown
vcfclick db segregate fam1               # a count per model
vcfclick db segregate fam1 --category dominant --allow-unresolved
vcfclick db segregate fam1 --format json
```

A sibship needs two or more children, both parents in the data and at least
one affected child; fewer is a trio, and the error points at `db trio`. A
child's phenotype is affected, unaffected or unknown (`db ped --unknown`);
unknown children are shown and never constrain a model. Half siblings are
separate sibships, chosen with `--father` and `--mother`. At most 12 children.

### Member states

Every member (father, mother, each child) gets one state at a candidate site.
The candidate sites are the union of every affected child's alt rows, ungated,
so a result does not depend on the order of the children or on one child's
quality.

| state | meaning |
|---|---|
| `hom_ref` | a stored 0/0 that passes the gates (`--keep-reference` ingest) |
| `het`, `hom_alt` | a stored row that passes the gates |
| `absent_called` | no row anywhere, and the site's call accounting is complete (`variants.n_called` + samples with a `missing_genotypes` row = `ingestions.n_samples`): called, no ALT, but no GQ or DP evidence |
| `no_call` | a `missing_genotypes` row |
| `low_quality` | a stored row that fails GQ, DP or the allele-balance gates |
| `absent_unknown` | no row anywhere and the accounting is not complete (older ingests, `--no-record-missing`, a partial call at the site) |
| `ref_partial_site` | a stored 0/0 at a site where some sample has a partial call (`./1`). A partial `0/.` has no row at all, so that sample is `absent_unknown` |
| `ref_alt_reads` | de novo only: a stored 0/0 with at least two alt reads and an alt fraction at or above `--max-parent-alt-frac` |

The gates are `db trio`'s, applied to every member. The allele-balance band
applies to every child's het (an unaffected het that fails it is
`low_quality`, unresolved, instead of a carrier that wrongly excludes a true
candidate); `--min-homalt-ab` (0.85) to an affected child's hom-alt; parents'
hets are not allele-balance gated, as in `db trio`.

### Models

| model | affected | parents | unaffected |
|---|---|---|---|
| `denovo` | carry (het or hom-alt) | both stored `hom_ref` | proven reference |
| `dominant` | every one het | one carries, the other proven reference | proven reference |
| `recessive` | every one hom-alt | both het | not hom-alt (`hom_ref`, `het` or `absent_called`) |
| `xlinked` | on non-PAR chrX, by sex: see [X-linked in a sibship](#x-linked-in-a-sibship) | | |
| `comphet` | per gene: a paternal and a maternal het, in every affected child | each hit: one parent carries, the other proven reference | no child carries both |

At least one affected child must be strictly satisfied; an affected child that
is `no_call`, `low_quality` or `absent_unknown` is unresolved, and one that
is reference (or, for dominant, hom-alt) excludes the site. A parent is never
unresolved except by `ref_partial_site`; a no-call or low-quality parent drops
the candidate, as `db trio` does. A hom-alt carrier parent is allowed in
dominant and comphet halves and reported (`carrier_parent`), and makes the
transmission uninformative. A de novo plus an inherited hit is a recognised
second compound-het class that this command does not generate.

The autosomal models skip the sex and mitochondrial contigs (`chrX`, `X`,
`chr23`, `chrY`, `chrXY`, `chrM`, `MT`, ...) and count the sites in
`counts.skipped_sites`: a haploid male call is stored as hom-alt, and those
models read it as a diploid hom-alt. Only `xlinked` reads sure non-PAR chrX;
PAR chrX, the build-ambiguous bands, chrY and the mitochondrial contig stay
skipped and counted.

### X-linked in a sibship

`--category xlinked` (and `all`) reads non-PAR chrX, as `db trio --category
xlinked` does: the PAR and the build come from `--build` and the chrX
positions ([Chromosome X](#chromosome-x)), and a male is hemizygous there. The
sex of each child is the pedigree's (`db ped`); the father is male and the
mother female. The model does not infer sex from the data. The father and every
son are hemizygous: a call stored het is an impossible call and counts as
`low_quality` (a father that fails the pattern, a child that is unresolved).
Two patterns, named in `x_mode` on each candidate:

| `x_mode` | parents | affected children | unaffected children |
|---|---|---|---|
| `recessive` | mother het (the father's state does not matter to a son) | every son hom-alt; a daughter hom-alt, which needs a hom-alt father | not hom-alt |
| `denovo` | both stored `hom_ref` | a son hom-alt, a daughter het | proven reference |

`n_informative_meioses` and `p_random` count the sons and, when the father is
hom-alt, the daughters: a daughter of a reference father tells nothing about
the maternal X. An affected child with no declared sex blocks the model
(`blocked_reason: needs_sex`); an unaffected child with none is not
constrained, and a note names it. `--build GRCh37` on data with chrX positions
beyond the GRCh37 length blocks it (`build_conflict`); with an unknown build,
sites in the two bands where the builds disagree are not read.

The gates are `db trio`'s X gates: `--max-af-x` (the cap is the lower of it and
`--max-af`), the male DP floor `--min-male-x-dp` for the father and the sons,
`--min-hemi-ab` for an affected son's hom-alt call. A daughter's hom-alt call
uses `--min-homalt-ab`. De novo needs stored 0/0 rows for both parents, per
sample (`--keep-reference` or `--keep-reference-samples`, as for the other
models); the recessive pattern needs none. A de novo 0/0 with alt reads is
screened by `--max-parent-alt-frac`, as in the autosomal de novo model. The
document adds `by_x_mode`, `hemizygous`, `build` and `build_source` to the
model.

Not covered: X-linked dominant transmission from an affected carrier parent
(a het daughter of a het mother, or a daughter of an alt father), X compound
het, a hom-alt mother, and sex inferred from the data. Use `db trio --category
xlinked` for a proband when one of those applies.

### Status

| status | meaning |
|---|---|
| `consistent` | every constrained child positively resolved on stored, gated evidence |
| `consistent_inferred` | the same, but a reference proof used `absent_called` (`--absent called`) |
| `compatible` | nothing contradicts it, but a child is unresolved or a parent is `ref_partial_site` |
| `reduced_penetrance` | an unaffected child contradicts the model and `--max-unaffected-carriers N` tolerated it; or `--parent-phenotype use` and the carrier parent is declared unaffected |

Listed by default: everything but `compatible`; `--allow-unresolved` adds it.
The counts always include it (`n_compatible`, `by_status`). A comphet pair has
the same statuses; `--max-unaffected-carriers` is ignored for comphet.

**`consistent` is not evidence of segregation.** With one affected and one
unaffected child a dominant site passes by chance 25 percent of the time.
`n_informative_meioses` (independent resolved children; zero when the carrier
parent is hom-alt; `null` for de novo) and `p_random` (dominant `0.5^k`;
recessive and comphet `0.25^a * 0.75^u` for `a` resolved affected and `u`
resolved unaffected children; `null` for de novo) say how much it could mean.
`n_informative_affected` counts the affected ones alone (dominant and
recessive candidates; zero when the carrier parent is hom-alt; `null` for
de novo, X-linked and comphet pairs): the affected-only count of Jarvik and
Browning 2016 that `db evidence --acmg` reads for a reduced-penetrance gene.
Monozygotic twins and duplicate samples are not detected: declare them with
`--mz-pair A,B` (both must share a phenotype), and they count as one meiosis
and one affected group. How much a count of meioses is worth under ACMG/AMP
(PP1, BS4) is for the caller to decide; this command reports no strength.

### Absence, partial calls and reduced penetrance

* `--absent strict` (default): only a stored 0/0 proves reference. On a sparse
  ingest, `denovo`, `dominant` and `comphet` are `blocked`
  (`needs_keep_reference`); `recessive` works, as it needs no reference proof
  for the unaffected children beyond "not hom-alt".
* `--absent called`: a member with no row at a fully accounted site counts as
  reference. The candidate is `consistent_inferred`, never `consistent`. De novo
  still needs stored 0/0 parents: a de novo claim needs positive parental
  reference evidence, and "called, no ALT" is not that.
* `--partial-calls strict` (default): at a site where any sample has a partial
  call, a stored 0/0 is `ref_partial_site`, so a candidate resting on it is only
  `compatible`, and an unaffected het there is unresolved rather than a
  carrier. `counts.partial_call_sites` says how many candidate sites are
  affected. `ignore` trusts the stored 0/0, as `db trio` does.
* `--max-unaffected-carriers N` (0 to unaffected children minus one) tolerates
  up to `N` unaffected children that contradict the model. It is non-standard and
  noisy at `N >= 1`; every such candidate is `reduced_penetrance` with
  `contradicting` naming the children.
* `--parent-phenotype use` downgrades a dominant candidate whose carrier parent
  is declared unaffected. The default is `ignore`: a pedigree made without a PED
  file declares no parent phenotype.
* Older databases (no `missing_genotypes` table, no `variants.n_called`) run on
  a reduced query: `absent_called` and `ref_partial_site` never arise, every
  absent member is `absent_unknown`, and a note says to re-ingest.

### The rarity gate

`--max-af` reads `variants.info_AF`, as `db trio` does, with the same
[cohort-derived INFO/AF](#cohort-derived-infoaf) skip: a variant carried by a
family's affected children can reach a cohort AF of 0.2 and be dropped by a
gate meant for population frequencies. `gates.af_gate` says what happened
(`applied`, `cohort_derived_suspected`, `skipped_cohort_derived`,
`unavailable`); use `--gnomad-max-af` when the skip applies.
`n_af_filtered` counts what the gate removed per model.

### JSON

`--format json` prints one document per sibship (`{"families": [...]}` unless
`--family`, `--father` or `--mother` names one sibship). Keys are
snake_case, no object is keyed by a sample id, and the order of
`family.children` is the order of every `calls` list.

```json
{"family": {"ingest_id": "i1", "family_id": "fam1", "father": "FA", "mother": "MO",
            "children": [{"sample": "S1", "affected": "affected", "sex": "male"},
                         {"sample": "S3", "affected": "unaffected", "sex": "male"},
                         {"sample": "S5", "affected": null, "sex": "male"}],
            "mz_pairs": []},
 "counts": {"children": 3, "affected": 1, "unaffected": 1, "unknown": 1,
            "skipped_sites": 0, "partial_call_sites": 0},
 "keep_reference": true, "absent": "strict", "partial_calls": "strict",
 "parent_phenotype": "ignore",
 "gates": {"min_gq": 20, "min_dp": 10, "max_af": 0.01, "af_gate": "applied",
           "min_ab": 0.25, "max_ab": 0.75, "min_homalt_ab": 0.85,
           "max_parent_alt_frac": 0.05, "gnomad_max_af": null},
 "options": {"allow_unresolved": false, "max_unaffected_carriers": 0, "limit": 1000},
 "annotations": {"genes": true, "clinvar": false, "gnomad": false},
 "notes": ["..."],
 "models": {
   "dominant": {"count": 1, "n_compatible": 0,
                "by_status": {"consistent": 1, "consistent_inferred": 0,
                              "compatible": 0, "reduced_penetrance": 0},
                "n_af_filtered": 0, "blocked": false, "blocked_reason": null,
                "truncated": false,
                "candidates": [{"chrom": "chr1", "pos": 1000000, "ref": "A", "alt": "G",
                  "af": 0.001, "genes": [], "gnomad_popmax": null, "clinvar": null,
                  "status": "consistent", "father_gt": 1, "mother_gt": 0,
                  "father_state": "het", "mother_state": "hom_ref",
                  "calls": [{"sample": "S1", "gt": 1, "state": "het", "evidence": "stored"}],
                  "n_affected_carrying": 1, "n_unaffected_carrying": 0,
                  "n_unaffected_ref": 1, "unresolved": [], "contradicting": [],
                  "inferred_reference": false, "reduced_penetrance": false,
                  "partial_call_site": false, "parental_mosaic_suspect": false,
                  "parent_alt_reads": null,
                  "carrier_parent": {"sample": "FA", "affected": null},
                  "n_informative_meioses": 2, "p_random": 0.25,
                  "n_informative_affected": 1}]},
   "comphet": {"count": 1, "n_compatible": 0, "by_status": {"...": 0},
               "n_af_filtered": 0, "blocked": false, "blocked_reason": null,
               "needs_genes": false, "truncated": false,
               "genes": [{"gene": "G1", "paternal": [{"chrom": "chr1", "pos": 5000100,
                            "ref": "A", "alt": "G", "af": 0.001, "calls": ["..."]}],
                          "maternal": ["..."],
                          "pairs": [{"paternal": "chr1:5000100:A:G",
                                     "maternal": "chr1:5000900:A:G",
                                     "status": "consistent", "contradicting": [],
                                     "unresolved": [], "n_informative_meioses": 4,
                                     "p_random": 0.0625}]}]}}}
```

`state` is one of `hom_ref`, `het`, `hom_alt`, `absent_called`, `no_call`,
`low_quality`, `absent_unknown`, `ref_partial_site`, `ref_alt_reads`; `gt` is the
stored value for a stored row and `null` otherwise; `evidence` is `stored`,
`inferred` (an `absent_called` member a reference proof used) or `null`.
`parent_alt_reads` (alt read counts of the stored parental rows) appears on de
novo candidates only; `parental_mosaic_suspect` is true there when a parent has
alt reads or two independent affected groups share the site. A comphet
`paternal` / `maternal` entry is the `db trio` hit shape plus `calls`, and holds
only the hits that belong to a listed pair. With `--preset` or a strictness
flag the document gains `preset` and `effective`, and with a scope `scope`, as
`db trio`'s does; a consumer treats an unknown key, state or status as a plain
string.

The web UI serves it at `GET /api/segregate` (same parameters, the document
plus a `columns` / `rows` table) and `/api/meta` lists the eligible `sibships`;
the MCP server has a `segregate` tool. See [WEB](WEB.md) and [MCP](MCP.md).

## Natural language

The MCP server teaches an LLM the pedigree table, the inheritance
models, and the de-novo sparse caveat, so you can ask trio questions in
English and get the SQL back to inspect. See [MCP](MCP.md).

## Machine-readable output

`vcfclick db trio NAME --proband ID --format json` reports every model in one
document: per model the candidate count, whether it is blocked by a missing
`--keep-reference` ingest, and the candidates with their trio genotypes,
population AF and, when those annotations are loaded, gene, gnomAD popmax and
ClinVar significance. Compound hets come grouped by gene with the paternal and
maternal hits. `--limit` caps candidates per model (default 1000). The desktop
apps use this. Without `--proband` the output is
`{"trios": [...], "families": [...]}`: one such document per proband (see
[Probands](#probands-and-db-families)), ordered by family and sample id, and
the ids of the families they belong to.

A family can be declared without a PED file:
`vcfclick db ped NAME --proband HG002 --father HG003 --mother HG004`
(`--proband` repeats for siblings; see [Declaring a
family](#declaring-a-family-without-a-ped-file) for the rest of the flags).

### The document

```json
{
  "trio": {"ingest_id": "fam1", "proband": "CHILD", "father": "FATHER", "mother": "MOTHER",
           "family_id": "FAM1", "kind": "trio",
           "siblings": [{"sample": "SIB", "kind": "full"}]},
  "keep_reference": true,
  "gates": {"min_gq": 20, "min_dp": 10, "max_af": 0.01, "min_ab": 0.25,
            "max_ab": 0.75, "gnomad_max_af": null, "af_gate": "applied"},
  "annotations": {"genes": true, "clinvar": false, "gnomad": false},
  "models": {
    "denovo": {"count": 1, "blocked": false, "blocked_reason": null,
               "truncated": false, "candidates": [ ... ]},
    "recessive": { ... }, "dominant": { ... },
    "comphet": {"count": 0, "blocked": false, "blocked_reason": null,
                "needs_genes": false, "truncated": false, "genes": []},
    "xlinked": { ... }
  },
  "x_guard": true
}
```

`models.xlinked` (always present):

```json
{"count": 29, "blocked": false, "blocked_reason": null, "truncated": false,
 "needs_genes": false,
 "context": {"build": "GRCh38", "build_source": "data",
             "proband_sex": "male", "proband_sex_source": "pedigree",
             "father_sex": "male", "father_sex_source": "pedigree",
             "mother_sex": "female", "mother_sex_source": "pedigree",
             "warnings": [],
             "excluded": {"male_het_calls": 5, "father_het_calls": 0,
                          "ambiguous_band": 0,
                          "mendel_consistent_unpatterned": 13,
                          "mendel_error_other": 0}},
 "modes": {"recessive": {"applicable": true, "count": 18, "blocked": false,
                         "blocked_reason": null},
           "dominant": {...}, "female_het": {...}, "denovo": {...},
           "comphet": {...}},
 "candidates": [{"chrom": "chrX", "pos": 10300001, "ref": "C", "alt": "T",
                 "proband_gt": 2, "father_gt": 2, "mother_gt": 1, "af": 0.001,
                 "genes": [], "gnomad_popmax": null, "clinvar": null,
                 "mode": "recessive", "pattern": "xlr_son",
                 "hemizygous": ["proband", "father"],
                 "father_flag": "hemizygous_alt", "parent_affected": false}],
 "genes": [{"gene": "XCH1", "paternal": [...], "maternal": [...]}]}
```

- `build_source` is `option`, `data` or `unknown`; `proband_sex_source` is
  `pedigree`, `inferred` or `unknown`, and a parent's may also be `role`.
- `context.warnings` are `{"code", "level", "key", "message"}` objects with the
  codes `build_unknown`, `sex_conflict`, `sex_ambiguous` and
  `unsupported_contig` (a sex contig such as `chrXY` or `PAR` that is not
  interpreted).
- `modes`: a son has `recessive` and `denovo`; a daughter all five. `count` of
  `comphet` is genes. `denovo`, `dominant`, `female_het` and `comphet` are
  blocked by `needs_keep_reference` on a sparse ingest; `comphet` by
  `needs_genes` without gene annotations. `recessive` is never blocked.
  The model is `blocked` when its context blocks it or every applicable
  row mode is blocked.
- `father_gt` / `mother_gt` are `-1` when that parent has no stored row.
- With no chrX data: `{"count": 0, "blocked": true, "blocked_reason":
  "no_x_data", "modes": {}, "candidates": [], "genes": [], ...}`; apps hide
  the X tab on that reason.
- `x_guard` (top level, after `models`) says whether the X guard ran; each
  classic model gains `x_guard_excluded` (an integer; `null` with the guard off
  or with `--gnomad-max-af`, where it would cost every row).

- `trio.family_id` is the proband's family in the pedigree (`null` if the
  proband has no row of its own), `trio.kind` is `trio` or `duo`, and
  `trio.siblings` lists everyone who shares a declared parent, each as
  `{"sample", "kind"}` with `kind` one of `full`, `half_paternal` or
  `half_maternal` (an empty list for an only child). They come after the four
  original keys, in that order.
- `models` lists the models of `--category` (a name, `all`, or a comma list
  such as `recessive,comphet`), in the order `denovo`, `recessive`, `dominant`,
  `comphet`, `xlinked`.
- `blocked` is true when the model cannot be decided because the database has
  no stored hom-reference calls (see *Why `--keep-reference`*). `blocked_reason`
  says why a model has no result, and is `null` when nothing is wrong. It comes
  from one closed vocabulary:

  | `blocked_reason` | Meaning | Reported by |
  |---|---|---|
  | `needs_keep_reference` | a parent of this trio has no stored hom-ref rows to prove it is 0/0 (re-ingest with `--keep-reference` or `--keep-reference-samples`) | `denovo`, `dominant`, `comphet` |
  | `needs_genes` | gene annotations are not loaded (`vcfclick annotations load`) | `comphet` |
  | `no_x_data` | the trio has no chrX genotype rows | `xlinked` |
  | `needs_sex` | the proband's sex is neither declared nor inferable | `xlinked` |
  | `parent_sex_conflict` | a parent's declared or inferred sex contradicts the role | `xlinked` |
  | `build_conflict` | `--build GRCh37` or `CHM13`, but chrX has positions beyond its length | `xlinked` |
  | `needs_parents` | the proband lacks a declared parent | `xlinked` |

  The vocabulary also reserves `needs_phase`, `needs_ad`, `needs_parent_ad`
  and `no_autosomes` for models that are not in this release; a reader should map an unknown value to a generic "blocked" message
  rather than fail. When both apply, `needs_keep_reference` wins (fix the first
  requirement first), and `comphet` keeps `blocked: false` for a missing gene
  annotation, which it reports through `needs_genes` and `blocked_reason` alone.
- `gates.af_gate` is the outcome of the `--max-af` gate: `applied`,
  `cohort_derived_suspected`, `skipped_cohort_derived` or `unavailable` (see
  [Cohort-derived `INFO/AF`](#cohort-derived-infoaf)).
- `gates` also reports `strict_missing` (then `strict_exempt`, the gates
  `--no-require-bound-gates` did not apply it to, only when there are any),
  `pass_only`, `parent_alt_screen` and `max_parent_alt_frac` (after `af_gate`),
  but only for a gate that is on; the seven original keys carry the values that
  took effect after a preset and the flags were merged.
- `gates` also reports `consequence` (a list of SO terms) and `min_impact`
  (a string) after the other opt-in gates, only when the flag is set.
- `gates` always reports the X model's gates after `af_gate`, as the values it
  applies: `min_male_x_dp` (half of `min_dp` unless given), `max_af_x`
  (min(`max_af`, `--max-af-x`); the typed `--max-af-x` alone when `--max-af`
  is skipped), `min_hemi_ab`, `max_parent_alt_reads` and `af_gate_x` (the X
  cap's own state, one of the `af_gate` values: `af_gate`, unless a typed
  `--max-af-x` is applied while `--max-af` is skipped).
- With `--lineage`, `gates` ends with `lineage_min_gq` and `lineage_min_dp`,
  and the document, `models.dominant`, `models.comphet` and their candidates
  gain the `lineage` keys of [Grandparent lineage](#grandparent-lineage).
- With a preset (`--preset`) the document ends with a `preset` object (what ran:
  name, source, revision, fingerprint, the filters requested and the value each
  filter took with where it came from, what a flag overrode, what was skipped)
  and an `effective` object (per gate, how much of the data carries its field,
  and the warnings). `--strict-missing`, `--require-bound-gates`,
  `--parent-alt-screen`, `--pass-only`, `--consequence` and `--min-impact`
  without a preset add `effective` alone
  (for one of these alone its warnings are about that
  gate only, and the `bound` of every other gate, `gnomad.bound` and
  `population_filter` are `null`: not examined, which is not the same as
  bound). With none
  of them neither key is present. See [Presets](PRESETS.md#what-the-output-carries).
- With genes or regions in effect (flags or a preset) the document has a
  `scope` object: `genes` (`requested`, `resolved`, `genes`, `resolved_by`,
  `unresolved`, `ambiguous`, `sha256_12`, `build`, `build_verified`,
  `aliases_loaded`, `flank`, `label`, `excluded`), `exclude_genes` (the same
  without the last three), `regions`, `exclude_regions`, `regions_build`,
  `intervals`, `applied` (`sql`, `sql_buckets` or `python`), `note`,
  `notes`, `comphet_genes_dropped_out_of_scope` and `n_outside` (compound-het
  variants reported with `in_scope: false`). A list longer than 500 entries is
  `{"count", "sha256_12"}`. With an include scope, every compound-het variant
  (classic and X) carries `in_scope`. Without a scope neither is present.
- On a database with consequence rows, every candidate carries `consequence`
  after `clinvar`: the worst stored entry of its site as `{"term", "impact",
  "gene", "feature", "hgvsc", "hgvsp", "source"}`, or `null` when the site has
  none. The worst entry is the highest impact, then the most severe SO term,
  then the canonical transcript, then the lowest feature id. A database
  without consequence rows has no `consequence` key on a candidate. A run with
  `--consequence` or `--min-impact` adds `effective.consequence`:
  `{"present", "annotated_variants", "variants", "sources"}`, after
  `filter_column`.
- With a preset or `--parent-alt-screen`, each `denovo` candidate also carries
  `parent_alt_reads`: `{"father": {"ref", "alt"}, "mother": {...}}`, the allele
  depths of the parents' stored 0/0 rows (`null` counts where the call has no AD).
- `--funnel` adds `funnel` after every other key: `models` (per model run:
  `count`, `unit` (`variants`, or `genes` for comphet), `blocked_reason` and
  `steps`, each step `{"gate", "unit", "remaining", "removed"}`, the first one
  `model` without `removed`; `removed` is `null` where comphet's variants
  become genes; the last `remaining` equals `count`; `xlinked` has no steps
  and a `note`) and `models_not_run` (`{"model", "count"}` for each model the
  category left out, `count` `null` for one that cannot run). `--near-miss N`
  adds `near_miss` after it: `{model: {gate: [{"chrom", "pos", "ref", "alt",
  "proband_gt", "father_gt", "mother_gt", "value", "required"}]}}` for
  `denovo`, `recessive` and `dominant`. With a preset, `--funnel` also fills
  `preset.models_not_run[].count`. Without the flags neither key is present.
  See [Presets](PRESETS.md#diagnostics-funnel-near-misses-and-preset-diff).
  On the phase path (docs/PHASE.md) `funnel.models.comphet` carries a
  `note`: its steps break down the transmission-only model, so the last
  `remaining` can differ from `count`.
- A comphet gene is `{"gene", "paternal": [...], "maternal": [...]}`. A reader
  must treat `paternal` and `maternal` as **optional**: a model that cannot tell
  parent of origin leaves them out, and may add `tier`, `k_carried` and
  `k_absent`.

### Compatibility policy

The JSON is a contract with scripts and with the desktop apps, which decode it
with strict typed decoders and show a blank panel if a field they require goes
missing or changes type. So:

- **Additive only.** A key already in the output is never removed, renamed or
  retyped, and the relative order of existing keys does not change. New keys
  are `snake_case`, lower case, with digits only inside a word (never leading a
  segment after an underscore).
- **Old keys are byte-stable.** `tests/test_trio_goldens.py` captures the CLI
  output of the four classic models on `related.vcf`, `trio.vcf.gz` and the
  GIAB trios, text and JSON, on both backends; after removing the keys the test
  whitelists as new (`blocked_reason`, `gates.af_gate`, `trio.family_id`,
  `trio.kind`, `trio.siblings`, the top-level `families` of a no-`--proband`
  list, the `preset` and `effective` objects of a run that uses a preset, the
  `funnel` and `near_miss` objects of a run with `--funnel` / `--near-miss`, the
  `scope` object and `in_scope` of a run with genes or regions, and
  from step X `models.xlinked`, `x_guard`, `x_guard_excluded` and the four X
  gates, and the `consequence` key of a candidate and the `consequence` and
  `min_impact` gates, which the pinned stores never set) it must match byte for byte. A change that needs an old key to move has
  to say so in its commit and regenerate those goldens deliberately. The
  complete document of one proband, new keys included, is pinned separately
  (`tests/goldens/trio_full/`), and the `db families` document too
  (`tests/goldens/families/`).
- **Readers ignore keys they do not know,** and treat every field a model might
  one day leave out as optional.
- Every model object has an integer `count`, a boolean `blocked` and a boolean
  `truncated`; every candidate has a `genes` list of strings and integer
  genotypes; `annotations` is `{string: bool}`. `tests/test_trio_contract.py`
  asserts this on real output and is reusable by later models.

Two reader rules hold for every model: a parent genotype in a candidate may be
`null` (that parent was not sequenced: `denovo`, `recessive` and `dominant`
emit it for the missing parent of a duo, see [Duos](#duos)), and
`-1` as a genotype means *a sequenced parent with no stored row at the site*
(the `xlinked` model, and the `mosaic` model under `--mosaic-chrx`, emit it
for a son's no-call father). The stored `genotypes.gt` is never
negative (see [SCHEMA.md](SCHEMA.md#identity--genotype-encoding)), so a `-1`
here is a display state, not a genotype: **an exporter must not do arithmetic
on it or write it into a VCF**; render it as `./.`.

### Web UI and MCP

The Trio tab of `vcfclick web` offers the same five models (its list is
generated from the CLI's, so the two cannot drift), `/api/trio` returns
`af_gate`, `proband_sex` and a `note` for the keep-reference, cohort-AF and
blocked-X cases (`category=xlinked` adds `mode` and `pattern` columns, and the
classic categories carry the X guard), and the MCP
briefing gives an LLM the same model names, the NULL-tolerant gate wording,
the cohort-derived-AF warning and how families, `affected = NULL` and
probands work. `/api/meta` lists the probands by the same rule as `db trio`
and a `families` list (per family its probands and its trios with siblings).
See [WEB](WEB.md) and [MCP](MCP.md).

