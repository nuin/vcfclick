# Ranking candidates (`db rank`)

`vcfclick db rank` turns one proband's variants and HPO terms into one
ranked list. It works on a plain ingested VCF: a singleton, or a trio or
duo with a PED loaded. Research preview, not for clinical use: the list is
not a diagnosis and not a variant classification.

```bash
vcfclick db create solo
vcfclick db ingest solo case1.vcf.gz
vcfclick db rank solo --proband S1 --hpo @case1_hpo.txt --format tsv

vcfclick db ped fam1 fam1.ped
vcfclick db rank fam1 --proband CHILD --hpo HP:0001250,HP:0001263 --fasta GRCh38.fa.gz
```

The MCP tool `rank_candidates` returns the same JSON ([MCP.md](MCP.md)).

## Candidates

A proband with a declared father or mother runs every `db trio` model
(`denovo`, `dominant`, `recessive`, `comphet`, `xlinked`) through the same
SQL as `db trio`. A variant is a single-variant entry of a model only when
that model lists it under `candidates`. The X-linked model's female compound
hets (`models.xlinked.genes`) are entries of model `xlinked_comphet`, read
against the X-linked modes (XL, XLR, XLD) and the `seg_xlinked` feature. A
gene that both `comphet` and the X model pair is the X model's: it reads
the sexes and non-PAR X. A proband with no declared parent (no PED, or a PED row
with `0 0`) runs three singleton models over its non-reference calls:

| Model | Rows |
| --- | --- |
| `het` | heterozygous calls |
| `hom` | homozygous alternate calls |
| `comphet_unphased` | two or more het calls in one gene, unphased |

The default gates are the built-in preset `broad-first-pass` (revision 2),
the gates the shipped weights were fit under: GQ at least 15, DP at least 8,
allele balance 0.20 to 0.80 for proband hets, INFO/AF and gnomAD popmax at
most 0.01. `--preset NAME` replaces them. A preset's category and scope keys
are not applied; `notes` says so. `db trio` with no preset uses stricter
defaults, so pass `--preset broad-first-pass` to `db trio` to reproduce the
candidates of a `db rank` run.

One entry is one (gene, MANE transcript, model). A variant in two genes
gives two entries. A compound-het pair is one entry: for a phased pair the
best paternal and the best maternal variant, for an unphased pair the two
best, and the pair scores as its weaker variant.

## Phase

Compound het reads the proband's phase (`db ingest --phasing`, see
[PHASE.md](PHASE.md)) with the same verdict as `db trio --phase`
(cli/comphet.py). The phase path runs when the proband has phase data or a
phase option is typed or set by the preset; `--phase off`, or a proband with
no phase data and no phase option, gives the output `db rank` gave before
phase, byte for byte.

| Option | Meaning |
| --- | --- |
| `--phase auto\|read-backed\|off` | auto (default): transmission, read-backed and statistical phase; read-backed: statistical phase ignored; off: transmission only |
| `--min-phase-pq`, `--stat-min-ac`, `--close-bp`, `--phaser-pedigree-aware` | as on `db trio` ([PHASE.md](PHASE.md#options)), trio and singleton |
| `--comphet-unphased`, `--max-gene-variants` | as on `db trio`, trio only: a singleton's pairs do not read them (a trans pair at possible stays `comphet_unphased`; every het of a gene is judged), though the `phase` block echoes their values |

Each option is a registered `db trio` filter (`RANK_KEYS` in
cli/filter_registry.py). Not typed, it takes the `--preset`'s value, else
the registry default.

Trio: the `comphet` entry of a gene reads only a pair that `db trio` lists
in trans at confirmed or probable (at possible too with
`--comphet-unphased`), and among those the pair whose weaker variant scores
highest. A pair the verdict calls cis or unknown is never read as a pair; a
gene with no such pair has no `comphet` entry, and its variants stay the
single-variant entries their models list. A pair transmission cannot
resolve (a variant both parents carry, a de novo partner) is an entry when
read-backed phase puts it in trans. A conflict between phase and
transmission keeps the pair listed with `flags.conflict` true (at
confirmed, probable or possible — matching `db trio`). A gene whose pair list `db trio` cut at
`--max-gene-variants` (`pairs_truncated`) gets a note: a pair beyond the cap
is not ranked. A gene the
transmission-only model lists whose pairs the phase path did not list
keeps its paternal and maternal sides. A member's `side` is its
transmission side, else its trio origin (`de_novo`, `either`, `unknown`).
A duo runs no phase path, as in `db trio`.

Singleton: each pair of the proband's phased hets in a gene gets the
verdict with no parent (phase alone decides).

| Verdict | Entry |
| --- | --- |
| trans, confirmed or probable | model `comphet_phased`, sides `hap1` / `hap2` |
| cis | none |
| unknown, or trans at possible | model `comphet_unphased` (with every other pair of the gene), only for a gene with no `comphet_phased` entry |

A gene is at most one pair entry: with a pair proven in trans, its other
hets (unphased, or in another phase block) are not paired again as
`comphet_unphased`.

`comphet_phased` reads the `seg_comphet_unphased` weight (the
`SEG_FEATURE` map in cli/rank_analysis.py). rank_weights_v1 was fit with no
phased singleton pair, and `seg_comphet` (-0.84, fit on trio pairs) would
rank a pair proven in trans below an unphased one (+2.53). The weights and
their version are unchanged; a fitted phased-pair weight would be a new
weights version.

Output on the phase path: a top-level `phase` object (as
`models.comphet.phase` of `db trio`: mode, hint, the proband's phased het
counts, the options) and, on every pair entry (`comphet`, `comphet_phased`,
`comphet_unphased`, `xlinked_comphet`), a `phase` object for the two
variants it reads: `relation` (trans, cis, unknown), `confidence`
(confirmed, probable, possible), `basis` (the vocabulary of
[PHASE.md](PHASE.md#json)) and `flags` (`conflict`, `conflict_with`,
`phase_discordant`, `note`, `parent_carries_pair`, `segregation_conflict`,
`close_pair`). An `xlinked_comphet` entry reads the verdicts of
`models.xlinked.genes` under the same rule as a `comphet` trio pair: only a
listed trans pair at confirmed or probable is a pair, so a daughter's
non-PAR X pair in cis or unknown is no `xlinked_comphet` entry and its
variants stay the single-variant candidates their models list. A PAR pair
is a `comphet` entry for a son or a daughter
([PHASE.md](PHASE.md#chromosome-x)). A singleton's chrX hets are judged
in PAR for anyone and on non-PAR X for a female (the sex declared in the
PED, else inferred from the chrX het fraction; under 20 non-PAR calls
the sex reads unknown and only PAR is judged); a male singleton's non-PAR
hets stay `comphet_unphased`, as before. A singleton's chrX hets carry the
singleton gates of every other het (no `--max-af-x` cap), and the build is
read from the chrX positions (`db rank` has no `--build`). The TSV gains a last column, `phase`:
`relation/confidence/basis`, `;conflict` when flagged, `.` for an entry that
is no pair. Neither key nor column is present when the phase path did not
run.

PM3: the ACMG feature of `db rank` leaves PM3 out of the score (see
below). On the phase path each variant of a listed pair candidate carries
`pm3`, its PM3 record (docs/ACMG.md, PM3 and phase), built from every pair
verdict this run judged: a trio's `models.comphet` and daughter X verdicts,
a singleton's phased-het verdicts. The record does not change the score.
`db evidence --acmg` reads the same verdicts for the same phase options,
and `db case` reads the pairs its own `db rank` judged, so the three agree
on a store where their gates keep the same calls. A ranked pair's verdict
is the one `db trio` lists
(tests/test_rank_phase.py::test_pm3_partners_and_ranked_pairs_read_the_same_verdicts).
Without the phase path `pm3` is absent.

## Score

Each entry adds seven components, each a sum of weighted features:

| Component | Features | Source |
| --- | --- | --- |
| phenotype | `pheno_lr`: the log10 likelihood ratio of the gene's best disease (as `db trio --hpo-method disease`); `pheno_lse_gap`: how much the gene's other diseases add | HPO annotations, `disease_ic` |
| moi_fit | `moi_fit`: +1 when the model fits a mode of inheritance of the gene's diseases, -1 when the gene has modes and none fits, 0 with none known; `disease_gene`: the gene has a disease | `gene_disease` |
| variant_prior | consequence class (`csq_lof`, `csq_missense`, `csq_inframe`, `csq_splice_region`) of the MANE entry (else the canonical, else the most severe entry on the gene; the entry then names the transcript scored); `am` AlphaMissense minus 0.5 on a missense or unannotated variant; `faf_common` 0 at or below gnomAD faf95 1e-4, one unit per tenfold above (popmax for a gnomAD record without faf95; the output prints `faf95` null and `popmax` apart); `revel` (restricted, 0 in the shipped weights) | consequences, `predictor_scores`, `gnomad_af` |
| segregation | one indicator per model | the cohort |
| parentage | `parentage_fail`: the trio's parentage check fails | the cohort |
| call_quality | `call_fail`: the proband call fails GQ, DP or allele balance | the cohort |
| acmg | `acmg_points`: the Tavtigian point sum of the ACMG engine, clipped to -10..15 and divided by 5 | [ACMG.md](ACMG.md) |

The ACMG feature leaves out the family and phenotype criteria (PS2, PM6,
PM3, PP1, BS4, PP4) because segregation and phenotype are their own
components, and PP5 and BP6. A missing input contributes 0.

Ranks 1 to 10 are tier `most_likely`, 11 to 50 `candidates`, the rest
`other`. `share` is the softmax of the scores over the list.

## Modes

`--mode focused` (default) lists a gene when a ClinGen or GenCC validity is
Moderate, Strong or Definitive, or HPO (hpoa) or Orphanet links it to a
disease. `--mode discovery` lists every gene; a gene with no disease row is
marked `unknown_disease_gene: true`.

`--mode carrier` screens the proband's rare heterozygous calls (`gt = 1`) in
focused autosomal-recessive or X-linked genes (`AR`, `SD`, `XLR`, `XL`),
independent of phenotype and of parental genotypes (so inherited recessive
carriers in a trio are surfaced). It keeps variants with ClinVar Pathogenic /
Likely pathogenic (>= 1 review star, non-conflicting), ACMG class P/LP, or
high-impact LoF (excluding non-conflicting ClinVar Benign / Likely benign),
labelled with `model: "carrier"` and `carrier_basis`.

## Secondary findings (`--secondary-findings`)

Opt-in `--secondary-findings` screens the proband's non-reference calls across
the committed 81-gene **ACMG SF v3.2** list (Miller et al. 2023, *Genet Med*
25:100866, PMID 37347242; `annotations/acmg_sf_v3_2.csv`), independent of HPO
terms and without an AF ceiling (so high-AF reportable alleles such as *HFE*
p.Cys282Tyr are screened). Qualifying variants (ClinVar P/LP >= 1 star
non-conflicting and/or ACMG P/LP) follow ACMG SF v3.2 reporting rules:

- `AD` / `XL` genes: het or hom-alt is reported.
- `AR` genes (`ATP7B`, `BTD`, `CASQ2`, `GAA`, `HFE`, `MUTYH`, `RPE65`,
  `TRDN`): hom-alt or two qualifying variants in the same gene
  (`possible_biallelic`, phase confirmation needed) are reported; single hets
  are excluded and counted in `recessive_carriers_excluded`.
- `HFE`: homozygous p.Cys282Tyr (`chr6:26092913:G:A`) only.
- `TTN`: truncating variants (`stop_gained`, `frameshift_variant`,
  `splice_donor_variant`, `splice_acceptor_variant`) only.

Off by default (the `secondary_findings` key is absent). Research preview, not
for clinical use.

## Output

JSON: `banner`, `family`, `gates`, `hpo` (observed, excluded, unknown terms,
releases), `weights` (name and fit record), `counts`, `candidates`,
`sources` (every annotation source read, with its release), `attribution`
and `notes`. Each candidate has its rank, tier, score, share, gene,
transcript, model, variants, `tie_group` (the rank of the first candidate
whose unrounded score equals this one's; the shown score is rounded to 4
places), `components` (each component's contribution),
`features`, `acmg_class` and `evidence_graph`.

The evidence graph has nodes of type variant, gene, disease, moi, hpo and
criterion. Each edge carries a `source` and a string `release`: an
annotation source's release from `annotation_sources` (`unrecorded` when the
store has no row for it), the cohort ingestion (`ingest <id> (<date>)`) for
the call, its segregation and its consequence annotation (the annotator,
such as BCSQ or VEP, is the edge's `annotator`), and the vcfclick version
for an ACMG criterion. A disease node always has an edge from the gene:
when the best disease is an exactMatch twin of the gene's gene_disease row
(a MONDO row, an OMIM best disease), the edge's `via` names that row.

A predictor score the output carries whose licence forbids redistribution
(REVEL, CADD, SpliceAI, BayesDel) adds a non-commercial notice to
`attribution`, whether or not the weights read it.

TSV: the banner and attribution as `#` lines, then one row per candidate
with each component's contribution.

Terms unknown to the loaded hp.obo are listed in `hpo.unknown` and a note;
they are not an error. With no usable term the phenotype component is 0
and a note says so. A VCF with no consequence annotation (no CSQ, ANN or
BCSQ, no `--csq-gff` at ingest) gets 0 for the consequence features and a
note.

## Weights

`cli/rank_weights_v1.json` is the shipped default. It is a conditional logit
(within one case, the causal entries against every other entry of that
case) fit on the train split of the rank benchmark with open-licence
sources only (`benchmark-rank fit`; [BENCHMARK.md](BENCHMARK.md#db-rank-m11)).
The file records the fit: cases, data versions, the leave-out rule and the
ACMG settings.

Two features are not fit. The spiked cases carry GT only and consistent
parentage, so `parentage_fail` (-2.0) and `call_fail` (-1.5) are fixed
priors, listed under `fixed` in the file.

A second fit adds REVEL (`benchmark-rank fit --restricted-store`). REVEL is
free for non-commercial use only, so that fit is never shipped; `--weights
FILE` reads one you fit yourself.

Read the fitted weights with their training data in mind:

- `seg_dominant` is about -8.7. The benchmark spikes every AD case de novo,
  so an inherited heterozygous variant was never causal in training. In a
  real trio with an affected parent, a dominant variant inherited from that
  parent ranks low. Check the `dominant` entries by hand in such a family.
- The fit's ACMG feature ran without PS1, PM5 and PVS1's ClinVar route (the
  cases' variants are in ClinVar). `db rank` runs them, so a ClinVar-listed
  variant scores higher than in training.
- `faf_common` is near 0: the benchmark store holds a partial gnomAD slice,
  so rarity came from the broad-first-pass gate, not the weight.

## Inputs for a real VCF

- Consequences: annotate with VEP, SnpEff or `bcftools csq`, or ingest with
  `--csq-gff gencode.gff3`. Without them the consequence features are 0
  (a note says so) and the variant prior rests on AlphaMissense alone.
- gnomAD for the VCF's sites (`annotations load-gnomad`). A single-sample
  VCF has no usable INFO/AF, so the gnomAD cap of broad-first-pass is the
  only rarity gate, and it passes a variant gnomAD has no record of. When
  fewer than half the candidates have a record, a note says so.
- HPO (`annotations load-hpo-ontology`, `load-gene-disease`,
  `build-disease-ic`), AlphaMissense (`annotations load-predictor`) and a
  reference FASTA (`--fasta`) for the ACMG feature.

A 33,674-variant single-sample exome VCF (GT only, no annotation) ranks in
about 70 s on this machine.

## Benchmark

Held out, 1,000 gene-stratified cases, leave-publication-out (phenotype
and gene-disease features), top-1 / top-5 / top-10 %: singleton 60.2 / 83.1
/ 88.9 against the M4 baseline 12.4 / 27.3 / 35.8; trio 95.0 / 99.1 / 99.3
(high by construction: dominant cases are spiked de novo). Public literature cases spiked into 1000 Genomes
backgrounds, not diagnostic yield. Details, ablations and caveats:
[BENCHMARK.md](BENCHMARK.md#db-rank-m11).
