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
SQL as `db trio`. A proband with no declared parent (no PED, or a PED row
with `0 0`) runs three singleton models over its non-reference calls:

| Model | Rows |
| --- | --- |
| `het` | heterozygous calls |
| `hom` | homozygous alternate calls |
| `comphet_unphased` | two or more het calls in one gene, unphased |

The gates are the `db trio` defaults (GQ 20, DP 10, allele balance 0.25 to
0.75, max AF 0.01), or those of `--preset NAME`. A preset's category and
scope keys are not applied; the document's `gates.notes` says so.

One entry is one (gene, MANE transcript, model). A variant in two genes
gives two entries. A compound-het pair is one entry: for a phased pair the
best paternal and the best maternal variant, for an unphased pair the two
best, and the pair scores as its weaker variant.

## Score

Each entry adds seven components, each a sum of weighted features:

| Component | Features | Source |
| --- | --- | --- |
| phenotype | `pheno_lr`: the log10 likelihood ratio of the gene's best disease (as `db trio --hpo-method disease`); `pheno_lse_gap`: how much the gene's other diseases add | HPO annotations, `disease_ic` |
| moi_fit | `moi_fit`: +1 when the model fits a mode of inheritance of the gene's diseases, -1 when the gene has modes and none fits, 0 with none known; `disease_gene`: the gene has a disease | `gene_disease` |
| variant_prior | consequence class (`csq_lof`, `csq_missense`, `csq_inframe`, `csq_splice_region`) of the MANE entry; `am` AlphaMissense minus 0.5 on a missense or unannotated variant; `faf_common` 0 at or below gnomAD faf95 1e-4, one unit per tenfold above; `revel` (restricted, 0 in the shipped weights) | consequences, `predictor_scores`, `gnomad_af` |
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

## Output

JSON: `banner`, `family`, `gates`, `hpo` (observed, excluded, unknown terms,
releases), `weights` (name and fit record), `counts`, `candidates`,
`sources` (every annotation source read, with its release), `attribution`
and `notes`. Each candidate has its rank, tier, score, share, gene,
transcript, model, variants, `components` (each component's contribution),
`features`, `acmg_class` and `evidence_graph`.

The evidence graph has nodes of type variant, gene, disease, moi, hpo and
criterion. Each edge carries the `source` and `release` it rests on, from
`annotation_sources` (or `cohort` and the ingest id for a call).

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

- `seg_dominant` is about -8. The benchmark spikes every AD case de novo,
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

Held out, 1,000 gene-stratified cases, leave-publication-out, top-1 / top-5
/ top-10 %: singleton 64.3 / 85.8 / 91.1 against the M4 baseline 12.4 /
27.3 / 35.8; trio 96.0 / 99.3 / 99.4 (high by construction: dominant cases
are spiked de novo). Public literature cases spiked into 1000 Genomes
backgrounds, not diagnostic yield. Details, ablations and caveats:
[BENCHMARK.md](BENCHMARK.md#db-rank-m11).
