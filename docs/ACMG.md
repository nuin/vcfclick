# ACMG criteria and points (research preview)

`db evidence --acmg` turns the evidence items of [EVIDENCE.md](EVIDENCE.md)
into ACMG/AMP criterion records, sums their Tavtigian points and prints a
class (P, LP, VUS, LB, B), with the ACMG 2015 combining table beside it.

**Research preview, not for clinical use.** Every table and JSON document
carries this banner. vcfclick evaluates only the criteria listed below; the
others (PS3 and BS3 from the literature, PS4 without an evidence file,
PP4 without an evidence file or `--acmg-pp4-phenotype`) are absent, so the class
is not a variant classification.

```bash
vcfclick db evidence fam1 --proband CHILD --acmg
vcfclick db evidence fam1 --proband CHILD --acmg --format json
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-gene-file genes.tsv
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-allow-pp5-bp6
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-phenotype-fit consistent
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-segregation-file seg.tsv
vcfclick db evidence fam1 --proband CHILD --acmg --fasta GRCh38.fa.gz
vcfclick db evidence fam1 --proband CHILD --acmg --acmg-predictor revel
vcfclick db evidence fam1 --proband CHILD --acmg --evidence-file evidence.tsv
vcfclick db evidence fam1 --proband CHILD --acmg --hpo HP:0001250 --acmg-pp4-phenotype
```

## Points and class

`cli/acmg_points.py`, a pure function, after Tavtigian 2020 (Hum Mutat
41:1734). A met criterion scores by its applied strength: Supporting 1,
Moderate 2, Strong 4, Very Strong 8, negative for a benign criterion. The
sum is not clamped.

| Sum | Class |
|---|---|
| 10 or more | P |
| 6 to 9 | LP |
| 0 to 5 | VUS |
| -1 to -6 | LB |
| -7 or less | B |

A fractional sum reads the bounds over the reals: LP is 6 up to 10, VUS 0
up to 6, LB above -7 and below 0. BA1 met forces B before the sum is read;
BA1 itself scores 0 and the raw sum is still reported (`points`,
`override: "BA1"`).

`acmg2015` is the Richards 2015 Table 5 class of the same records, counted
by applied strength (Very Strong as PVS, Strong as PS, Moderate as PM,
Supporting as PP; a benign Moderate as BP, a benign Very Strong as BS).
When the met criteria reach both a pathogenic and a benign class it is VUS
(contradictory). `agrees` is false when it differs from the points class;
the table prints `DISAGREE`. PVS1 plus one PP is LP by points and VUS by
the 2015 table, for example.

## Criteria

Each record has `code`, `direction`, `met` (`met`, `not_met`,
`not_evaluable`), `strength`, `points`, `inputs` (the values read),
`missing_input` (set exactly when not evaluable), `rule` (as applied, with
thresholds), `source` (paper, SVI recommendation and version) and
`reason`.

Frequencies come from the `POP_GNOMAD` item (`gnomad_af`). Two statistics
are read from the record:

- benign statistic: `faf95_grpmax`, else `af_grpmax`, else `af` (BA1, BS1);
- pathogenic statistic: the largest of `af`, `af_grpmax`, `faf95_grpmax`
  (PM2).

`an` is the AN of the dataset row `gnomad_af` kept (exomes or genomes), not
the AN of the group-max group: the store holds no group AN. A record that
fails a gnomAD FILTER gives no benign frequency evidence (BA1, BS1, BS2
`not_met`) and still counts against PM2. A record with AC 0 is absent.

| Code | Met when | Strength | Source |
|---|---|---|---|
| BA1 | benign statistic > 0.05 (or the gene's `ba1_af`; never below the gene's BS1 threshold), AN >= 2,000, PASS, not on the BA1 exception list. `not_evaluable` without AN or with AN < 2,000 | Stand-alone | Ghosh 2018 Hum Mutat 39:1525 (ClinGen SVI) |
| BS1 | benign statistic > the BS1 threshold, AN >= 2,000, PASS | Strong | Richards 2015; Whiffin 2017 Genet Med 19:1151 |
| PM2 | absent from gnomAD at a site of median depth >= 20 (`gnomad_coverage`), or pathogenic statistic <= BS1 threshold / 10 | Supporting | ClinGen SVI Recommendation for Absence/Rarity Criterion PM2, Version 1.0 (2020-09-04); threshold fold 10 is vcfclick's |
| BS2 | gnomAD `nhomalt` >= 2, PASS, in a gene whose `bs2_early_onset` is true. `not_evaluable` when the gene file does not say | Strong | Richards 2015; Ghosh 2018 |
| PP3 | missense: the primary predictor's band is PP3 (`--acmg-predictor`, [PREDICTORS.md](PREDICTORS.md)); or SpliceAI >= 0.2 (see [Splice criteria](#splice-criteria)) | the band's; splice Supporting | Pejaver 2022 AJHG 109:2163; Bergquist 2025 Genet Med 27:101402; Walker 2023 AJHG 110:1046 |
| BP4 | missense: the band is BP4 and SpliceAI is not above 0.1; not missense and no protein change: SpliceAI <= 0.1 | the band's, at most Strong; splice Supporting | as PP3 |
| BP7 | synonymous (not the first base or last 3 bases of an exon) or intronic at or beyond +7/-21, and SpliceAI <= 0.1 | Supporting | Richards 2015; Walker 2023 |
| PP5 | ClinVar P/LP, 2 stars or more, no conflict. Only with `--acmg-allow-pp5-bp6`, else `not_evaluable` | Supporting | Richards 2015; SVI advises against: Biesecker 2018 Genet Med 20:1687 |
| BP6 | ClinVar B/LB, as PP5 | Supporting | as PP5 |

The BS1 threshold is the gene's `bs1_af`, else the Whiffin 2017 maximum
credible AF from the gene's inputs (dominant model: prevalence x allelic
contribution x genetic contribution / penetrance / 2), else 1%. PM2's
threshold is always BS1's divided by 10, so PM2 and BS1 cannot both be met:
the benign statistic is one of the three values the pathogenic statistic
is the maximum of. `tests/test_acmg_population.py` checks about 200,000
combinations of frequencies, AC, FILTER, AN, coverage and thresholds.

PP3 and BP4 apply the band's strength as calibrated (Pejaver 2022: a tool's
maximal strength is committed to), with one cap: BP4 is applied at Strong
(-4) at most. REVEL <= 0.003 is a Very Strong benign band; at -8 it would
reach Benign (<= -7) alone, and one predictor must not classify a variant
B. That record keeps `inputs.band: "BP4_Very Strong"`, sets
`inputs.capped_from: "Very Strong"` and names the cap in its reason. PP3
is not capped. PP3 plus PM1 is capped at 4 points (below, and [Protein
criteria](#protein-criteria)).

### Splice criteria

`cli/acmg_splice.py`, after Walker 2023 (ClinGen SVI Splicing Subgroup,
Am J Hum Genet 110:1046, Figure 4; doi:10.1016/j.ajhg.2023.06.002). The
score is SpliceAI's maximum delta score (DS_AG, DS_AL, DS_DG, DS_DL):
`predictor_scores.spliceai_max` (`annotations load-predictor --source
spliceai`), else a SpliceAI INFO field of the cohort. The precomputed
SpliceAI files need a BaseSpace login and are for academic and
not-for-profit use ([PREDICTORS.md](PREDICTORS.md)). Without a score every
splice route is `not_evaluable`, with `missing_input` naming SpliceAI.

`--acmg-predictor alphamissense|revel|bayesdel|cadd` (default
`alphamissense`) names the one primary predictor; it sets `--predictor`,
and a different `--predictor` on the same command line is refused. The
benchmark classifier reads `VCFCLICK_ACMG_PREDICTOR`.

| Variant | PP3 | BP4 | BP7 |
|---|---|---|---|
| missense (or unknown) | the stronger of the band and SpliceAI >= 0.2, applied once; a tie keeps the band | the band, withdrawn when SpliceAI > 0.1 | not met |
| synonymous | SpliceAI >= 0.2, Supporting | SpliceAI <= 0.1, Supporting | SpliceAI <= 0.1, not the first base or the last 3 bases of an exon |
| intronic | as synonymous | as synonymous | SpliceAI <= 0.1, at or beyond +7 and -21 |
| UTR, non-coding | as synonymous | as synonymous | not met |
| protein change (stop gain, frameshift, in-frame, start or stop loss, +/-1,2 splice) | as synonymous | not met | not met |

- Missense status comes from the INSILICO item, else the consequence
  items, else the transcript models: a variant with no coding base on any
  protein-coding transcript is not missense.
- A missense variant without a SpliceAI score keeps its band: runs without
  SpliceAI (the ERepo benchmark) score missense PP3 and BP4 as before.
- A protein-changing consequence term (on the canonical or the worst
  entry) stops BP4 from SpliceAI and BP7: Walker 2023 calibrated SpliceAI
  without +/-1,2 variants and judges protein impact separately. The
  record names the term in `inputs.protein_change`.
- Walker 2023 recommends BP4 before BP7 and describes the VCEPs applying
  BP7 in addition to BP4; both count (-2 together).
- BP7 reads no conservation score. Walker 2023 cautions against it (no gain
  in negative predictive value, Table S13).
- BP7 reads a transcript of the variant's own gene, as PVS1 does: the MANE
  Select transcript (else MANE Plus Clinical, else the first by id) among
  the PVS1 preparer's models of that gene. When the models left belong to
  more than one gene, the canonical consequence entry's transcript picks
  the gene; without one BP7 is `not_evaluable` (`inputs.location` names
  the genes). An indel uses its whole span, and one that crosses an exon
  boundary is `not_met`. Without transcripts BP7 is `not_evaluable`.
- A variant is synonymous for BP7 when a canonical or worst consequence
  term is `synonymous_variant` and no term changes the protein. A
  `splice_region_variant` listed first (exon bases 2 and 3, for example)
  does not hide it. The first base of the first exon and the last 3 bases
  of the last exon are not excluded: they have no splice site.
- Each PP3 / BP4 record names its route (`inputs.route`: `missense` or
  `splice`) and keeps the other route's state (`inputs.splice_route` or
  `inputs.missense_route`). A withdrawn missense BP4 carries
  `inputs.withdrawn_from`.

### Caps

`apply_caps` in `cli/acmg_points.py` runs after every rule, twice over
without change (`db evidence` and `combine` both call it):

1. Walker 2023: a splice-route PP3 is `not_met` when PVS1 is met on a
   splice leaf (above).
2. Pejaver 2022: PP3 plus PM1 at most 4 points. When both are met above
   that, the pair is lowered down the strength ladder (Very Strong, Strong,
   Moderate, Supporting, not met) to the largest sum <= 4, keeping PP3 as
   high as that sum allows. PP3 Strong with PM1 Moderate keeps PP3 Strong
   and drops PM1 (4); PP3 Moderate with PM1 Strong gives both Moderate
   (4). Each lowered record carries `inputs.capped_from`. The cap reads the
   codes only, so it applies to whatever rule registers PM1.

### Opt-in departures

Two options change the published rules. Both are off by default, and a
run without them writes the same document byte for byte. Each is a
`db evidence --acmg` flag and a `benchmark-acmg run --classifier
vcfclick-acmg` environment variable (`1` on, `0` or unset off; any other
value is refused). When on, `settings` gains the key with value `true`.

| `db evidence` flag | Benchmark variable | `settings` key | Departs from |
|---|---|---|---|
| `--acmg-splice-location-only` | `VCFCLICK_ACMG_SPLICE_LOCATION_ONLY` | `splice_location_only` | Walker 2023 |
| `--acmg-lb-two-supporting` | `VCFCLICK_ACMG_LB_TWO_SUPPORTING` | `lb_two_supporting` | Tavtigian 2020 |

`--acmg-ps4-case-store` is opt-in too ([PS4 from the case
store](#ps4-from-the-case-store)); its `settings` key is
`ps4_case_store` and `VCFCLICK_ACMG_PS4_CASE_STORE=1` is refused by the
benchmark, which has no proband.

`--acmg-splice-location-only` (`cli/acmg_splice.py`): a variant with no
SpliceAI score whose BP7 location test is met (synonymous away from the
exon edges, or intronic at or beyond +7 / -21, on the transcript BP7
reads) gets BP7_Supporting. If it is also not missense and no
consequence term changes the protein, it gets BP4_Supporting from the
splice route too, -2 together. Both records carry `inputs.spliceai` null,
`inputs.splice_location_only` true and the reason `location only (no
splice predictor)`. A loaded SpliceAI score always decides over the
location, both ways: 0.5 leaves both not met, 0.05 meets both by the
usual rule. Walker 2023 applies BP7 and the splice BP4 only beside
SpliceAI <= 0.1. The option is meant for a store with no splice predictor,
such as the open-only CSpec benchmark store, where every such variant is
otherwise `not_evaluable`. A missense variant keeps its band. One
positional fact then gives two criteria: a variant at +8 on a store
without SpliceAI reaches -2 and LB with no predictor behind either point,
and a splice effect the location test cannot see is scored benign. Read
the BP4 half as a dev-measured choice (docs/BENCHMARK.md: BP4 precision
0.711 on dev), not a published rule.

`--acmg-lb-two-supporting` (`cli/acmg_points.combine`): Likely benign
needs a sum of -2 or less, the two Supporting benign criteria of
Richards 2015 Table 5 (BP x 2). A sum above -2 and below 0 is VUS: a lone
BP4_Supporting, or PM2_Supporting beside two Supporting benign criteria.
Tavtigian 2020 puts -1 in LB. A demoted variant's `acmg` gains
`lb_two_supporting` `{"from": "LB", "rule": ...}`, `class` is `VUS`, and
`points` is unchanged. B, P, LP and the BA1 override are unchanged. The
document's `acmg.classes` reads `P >= 10, LP 6..9, VUS -1..5, LB -2..-6,
B <= -7; BA1 forces B (--acmg-lb-two-supporting)` when the option is on.
`db case` and `db rank` take neither option.

### Family criteria

PS2, PM6, PM3, PP1 and BS4 (`cli/acmg_family.py`) read the run's pedigree
and calls. Without one (the ERepo benchmark) they are `not_evaluable`. The
SVI tables score their own evidence points, not Tavtigian points; the SVI
total is in `inputs.svi_points` and maps to a strength: 0.5 Supporting,
1 Moderate, 2 Strong, 4 Very Strong.

| Code | Met when | Source |
|---|---|---|
| PS2 | `db trio` lists it de novo (`INH_DENOVO`), both parents unaffected (PED 1), parentage `ok` (M3, `PARENTAGE`), and the SVI points reach 0.5 | ClinGen SVI Recommendation for de novo Criteria (PS2 & PM6) v1.1 (2018-03-18, updated 2021-05-05), Tables 1-2 |
| PM6 | as PS2 with parentage `not_evaluable` (assumed relationships) | as PS2 |
| PM3 | affected proband (PED 2), the variant meets PM2, and the SVI points reach 0.5 | ClinGen SVI Recommendation for in trans Criterion (PM3) v1.0 (2019-05-02), Tables 1-2 |
| PP1 | cosegregation N reaches a Jarvik cut-off and no affected blood relative with a carrier parent is a non-carrier | Jarvik and Browning 2016 Am J Hum Genet 98:1077, Table 1 |
| BS4 | an affected blood relative with a carrier parent has a stored hom-ref call at a variant the proband carries, or the segregation file counts an affected non-carrier | as PP1 |

PS2 and PM6, points per proband (SVI de novo v1.1 Table 1):

| `--acmg-phenotype-fit` | confirmed (PS2) | assumed (PM6) |
|---|---|---|
| `highly_specific` | 2 | 1 |
| `consistent` | 1 | 0.5 |
| `consistent_heterogeneous` | 0.5 | 0.25 |
| `not_consistent` | 0 | 0 |

- Parentage that fails, or a de novo posterior below 0.9, makes both
  `not_met`. A posterior that cannot be computed (no PL) is recorded and
  does not block.
- A parent who is affected makes both `not_met`. An unknown phenotype (PED
  0) makes them `not_evaluable`.
- Without `--acmg-phenotype-fit` both are `not_evaluable`. The fit is a
  user input until phenotype matching (M10).
- One proband contributes, so PS2 tops out at Strong and PM6 at Moderate.
  The SVI's step down for a de novo in a recessive gene is not applied.

PM3, points per proband (SVI PM3 v1.0 Table 1):

| Other allele | Confirmed in trans | Phase unknown |
|---|---|---|
| Pathogenic | 1.0 | 0.5 (singletons only) |
| Likely pathogenic | 1.0 | 0.25 (singletons only) |
| Homozygous | 0.5 (cap 1.0) | - |
| Uncertain significance | 0.25 (cap 0.5) | 0 |

- Without phase data (or with `--phase off`), in trans means the `db trio`
  comphet model pairs the variant with a half from the other parent:
  parent-confirmed trans counts as phase confirmed.
- On the phase path (below), the partners are the pair verdicts `db trio
  --phase` prints.
- The partner must meet PM2 too. Its class comes from ClinVar in the
  store, else the cohort VCF's `INFO/CLNSIG`; a conflict reads as VUS and
  `Pathogenic/Likely_pathogenic` as LP. No star filter applies (PP5 needs
  2 stars); a multi-valued `CLNSIG` reads its first value.
- A proband scores its best observation. A VUS partner alone (0.25) stays
  below 0.5, so it is `not_met`.
- The phase-unknown column has input only on the phase path of a singleton
  (`db case` and `db rank` on a proband with no declared parent):
  statistical phase there scores 0.5 (P) or 0.25 (LP).
- PM3 is the recessive in-trans criterion. A dominant mode of inheritance
  makes it `not_met`: the caller's mode, or GENE_MOI rows that name only
  dominant modes (AD, XLD, SD). With no mode, or rows naming both, PM3 is
  read and `inputs.moi` is null.
- Homozygous counts only for a diploid call: autosomes, the chrX PAR, and
  non-PAR chrX in a female. A haploid ALT call (male non-PAR chrX, chrY,
  chrM) is stored as gt=2 too, so it scores nothing
  (`inputs.hom_not_counted`). On non-PAR chrX with the proband's sex
  unknown, PM3 is `not_evaluable`.

#### PM3 and phase

When the compound-het phase path runs (the proband has phase data, or a
phase option is given; [PHASE.md](PHASE.md)), PM3's partners are the pair
verdicts of `cli/comphet.py`, the ones `db trio --phase` prints, read
through `cli/acmg_family.pm3_phase`:

| Verdict (`relation`, `basis`, `confidence`, flags) | PM3 phase | SVI PM3 v1.0 column |
|---|---|---|
| any verdict with `conflict` | `conflict`: 0 points, reason "conflict between phase and transmission" | none |
| `cis`, `transmission`, `transmission+phase` or `phase_read_backed` | `cis`: 0 points, reason "in cis (phase)" | none |
| `cis`, `phase_statistical`, `phase_statistical_pedigree` or `phase_statistical_unreliable` | `cis`: 0 points, reason "in cis (statistical phase)" | none |
| `trans`, `transmission` or `transmission+phase`, `confirmed` | `trans_confirmed` | Confirmed in trans (parental testing) |
| `trans`, `phase_read_backed`, `confirmed` | `trans_confirmed` | Confirmed in trans (vcfclick's reading, see below) |
| `trans`, any basis, with `segregation_conflict` (an unaffected parent carries the pair) | `segregation_conflict`: 0 points, reason "unaffected parent carries both variants (segregation conflict)" | none |
| `trans`, `phase_read_backed`, `probable` with `parent_carries_pair`, no `segregation_conflict` | `trans_confirmed` | Confirmed in trans (vcfclick's reading) |
| `trans`, `phase_statistical`, `phase_statistical_pedigree` or `phase_statistical_unreliable` | `unknown` | Phase unknown (scores in a singleton only) |
| `trans`, any other basis and confidence | `unknown` | Phase unknown |
| `unknown` relation, no conflict | no partner | none |

The source. SVI PM3 v1.0 Table 1 has two columns, "Confirmed in trans" and
"Phase unknown". Its Phasing consideration says: "In confirmation of
phasing, if only one parent is tested and found to carry one allele,
variants can be counted as in trans." It names no other method, and it
does not mention sequencing reads or haplotypes. Transmission in a trio is
that parental test. Read-backed phase is two ALT alleles on different
haplotypes of one phase block of the proband's own reads, so the phase is
determined without a parent; vcfclick counts it as confirmed. That is
vcfclick's reading of "confirmed in trans", not a rule the SVI states.
Statistical (population) phase is never confirmed: statistical trans is
phase unknown. A statistical cis call scores 0, as read-backed cis does.

`judge_pair` caps a read-backed pair at `probable` when a sequenced parent
carries both variants (`parent_carries_pair`, the T04 and T18 fixtures: a
variant both parents carry). The cap comes from the parents' genotypes; the
proband's reads still put the pair in trans. When that parent is affected
or of unknown affection (T18: an affected mother), PM3 counts the pair as
confirmed. When that parent is unaffected (`segregation_conflict`, T04: an
unaffected father), a fully penetrant recessive would affect the parent, so
the pair scores 0 with reason "unaffected parent carries both variants
(segregation conflict)"; the flag stays in `phase_flags`.

On the phase path:

- Each partner reading gains `basis`, `confidence` and `phase_flags` (the
  verdict's flags, as `db rank` prints them under `phase.flags`). A
  transmission pair the phase path did not judge (outside its candidate
  set or its `--max-gene-variants` cap) keeps the transmission label, with
  `basis` `transmission` and `phase_flags` null.
- A cis partner, a conflict and a segregation conflict are listed with 0
  points; none makes PM3 `not_evaluable` when their PM2 cannot be judged.
- A daughter's non-PAR chrX pairs are read too (the X-linked model's
  verdicts, `models.xlinked.genes` in `db trio`).
- A partner's `phase` takes five values: `trans_confirmed` and `unknown`
  (as off the phase path), `cis`, `conflict` and `segregation_conflict`. A
  reader that expects two values must handle the other three.
- The record's `rule` adds the phase-path sentence; `source`, the point
  table and the caps (`pm3_total`) do not change.
- The gates differ by command. `db evidence` and `db acmg` run the trio
  document under the registry defaults (GQ 20, DP 10, allele balance
  0.25-0.75). `db rank` runs `broad-first-pass` (GQ 15, DP 8, 0.20-0.80) or
  its `--preset`, and `db case` reads the pairs its rank judged. A male's
  hemizygous chrX floor is half of the DP gate (5 and 4). A call between
  the two gate sets (the XFDP fixture: a father's X call at DP 4) can make a pair's `basis` and `confidence`, and
  so its PM3, differ between `db evidence` and `db rank` / `db case` on the
  same store. `db case` runs its evidence trio document with the phase
  keys of its rank's preset.

`db evidence --acmg`, `db case` and `db rank` read the same verdicts: `db
evidence` takes the `db trio` phase options (`--phase`, `--min-phase-pq`,
...); `db case` passes the pairs its `db rank` judged (the preset's phase
keys); `db rank` prints the PM3 record of each pair candidate's variant as
`variants[].pm3`, outside the score. `db evidence` runs with the default
gates and `db rank` with its preset's, so a call one keeps and the other
drops can still differ.

PP1 and BS4 read `db segregate` on every sibship of the proband's family
(one call per couple with genotyped children), plus the calls of every
genotyped blood relative:

- Dominant: N = (1/2)^m, m the informative meioses `db segregate` counts
  (affected carriers and unaffected non-carriers) in each sibship that
  lists the variant `consistent` or `consistent_inferred`.
- Recessive: N = the product of `p_random` (1/4 per affected, 3/4 per
  unaffected child).
- The proband's own meiosis is left out (the family was ascertained
  through it): one less dominant meiosis, one less factor 1/4.
- One family: N <= 1/8 Supporting, 1/16 Moderate, 1/32 Strong. With
  external families: 1/4, 1/8, 1/16 (Jarvik 2016 Table 1).
- The model is the mode of inheritance (`inputs.moi`, from the caller or
  from GENE_MOI rows naming one mode). Without one, both models are read
  and the weaker reading (the larger N) of those the cohort lists is
  reported (`inputs.model`): the better of two post hoc readings would
  inflate the evidence. A variant in several recessive pairs takes the
  pair with the smallest `p_random`, whatever the listing order.
- Unaffected non-carriers count as informative meioses, as `db segregate`
  counts them. That assumes full penetrance.
- Reduced penetrance: a gene with `reduced_penetrance` true in the gene
  file is read with affected-only counting (Jarvik and Browning 2016): only
  affected carriers' meioses are informative, 1/2 each (dominant) or 1/4
  each (recessive), the proband's left out. Unaffected relatives, carriers
  or not, add nothing. Each sibship is read a second time with
  `db segregate` tolerating unaffected carriers (`inputs.sibships[].hits_rp`;
  status `reduced_penetrance` counts), so an unaffected carrier sibling no
  longer drops the family. Comphet pairs carry no affected count and are
  not read under the flag. `inputs.reduced_penetrance` is true and
  `inputs.counting` names the rule. Without the column, or with it false,
  PP1 is as above.
- The SEGREGATION item keeps one best hit of the proband's sibship, so the
  rule calls `db segregate` again for every sibship.
- X-linked segregation is not read: only the dominant and recessive models,
  which `db segregate` runs on autosomes. Off the autosomes the cohort
  counts no meiosis, so PP1 is met only from external counts and is
  otherwise `not_evaluable`.
- BS4 counts an affected blood relative only when a genotyped parent of
  theirs carries the variant and could have passed it on: an affected
  aunt on the other side of the family says nothing about it. Who passes
  what depends on the contig (`inputs.region`): any carrier parent on
  autosomes and the chrX PAR; on non-PAR chrX the mother, or the father to
  a daughter only (a son's X is his mother's); on chrM the mother only.
  A relative whose sex decides it (non-PAR chrX, only the father carrying)
  leaves BS4 `not_evaluable`. The same rule decides when an affected
  non-carrier voids PP1.
- chrY, a PAR contig label (`chrXY`) and, with an unknown build, the chrX
  bands where GRCh37 and GRCh38 disagree are not read: PP1 and BS4 are
  `not_evaluable` there (pass `db evidence --build`). Non-PAR chrX follows
  the build `db trio` resolved.
- BS4 needs a stored hom-ref call (GQ and DP at the trio gates) for that
  relative. Ingest with `--keep-reference` to store 0/0; an absent row or a
  no-call makes BS4 `not_evaluable`. A phenocopy can mimic BS4 in a common
  or heterogeneous disease (Jarvik 2016).
- BS4 reads affected relatives only. An unaffected carrier is never
  counted against the variant, with or without `reduced_penetrance`: under
  reduced penetrance it is expected. A gene with the flag sets
  `inputs.reduced_penetrance` on the BS4 record.

`--acmg-segregation-file` adds counts from families outside the cohort:

```text
variant	families	informative_meioses	affected_noncarriers	source
chr1:5000000:A:G	2	4	0	PMID 12345
```

A row with meioses and no `families` counts one family. External meioses
multiply N by 1/2 each; an external affected non-carrier meets BS4.

### Protein criteria

PS1, PM5, PM4, BP3, PM1, PP2 and BP1 (`cli/acmg_protein.py`) read the MANE
Select transcript (`annotations load-transcripts`), ClinVar
(`annotations load-clinvar`), the consequence items, and two optional
user files: a repeat mask (`annotations load-repeats`) and a domain BED
(`annotations load-domains`).

| Code | Met when | Strength | Source |
|---|---|---|---|
| PS1 | a ClinVar SNV with 2 stars or more, P or LP, no conflict, at the same MANE Select codon makes the same amino acid change with another nucleotide | Strong for a Pathogenic comparator, Moderate for Likely pathogenic | Richards 2015 Table 3; Walker 2023 AJHG 110:1046 (SpliceAI) |
| PM5 | such a ClinVar SNV makes a different missense change at the codon, and PS1 is not met (a CSpec that switches PS1 off lets PM5 count beside a same-change comparator) | Moderate for Pathogenic, Supporting for Likely pathogenic | Richards 2015 Table 3; Walker 2023 (SpliceAI) |
| PM4 | `stop_lost`; or an in-frame insertion or deletion outside every loaded repeat region; not with PVS1 met | Moderate | Richards 2015 Table 3; Abou Tayoun 2018 |
| BP3 | an in-frame insertion or deletion inside a repeat region and outside every loaded domain and CSpec hotspot | Supporting | Richards 2015 Table 3 |
| PM1 | a missense variant in a CSpec hotspot or a region of the domain BED | Moderate, or the CSpec's | Richards 2015 Table 3; cap: Pejaver 2022 |
| PP2 | a missense variant in a gene a CSpec enables PP2 for | Supporting, or the CSpec's | Richards 2015 Table 3 |
| BP1 | a missense variant in a gene a CSpec enables BP1 for | Supporting, or the CSpec's | Richards 2015 Table 3 |

PS1 and PM5 use the M2 codon key: ClinVar stores `<transcript>:<codon>`
for each SNV in one phase-consistent MANE Select CDS, and the rule
computes the same key for the variant. The variant itself is never its own
comparator. ClinVar stores no amino acid and bcftools csq writes no HGVS,
so both sides are translated from the reference: PS1 and PM5 need
`--fasta`. A VEP or SnpEff `hgvsp` on the MANE transcript is compared with
the translation (`inputs.hgvsp_check`: agrees, disagrees, unreadable or
absent); the translation decides. Each record lists its comparators
(variant, ClinVar id, significance, stars, protein change, SpliceAI).

`not_evaluable` for PS1 and PM5: no transcripts; no MANE Select transcript
at a coding position; two MANE Select CDS at the position (ClinVar keeps no
key there); a CDS whose phases disagree with its lengths; no ClinVar; a
ClinVar loaded before the transcripts (no codon keys: load ClinVar again);
no `--fasta`; a REF that disagrees with the FASTA; an MNV (the key covers
SNVs); an intron or UTR position of a protein-coding transcript (the
splicing PS1 of Walker 2023 compares SpliceAI predictions of both variants
and is not implemented). An indel, a synonymous or a nonsense change, a
change of the initiation codon (PVS1 reads it), or a position outside
every transcript is `not_met`.

Splicing (the PS1 caveat of Richards 2015). With SpliceAI scores loaded
(`annotations load-predictor --source spliceai`), a variant scoring 0.2 or
more is not PS1 and not PM5 (`not_met`: the change may act on splicing;
Richards 2015 Table 3 gives both codes the same caveat), and a
comparator scoring 0.2 or more is left out of PS1 and PM5
(`inputs.excluded_comparators`). 0.2 is the lowest SpliceAI score Walker
2023 gives splice evidence. Without SpliceAI scores the record says
`splice_check: "not checked: no SpliceAI scores loaded"`. The precomputed
SpliceAI files need an Illumina BaseSpace login, so the tests use
synthetic rows only.

The benchmark's leak check (`VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=1`,
`settings.protein_exclude_expert_panel`) leaves ClinVar expert-panel and
practice-guideline records out of the comparators: the ERepo truth set is
those curations. `=dated` gates them by date instead: an expert-panel
comparator stays when its ClinVar `last_evaluated` is before the truth
record's approval date (`settings.inputs.as_of`, set per record by
`benchmark-acmg run`), and is left out on that date, after it or with no
`last_evaluated` (`excluded_comparators[].why` names both dates). The
record's own ClinVar row is never a comparator. A record without an
approval date (the ClinVar truth records) keeps the plain exclusion.
`inputs.as_of` and `comparators[].last_evaluated` appear only under the
gate. Outside the benchmark no record carries `as_of`, so nothing changes.

Splice-site PS1, opt-in (`VCFCLICK_ACMG_SPLICE_PS1=1`, benchmark only;
`settings.splice_ps1`): an SNV outside every CDS, intronic at donor
+1..+6 or acceptor -1..-20 of a protein-coding transcript (the region
BP7's location rule leaves out), is PS1_Supporting when ClinVar has a
P/LP SNV with 2 stars or more and no conflict at the same position with
the same REF and another ALT (`inputs.splice_site`,
`inputs.comparators`). The expert-panel exclusion and the dated gate
apply to these comparators too. SpliceAI is not compared, so this is a
proxy for the Walker 2023 splicing PS1, labelled low precision: 0.56 in
the dev analysis that proposed it; on the 21 dev ERepo records it fires
on, ERepo writes PS1 met on 10, not met on 3 and no PS1 on 8
([BENCHMARK.md](BENCHMARK.md#dated-expert-panel-comparators-and-splice-site-ps1)).
Without a comparator the record stays `not_evaluable`, as with the option
off.

PM4, BP3, PM1, PP2 and BP1 read the consequence on the canonical (MANE)
transcript: `CSQ_CANONICAL`, else `CSQ_WORST` only when its feature is the
MANE Select transcript at the position. A term found only on another
transcript makes the record `not_evaluable` (`missing_input`: "a
consequence on the canonical (MANE) transcript"; `inputs.worst_term` and
`inputs.worst_transcript` name it). `inframe_insertion`,
`inframe_deletion`, and `protein_altering_variant` with a length change
divisible by 3 are in-frame. A deletion is in a repeat or domain when one
of its deleted bases is. An insertion is in one when the base after the
insertion point is: VCF input is left-aligned, so a repeat expansion is
anchored on the base before the repeat, and an insertion anchored on a
repeat's last base lies after it. An in-frame indel without a loaded mask
is `not_evaluable` for both. `stop_lost` is PM4 with or without a mask.
BP3 says `inputs.function_check: "not checked"` when neither a domain BED
nor a CSpec hotspot was available to rule out a functional region.

`annotations load-repeats --file` reads your own UCSC `simpleRepeat.txt.gz`
(Tandem Repeats Finder, every row kept), UCSC `rmsk.txt.gz` (RepeatMasker,
only `Simple_repeat`, `Low_complexity` and `Satellite` rows: an
interspersed SINE or LINE is not a repetitive region in this sense), or a
BED. A file is read as `rmsk` only when column 10 is a strand (`+` or
`-`), so a BED12 with numeric contig names (`1`, `2`) stays a BED;
`load-domains` reads BED rows only. UCSC data are for research use (genome.ucsc.edu/conditions.html):
nothing is downloaded, and the source is recorded with redistribution
`no` ([SOURCES.md](SOURCES.md)).

PM1 comes only from a CSpec hotspot or the user's domain BED, never from a
domain database: the BED is the user's assertion that each region is a
hotspot or a critical, well-established domain without benign variation.
Without either PM1 is `not_evaluable`. PP3 plus PM1 is capped at 4 points
(Pejaver 2022, [Caps](#caps)): beside PP3 up to Strong, PM1 drops to the
strongest strength that fits, or to `not_met` beside PP3 Strong, with
`inputs.capped_from` and the cap named in its reason. A PP3 above Strong
(none of the calibrated bands gives one) is lowered too, so the pair never
passes 4 points.

PP2 and BP1 are gene-level evidence and stay `not_evaluable` ("a CSpec rule
enabling PP2 for the gene") unless a CSpec enables them.

The CSpec hook. `settings.inputs["cspec_protein"]` maps an upper-case gene
symbol to `{"source", "pm1_residues": [[first, last], ...],
"pm1_strength", "pp2", "pp2_strength", "bp1", "bp1_strength", "off"}`.
Residues are 1-based on the MANE Select transcript of that gene; the
variant's residue is the one of its first coding base (the lowest CDS
offset, on either strand). `off` lists the codes
the VCEP does not use for the gene (PS1, PM5, PM4, BP3, PM1): their records
are `not_met` and name the CSpec. `settings.inputs["acmg_generic"]`
true ignores the hook. The CSpec loader fills it; no command line option
reads it yet.

### PVS1

PVS1 (`cli/acmg_pvs1.py`, tree in `cli/pvs1_tree.py`) walks the Abou
Tayoun 2018 decision tree (Hum Mutat 39:1517, Figure 1) on one transcript
and stores the evidence path in `inputs.path`: each node visited, its
question, its answer and the inputs it read. `inputs.leaf` names the leaf.

```bash
vcfclick db evidence fam1 --proband CHILD --acmg --fasta GRCh38.fa.gz
```

It needs `annotations load-transcripts` (GENCODE GFF3: transcripts, exons,
CDS). It reads ClinGen HI (`load-dosage`), ClinVar (`load-clinvar`),
gnomAD (`load-gnomad`) and LOEUF (`load-constraint`, shown, never
decisive). `--fasta` takes an indexed FASTA (`.fai`, and `.gzi` when
bgzipped; `samtools faidx` writes both).

Transcript: the MANE Select transcript of the variant's gene
(`transcript_source: "MANE Select"`). When the variant is not a null
variant there but bcftools csq reports a null consequence on another
transcript, the tree runs on that one with the exon "absent from the
biologically relevant transcript", an N/A leaf. A gene with no MANE Select
transcript in the store uses the transcript bcftools csq reported, taken as
relevant; with no consequence entry either, the one transcript of the gene
at the position (`transcript_source: "the only transcript at the
position ..."`; the mtDNA genes have no MANE Select). A transcript whose
CDS length is not a multiple of 3, or whose first CDS phase is not 0, is
`not_evaluable`, except on chrM, where the CDS may end in a stop codon
that polyadenylation completes (MT-CYB, 1,141 bases). On chrM the stop
codons are those of NCBI translation table 2 (TAA, TAG, AGA, AGG; TGA
reads Trp).

Contig names: the transcript lookup matches every spelling of the
variant's contig (`17` and `chr17`, `MT` and `chrM`), so a cohort and a
GENCODE store that disagree on the `chr` prefix still meet. A contig with
no transcript in the store under any spelling is `not_evaluable`
(`missing_input: "transcripts on contig X"`); a position on a known contig
outside every coding transcript is `not_met` (`NULL0`). A FASTA that cannot
give the transcript's contig (absent, or a short read) makes that variant
`not_evaluable` (`missing_input: "FASTA contig X"`, path node `reference`);
the other variants of the run are not affected.

Variant type, in this order: an exon fully deleted or a symbolic ALT;
a change to a +1, +2, -1 or -2 intronic base; a change to the start codon;
an indel in the CDS whose length is not a multiple of 3 (frameshift); a
premature stop (nonsense: from the FASTA, else from a `stop_gained`
consequence on the transcript). Anything else is `not_met` (leaf `NULL0`).
Bases inserted between an exon's edge base and the intron base next to it
join the exon (the splice site past them is intact), so such an insertion
is read in the exon (a frameshift when its length is not a multiple of 3).
Without the FASTA and without a consequence entry on the transcript, an
SNV in the CDS is `not_evaluable`.

LoF mechanism comes before the tree. Any one of these is enough:

- ClinGen HI score 3 or 30;
- `lof_mechanism` true for the gene in `--acmg-gene-file` (a CSpec or your
  own assertion);
- at least 2 ClinVar P/LP variants, 2 stars or more, no conflict, with a
  nonsense, frameshift or canonical splice INFO/MC, in the transcript's
  span. The variant itself is not counted. With
  `--acmg-pvs1-exclude-expert-panel` (off by default), records reviewed by
  an expert panel or a practice guideline (3 and 4 stars) are left out of
  this count, of the critical-region proxy and of the IC2 upstream check
  below (every ClinVar read of the tree); the path's `mechanism` and
  `critical` nodes record how many
  (`clinvar_expert_excluded`). It is the benchmark's leak-free setting: the
  ClinGen truth set is those curations.

Without any of them PVS1 is `not_evaluable` (leaf `MECH?`), never applied at
a lower strength. `lof_mechanism` false makes it `not_met` (leaf `MECH0`):
the paper applies PVS1 only where LoF is a disease mechanism, and an
explicit "no" is evidence that it does not apply, where the absence of
evidence (`MECH?`) is not. The mechanism node lists in `inputs.basis` every
route that established it (`clingen_hi`, `gene_file`, `clinvar_count`).

| Leaf | Path | Result |
|---|---|---|
| NF1 | nonsense / frameshift, NMD predicted, exon in a relevant transcript | Very Strong |
| NF2 | NMD predicted, exon absent from relevant transcripts | not_met |
| NF3 | NMD escaped, truncated region critical | Strong |
| NF4 | NMD escaped, LoF frequent in the exon or exon not relevant | not_met |
| NF5 | NMD escaped, more than 10% of the protein removed | Strong |
| NF6 | NMD escaped, 10% or less removed | Moderate |
| SS1 | +/-1,2 splice, skipping shifts the frame, NMD, exon relevant | Very Strong |
| SS2 | frameshift, NMD, exon absent from relevant transcripts | not_met |
| SS3 | frameshift, NMD escaped, region critical | Strong |
| SS4 | frameshift, NMD escaped, LoF frequent or exon not relevant | not_met |
| SS5 | frameshift, NMD escaped, more than 10% removed | Strong |
| SS6 | frameshift, NMD escaped, 10% or less removed | Moderate |
| SS7 | skipping keeps the frame, skipped exon critical | Strong |
| SS8 | in frame, LoF frequent in the exon or exon not relevant | not_met |
| SS9 | in frame, more than 10% removed | Strong |
| SS10 | in frame, 10% or less removed | Moderate |
| IC1 | start codon, another MANE transcript starts elsewhere | not_met |
| IC2 | start codon, a pathogenic variant before the next in-frame Met | Moderate |
| IC3 | start codon, none | Supporting |
| DEL | single- or multi-exon deletion: structural variants are out of scope | not_evaluable |

How each question is answered:

- NMD: predicted unless the first base of the new stop codon lies in the
  last exon or in the last 50 bases of the penultimate exon of the
  transcript as altered. A nonsense stop is the variant's codon. A
  frameshift's new stop comes from translating the altered transcript from
  the FASTA; without `--fasta` it is `not_evaluable`, unless the frame
  changes in the last exon or the last 50 bases of the penultimate exon
  (every later stop then escapes NMD). A frame that reaches the transcript
  end without a stop escapes NMD.
- Splicing: a +/-1,2 variant is read as skipping the exon whose site it
  hits; cryptic sites are not modelled. The skipped exon's coding length
  decides the frame; a frameshift's new stop needs the FASTA, as above.
  Skipping the exon that holds the start codon is `not_evaluable`;
  skipping a non-coding exon is `not_met`.
- Critical region (vcfclick's proxy for the curator's judgement): at least
  one ClinVar P/LP variant (2 stars or more, no conflict) with a nonsense or
  frameshift MC downstream of the first altered codon; for in-frame
  skipping, a P/LP missense, in-frame or truncating variant inside the
  skipped exon's CDS. The variant itself is not counted. The paper says
  "critical to protein function", and the ClinGen SVI tree asks the
  curator to specify the regions; vcfclick has no region input, so an
  experimentally defined domain with no ClinVar variant in it is not seen,
  and such a variant falls to the percent-removed leaf. One qualifying
  variant is enough. Two was evaluated on the dev split only (2026-12-17)
  and lowered met/not-met agreement (0.9276 to 0.9254 with the ClinVar
  route on; 0.9166 to 0.9122 with expert panels excluded), so it was not
  adopted ([BENCHMARK.md](BENCHMARK.md#pvs1)).
- LoF frequent in the exon: a frameshift (or, with the FASTA, a stop gain)
  in the exon whose gnomAD benign statistic (`faf95_grpmax`, else
  `af_grpmax`, else `af`) is at or above the gene's BS1 threshold, PASS
  rows only. Only the rows the store holds are read: a store loaded for a
  few regions can miss them (`inputs.path[...].inputs.gnomad_rows_in_exon`).
- Relevant transcript: the MANE Select transcript, as above. Figure 1 asks
  whether the exon is present in biologically relevant transcripts, and
  the ClinGen SVI tree asks the curator to designate them. vcfclick reads presence in the MANE Select
  transcript as "relevant": an exon of MANE Select absent from some other
  transcript still counts as relevant (NF1, not NF2), and no tissue
  expression is read. A curator who knows a second transcript is the
  relevant one decides otherwise; vcfclick has no input for that set.
- More than 10% removed: residues from the first altered codon to the end
  of the reference protein, over its length (stop codon excluded); for
  in-frame skipping, the skipped exon's coding bases over 3.
- Initiation codon: another MANE Select or MANE Plus Clinical transcript of
  the same gene whose start codon the variant does not touch is an
  alternative start (IC1); a transcript of an overlapping gene is not, and
  other non-MANE transcripts are not read. With the FASTA the path records
  each alternative's start codon bases (`inputs.start_codons`). Otherwise the FASTA gives the first in-frame ATG in codons
  2-100 (without `--fasta`, `not_evaluable`); a ClinVar P/LP variant (2
  stars or more) between codon 2 and that Met (codon 100 when there is
  none) gives IC2.

PVS1 and PP3 do not count the same splicing evidence twice: a PP3 met by
the splice route is withdrawn when PVS1 is met on a +/-1,2 splice leaf
(SS1..SS10), after Walker 2023 (Am J Hum Genet 110:1046). The withdrawn
record is `not_met` with `inputs.withdrawn_by` (for example `"PVS1 SS1"`).
A PP3 met by the missense band is kept.

`vcfclick benchmark-acmg pvs1-cases CASE.json ...` runs single cases (a
GFF3, a FASTA, a variant, gene facts) through the same code with a fresh
store each and prints the leaf, state and strength; `benchmark/pvs1_oracle.py`
documents the case format and `tests/fixtures/pvs1/` holds an example.
An independent set of 96 such cases, written from the paper and the ClinGen
SVI slide text without the vcfclick code, agrees on 79. The other 17 are
the readings above: 14 give a relevant-transcript set beyond MANE Select
(exon absent from it, an alternative start), 2 a critical domain with no
ClinVar variant, and 1 expects `not_evaluable` for an explicit
`lof_mechanism` false. The case format lists `relevant_transcripts` and
`critical_regions` under `ignored`.

### User-asserted evidence (PS3, BS3, PS4, PP4)

vcfclick holds no functional assays, case-control studies or clinical
assessments. `--evidence-file` (`cli/acmg_user_evidence.py`) reads them
from the user, one row per observation. Without the file all four records
are `not_evaluable` (`missing_input`: `user evidence (--evidence-file)`);
with it, a variant without a row of the criterion is `not_evaluable` too.

```text
variant	criterion	pmids	assessor	date	odds_path	odds_ratio	ci_lower	probands	controls_with_variant	phenotype_assessment	diagnostic_yield	note
chr1:5000000:A:G	PS3	31892348	lab A	2026-01-02	20							MAVE
chr1:5000000:A:G	PS4	12345,67890	lab A	2026-01-02		6.2	1.8
chr1:5000000:A:G	PS4	23456	lab A	2026-01-02				3	0
chr1:5000000:A:G	PP4	38103548	dr B	2026-01-02						clinic-1	50%
```

`variant`, `criterion`, `pmids`, `assessor` and `date` (YYYY-MM-DD) are
required; the value columns may be left out of the header. `pmids` takes
one or more PubMed ids (`PMID:` prefix allowed). The command refuses the
file, naming the line, when a row has no PMID, no assessor, a bad date, an
unknown criterion, a value column of another criterion, a PS3 row whose
OddsPath is in the BS3 range (or the reverse), or repeats an earlier row
(same variant, criterion, PMID set and values). Two assays or cohorts of
one paper differ in their values and are two rows; the strongest applies.
Counts and PMIDs take ASCII digits only.

A file variant that matches no variant of the run (a non-left-aligned
indel, a contig spelled `chrM` where the cohort has `MT`) is not used: the
run lists it in `acmg.unmatched_evidence` (`variant`, `lines`) and prints a
`note:` on stderr. With `--variant`, every other variant of the file is
listed there.

| Code | Row | Met when | Strength | Source |
|---|---|---|---|---|
| PS3 | `odds_path` | OddsPath > 2.1 | > 350 Very Strong, > 18.7 Strong, > 4.3 Moderate, > 2.1 Supporting | Brnich 2020 Genome Med 12:3, Table 3 (ClinGen SVI) |
| BS3 | `odds_path` | OddsPath < 0.48 | < 0.053 Strong, < 0.23 Moderate (-2), < 0.48 Supporting; never Very Strong | as PS3 |
| PS4 | `odds_ratio`, `ci_lower` | OR (or RR) > 5.0 and the 95% CI lower bound > 1.0 | Strong | Richards 2015 Table 3, PS4 note 1 |
| PS4 | `probands`, `controls_with_variant` | >= 2 unrelated affected probands, 0 controls | Moderate | Richards 2015 Table 3, PS4 note 2 |
| PP4 | `phenotype_assessment` | asserted, and not drawing on the assessment that scaled PS2/PM6 | Supporting | Richards 2015 Table 3 |

An optional `strength` column (Supporting, Moderate, Strong, Very
Strong) asserts a criterion at a strength the assessor read, a VCEP
curation for example:

- A PS3, BS3 or PS4 row gives a strength in place of its values. A row
  with both is refused.
- A PP4 row gives a strength beside its `phenotype_assessment`. The
  asserted strength applies as written, over a CSpec PP4 strength.
- PM3, PS2, PM6, PP1, BS4, BP2 and BP5 rows give only a strength. A blank
  strength is the 2015 default (PS Strong, PM Moderate, PP and BP
  Supporting, BS Strong).
- Benign rows stop at Strong. Stand-alone is refused.

PM3, PS2, PM6, PP1 and BS4 are family rules that read a run. An asserted
row replaces their record only when it is `not_evaluable`: no family run,
or a run that could not read the criterion. A `met` or `not_met` reading
of the run stands. BP2 and BP5 have no rule; an asserted row adds a
record. The record's rule says `user-asserted at a strength`, `inputs.rows`
lists the rows and `inputs.replaces` the rule it replaced. These records
join before the CSpec adjustments and the caps, so a specification that
does not list the strength lowers or drops it as it would a computed one.
A file without a `strength` column reads as before. An asserted PS2 or
PM6 row does not block PP4: the one-assessment rule reads only the de
novo rule's own record, scaled by `--acmg-phenotype-fit`.

```text
variant	criterion	pmids	assessor	date	strength	phenotype_assessment
chr1:5000000:A:G	PM3	31892348	lab A	2026-01-02	Strong
chr1:5000000:A:G	PP4	38103548	dr B	2026-01-02	Moderate	clinic-1
```

The bounds are strict, as in Brnich's Table 3: 2.1 and 0.48 are
indeterminate (`not_met`), 4.3 is Supporting, 18.7 Moderate, 350 Strong,
0.23 Supporting, 0.053 Moderate. Several rows of one criterion: the
strongest applies (Brnich: the best-validated assay). PS3 and BS3 rows of
one variant at equal strength conflict and neither applies; at unequal
strength the stronger applies (Brnich, "Stacking evidence"). Each record
lists every row it read in `inputs.rows` (line, PMIDs, assessor, date,
values, reading) and the line it applied in `inputs.applied_line`.

PS4 has no ClinGen SVI recommendation with a generic proband-count scale;
VCEPs set their own. Note 2 of Richards 2015 ("multiple unrelated
patients ... and its absence in controls ... moderate") is the default.
A CSpec scale replaces it through the hook `register_ps4_scale(fn)`:
`fn(ctx)` returns `([(min_probands, strength), ...], source)` or None.

PP4 rests on one phenotype assessment, named in the row. PS2 and PM6
scale their points by `--acmg-phenotype-fit`, which is also a phenotype
assessment; `--acmg-phenotype-assessment ID` names it. When PS2 or PM6 is
met for the variant and a PP4 row names the same assessment, or the fit
names none, PP4 is `not_met`: `inputs.blocked_by` names the de novo
criterion and the reason says the assessment counts once. This is a
vcfclick rule (M9 plan); Biesecker 2024 says the phenotype of one
individual is used once for PP4. A PP4 row from another individual's
phenotype (a published case) names another assessment and applies. A CSpec
can specify PP4 through `register_pp4_specifier(fn)`: `fn(ctx)` returns
`{"strength", "source", "assessment", "reason"}` or None, and the same
exclusion applies; a CSpec PP4 that names no assessment counts as the
fit's assessment and is blocked.

PP4 is Supporting whatever its values say, unless the row asserts a `strength`. Biesecker 2024 (AJHG 111:24,
doi:10.1016/j.ajhg.2023.11.009) converts a phenotype's diagnostic yield to
points in Table 2 (19.1% is +1, 50.6% +3, 90.2% +6, 99.9% +12), sets a
20% lower limit for PP4 (+1.0) and caps PP1 plus PP4 at +5. A row's
`diagnostic_yield` (a fraction or a percentage) is recorded in
`inputs.assertions[].biesecker_2024` with the Table 2 points, as context
only; the points never enter the sum. The table's +1 row starts at 19.1%
while the text puts PP4's lower limit at "a 20% diagnostic yield": a yield
from 19.1% to under 20% gets +1 from the table and the lower-limit note.
`tests/test_acmg_user_evidence.py` holds all 23 rows of Table 2 as
printed (PMC10806742) and checks each cut. The paper has no gene-count bands:
its scale is diagnostic yield, and locus heterogeneity enters only through
yield (the Bardet-Biedl example).

### PS4 from the case store

`--acmg-ps4-case-store` (opt-in; `db evidence --acmg`, `db case create`
and `reanalyze`; `cli/acmg_case_store.py`) counts, for each variant, the
other cases saved under `$VCFCLICK_HOME/cases/<db>/<case>/case.json`
([CASE.md](CASE.md)) that meet every test below. Nothing outside
`$VCFCLICK_HOME/cases` is read: a case path that resolves elsewhere (a
symlink) is excluded as `outside VCFCLICK_HOME`.

| Test | A stored case counts when | Otherwise (`excluded` reason) |
|---|---|---|
| carrier | its latest run's `db rank` list holds the variant (`rank.candidates[].variants[]`) | not listed |
| this case | it is another case file | this run's own file is not read; another case of this proband: `a case of this proband` |
| readable | the case file passes validation | `unreadable (the case file fails validation)` (the validation text is not kept: it can name samples) |
| affected | its proband's label is `affected` and, on this ingestion, the PED does not call it `unaffected` | `proband not affected` |
| unrelated | its proband is no parent or sibling of this proband, and the two cases do not declare the same family id; family ids are the PED's on this ingestion (parentless samples included), else the stored run's | `a member of this proband's family`, `same family id as this proband` |
| kinship | on this database and ingestion, KING kinship (`db relatedness`, 200,000 sites) is below second degree; with a family id not declared on either side, KING must classify the pair `third-degree` or `unrelated` | `KING kinship K (second-degree): second degree or closer`, `unrelatedness not established: ...` |
| phenotype | the normalised Resnik best-match average of the two HPO term sets is at least 0.6 | `HPO similarity S below the floor 0.6`, `no HPO terms to compare` |
| one individual | per variant, of the eligible carrier cases of one (database, sample), the first by case id whose genotype counts, else the first | `same individual as <case>` |
| genotype | dominant: a het call (gt=2 counts only on X or Y, hemizygous); recessive or unknown: a gt=2 call or a pair the run judged in confirmed trans (`phase.relation` trans, `confidence` confirmed; a trio `comphet` pair off the phase path is trans by transmission); a call with no alt allele never counts | listed in `not_counted` with the genotype |

Unrelatedness must be established, else the case is excluded with
`unrelatedness not established: ...`. A case of another database counts
as unrelated: it is excluded only when both cases declare the same family
id (no kinship is read across databases). A case of another ingestion of
this database needs both family ids declared and different. On this
cohort a pair KING did not score, or a KING refusal of the cohort (too
many samples; `kinship_error` in the block and the record), excludes the
case. A KING error other than a refusal is raised. Each counted case
records how unrelatedness was established in `unrelated_by`: `another
cohort, assumed unrelated` (another database, a family id not declared),
or `family ids differ` / `a family id is not declared`, then `another
cohort, kinship not read`, `KING kinship K (REL) on this cohort` or `KING
kinship not classifiable on this cohort` (too few genome-wide markers;
only with both family ids declared). No reason names a database. A
`db case` run and the MCP and web case views keep a `reason` or
`unrelated_by` only when it matches one of these fixed forms
(`acmg_case_store.allowed_text`); any other text becomes `redacted`, and
`phenotype not compared: ...` loses its detail. A gt=2 call on an autosome counts
as homozygous or hemizygous for a recessive gene: the stored case holds
no sex. When the PED calls this proband `unaffected`, PS4 is
`not_evaluable` (`this proband is not affected (PED)`) with the count.

The similarity (`annotations.phenosim.patient_similarity`) is the
symmetric best-match average of Resnik similarities on the information
content the `db rank` disease method reads (`disease_ic`), divided by the
mean of the two self-similarities: 1 for the same terms, 0 when only the
root is shared. On the synthetic test ontology Seizure against
Focal-onset seizure scores 0.73 and Seizure against Ataxia (only the
nervous-system grouping term shared) 0.56, below the floor. Without HPO
terms for this proband (`--hpo`, the case's terms) or without the disease
method in the store, PS4 is `not_evaluable` (`missing_input`: `phenotype
comparison (...)`).

Points come from the gene's CSpec specification only:

| CSpec PS4 `probands` rule | PS4 |
|---|---|
| none (no spec, `--acmg-generic`, or a spec without a proband count) | `not_evaluable`, reason `no proband-count rule for this gene`; the count is in `inputs.case_store` |
| the count reaches a band (`threshold` probands, `op` `>=`) | `met` at the strongest band reached |
| the count is below every band | `not_met` |
| the spec's entry has `requires: ["PM2"]` and PM2 is not met | `not_met` (`not_evaluable` when PM2 is) |

There is no generic threshold: Richards 2015 note 2 (">= 2 unrelated
probands") applies only to an evidence-file count. The count is the other
cases; this case's proband is not added to it. A curated `probands` entry
carries `requires` in the loader's `combine_with` JSON; the loader refuses
`requires` on any other entry or with a code other than PM2. No shipped
specification has a `probands` entry yet, so every gene is
`not_evaluable` until one is curated. The spec's structured strengths
then apply as to any PS4 (a strength it does not list is lowered).

An evidence-file PS4 row of the variant wins: the record is the file's,
with `inputs.case_store` `not read: the evidence file's PS4 row applies`.
The record's `inputs.case_store` holds `count`, `counted` (case id,
genotype, similarity, `unrelated_by`), `not_counted`, `excluded` (case id
and reason), `moi`, `moi_from`, `hpo_floor`, `similarity_method`,
`hpo_release`, `carriers_from`, `spec_rule` (`spec_id`, `version`,
`source`, `bands`, `requires`), `kinship_error` when KING refused and,
when the spec requires it, `pm2`. With `db case --internal-frequency`, a
met PS4 whose spec requires PM2 is set `not_met` when the internal
frequency withdraws PM2 (`pm2_withdrawn_by`). The reason names the
counted case ids. No stored sample id is written. `db evidence` names
case ids as `<db>/<case>`. A `db case` run names each other case by a
digest: HMAC-SHA256 of the case id under a per-home key,
`$VCFCLICK_HOME/cases/.case_store_key` (32 random bytes, mode 0600,
created on the first run with the option and never printed), cut to 16
hex characters. One case has the same digest in every run of one home, so
`reanalyze` compares runs; a deleted or replaced key file changes every
digest. Back up the key file with `$VCFCLICK_HOME/cases`: without it
the digests cannot be matched to cases again, and the next `reanalyze`
reports every stored case as changed. `db case report` prints each digest
this home's key resolves as its case id on the terminal (`--case-digests`
keeps the digests); a `-o` or `--save` file and the MCP and web views
keep the digests. The MCP `case_show` tool and the web case views show the run
without the block's `cases`, with digests for any case id a PS4 record
holds, with no row `similarity` and with each reason and `unrelated_by` in
the number-free form of the remote evidence call (`HPO similarity below the
floor`, `KING kinship: second degree or closer`, `family ids differ; KING
kinship on this cohort`; `cli/acmg_case_store.redact_case_doc`). `settings` gains
`ps4_case_store` (`cases_read`, `eligible`, `hpo_floor`,
`phenotype_unavailable`) only when the option is on. Without the option
every document is byte-identical to a run before it.

Known limit: a stored case shows a carrier only where its run ranked the
variant (its preset and `--limit`); chDB opens one database per process,
so another cohort's genotypes are not queried. `benchmark-acmg` has no
proband: `VCFCLICK_ACMG_PS4_CASE_STORE=1` is refused there.

### PP4 from the phenotype

`--acmg-pp4-phenotype` (`db evidence --acmg`, `db case create` and
`reanalyze`; benchmark `VCFCLICK_ACMG_PP4_PHENOTYPE=1`, whose records
carry no HPO terms, so PP4 stays `not_evaluable`) computes PP4 from the
proband's HPO terms (`cli/acmg_pp4.py`). Off by default; without it the
document is unchanged byte for byte. Richards 2015 Table 3 PP4:
"Patient's phenotype or family history is highly specific for a disease
with a single genetic etiology". The score is the one `db rank` uses
([RANK.md](RANK.md), [PHENOTYPE.md](PHENOTYPE.md)): the log10 likelihood
ratio of each gene's best disease for the terms (`annotations/phenosim.py`,
`rank_analysis.hpo_ranking`), with the gene-disease rows `db rank` reads
(`rank_analysis.gene_knowledge`). `db evidence` scores the `--hpo` terms;
`db case` reads its own rank's scoring (terms, weights and excluded
terms), so the two give one record for the same terms. `db evidence`
takes no `--hpo-exclude` or `--hpo-weight`: a case made with either
scores its terms differently, and its PP4 record (log10 LR, and so
possibly `met`) differs from the `db evidence --hpo` one.

PP4_Supporting when every condition holds for one of the variant's genes:

| # | Condition | Value | Not met |
|---|---|---|---|
| 1 | the proband has HPO terms the scorer used | - | `not_evaluable`, `missing_input` "the proband's HPO terms (--hpo)" |
| 2a | the gene's best disease is linked to it: a validity loaded for the link is Definitive, Strong or Moderate; a link with no validity (HPO or Orphanet annotation) counts. The link is every gene_disease row of the gene with the disease's own id or a MONDO id it is an exactMatch of (`disease_xref`), so a GenCC or ClinGen validity and mode on the MONDO row count beside the hpoa row | `VALIDITY` | `failed: validity` |
| 2b | no gene scores higher | rank 1 or tied | `failed: not_top` |
| 2c | its log10 LR reaches the floor | `FLOOR_LOG10_LR` 2.0 | `failed: floor` |
| 3 | single aetiology: at most N genes, this one included, score within the margin of it | `MAX_GENES` 1, `MARGIN_LOG10` 6.0 | `failed: heterogeneous` |
| 4 | the variant's inheritance model fits the disease's mode (`rank_analysis.moi_fit`), when both are known | - | `failed: moi` |

The floor is on the Kass and Raftery 1995 Bayes-factor scale (JASA
90:773): a log10 ratio above 2 is "decisive". The sweep found it nearly
inert on this score scale: floors 2 to 6 move precision by under 0.5
points at every margin. The margin is measured: chosen on the train split
of the Phenopacket Store literature cases, checked once on held-out. With
one gene allowed, margin 1.0 fired on 2,189 train cases (20.4% causal) and
margin 6.0 on 258 (49.2%); on held-out, margin 1.0 gave 15.1% and margin
6.0 34.0%, so the margin is partly fit to train. N = 1 reads "single genetic
etiology" as one gene, so a disease of two genes (both score alike) never
meets PP4. Tables, method and caveats:
[BENCHMARK.md](BENCHMARK.md#pp4-from-the-phenotype). `rule_version`
(`pp4-phenotype-2`; `pp4-phenotype-1` used margin 1.0) changes with the
constants. A gene with a Limited validity and
an HPO annotation fails 2a: a loaded validity decides over the annotation.
The variant's model is the `db trio` model its INH items list, else (a
singleton case) the rank's model of the candidates holding it.

The record's `inputs` hold `rule_version`, `terms`, and per gene
`disease_id`, `disease_name`, `log10_lr`, `rank_among_genes`,
`genes_scored`, `competing_genes` (up to 10), `competing_count`, `link`,
`models`, `disease_moi` and `failed`; a met record adds `gene`,
`disease_id`, `log10_lr`, `rank_among_genes` and `competing_genes` of the
gene that met it. `acmg.settings.pp4_phenotype` holds the rule version,
the constants, the terms and the HPO release.

Precedence:

- An evidence-file PP4 row (the curator's) beats the computed PP4, met or
  not. The record is the row's; `inputs.phenotype` keeps the computed
  reading with `superseded: true` and `superseded_by` (`evidence_file`,
  or `cspec` when a registered CSpec PP4 specifier is the claim applied).
- A CSpec applied to the variant decides first. A spec that does not use
  PP4 makes it `not_met` with the spec's reason, with or without HPO
  terms. A spec that uses PP4
  gives its conditions in free text the engine does not read: the
  computed PP4 is `not_evaluable` (`missing_input` names the CSpec), and
  an evidence-file row applies at the spec's strength as above.
- The one-assessment rule: the computed PP4 reads the proband's own
  phenotype, so PS2 or PM6 met with `--acmg-phenotype-fit` makes it
  `not_met` (`inputs.blocked_by`) whatever `--acmg-phenotype-assessment`
  names.
- `db rank` leaves PP4 out of its ACMG feature (`ACMG_FAMILY`), so the
  option never changes the ranked list.

### ClinGen VCEP specifications (CSpec)

`vcfclick annotations load-cspec` loads the ClinGen CSpec registry
(cspec.genome.network): every Released specification into `cspec_specs`,
and one `cspec_rules` row per specification, gene, criterion and strength
band. ClinGen's curated content is CC0 1.0; the attribution
("Clinical Genome Resource, www.clinicalgenome.org") and the access date
are stored. `--dir` loads a saved snapshot (`api_svis.json` and
`svi/GNxxx.json`); without it the registry is fetched, and `--save DIR`
keeps the snapshot.

Two kinds of row:

| `curation_status` | From | Drives |
|---|---|---|
| `structured` | the registry's own applicability and strength fields | which criteria the spec uses and at which strengths |
| `reviewed` | `annotations/cspec_curated.json`, read by hand | AF cut-offs, predictor bands, SpliceAI cut-offs, PM1 residues, PP2 / BP1, PVS1 strengths by leaf, exon or codon |
| `auto` | a curated entry whose specification text changed since it was read | nothing |

The registry gives thresholds only as free text, so the curated file holds
each one with the spec and version it was read from, the strength row, a
quote that must occur in that row's text, the sha256 of the text, and the
registry URL. A newer snapshot with a changed text, a quote no longer in
it, or a new spec version loads the entry as `auto`. Entries were read for
the specifications of the 42 expert panels with at least 30 held-out ERepo
variants (BENCHMARK.md), then the free-text AF cut-offs of nine
specifications, eight of them new (GN013, GN014, GN024, GN081, GN090,
GN125, GN134, GN163; GN011 gained PM2); 130 specifications have at least
one. An AF entry may name the gnomAD value its text reads, `statistic`:
`faf95_grpmax` ("Grpmax FAF", "PopMax filtering AF"), `af_grpmax`
("popmax MAF", "the subpopulation with the highest frequency"), `af`
("total allele frequency", "across gnomAD") or `faf95_grpmax/af_grpmax`
(GN008: the FAF, else every group under the cut-off); stored in
`cspec_rules.population_scope`. An entry that names none keeps the rule's
own statistic. The cardiomyopathy PM2 entries (GN002, GN095, GN098 to
GN103) name none: their cut-off is the upper bound of the 95% CI, which
gnomAD does not give, so PM2 reads the largest of `af`, `af_grpmax` and
the FAF (the FAF is a lower bound). GN125 (BMPR2) reads "gnomAD controls";
the store has no controls subset, so its BS1 and PM2 read the whole of
gnomAD (the entry's note says so). An entry's `op` (`>`, `>=`, `<`, `<=`)
is the comparison BA1, BS1 and PM2 make, so a value exactly at the cut-off
meets ">=" and "<=" and fails ">" and "<". A BS1 band whose text gives a
range ("≥ 0.0001 and < 0.001") carries its upper bound, `threshold_hi` (23
bands), and `threshold_hi_op` `<` when the text excludes the bound (9
bands; absent: `<=`, kept in the `combine_with` JSON). An entry may carry
`moi_scope` (GN014 POLG BS1: AR only). Where a
spec has one criteria code per gene (GN014), an entry with `genes` is
checked against the text of each gene it lists. The loader refuses a file
whose thresholds cross (BA1 below BS1, BS1 Supporting not below BS1, PM2
not below BS1), an AF `op` pointing the wrong way, a statistic not among
the four, a `threshold_hi` not on BS1 or not above its cut-off, and a
`threshold_hi_op` other than `<` or `<=`. It also refuses a snapshot against which
any curated entry would load as `auto` (it names the first five), and the
store keeps the specifications loaded before; `--allow-stale` loads them
anyway, the stale entries as `auto`.

`db evidence --acmg` applies one specification to a variant:

1. **Selection.** The specifications naming the variant's gene, narrowed
   to the disease's MONDO id when the caller knows it (the benchmark's
   truth records do); then a specification written for another mode of
   inheritance than the variant's is dropped. When the variant's
   inheritance is unknown and the gene's specifications differ in it
   (ACTA1, RYR1, VWF), or when specifications of more than one expert
   panel remain (RYR1: Malignant Hyperthermia and Congenital Myopathies),
   none is applied and the record says why. Of the rest the latest approved
   is used. The expert panel of a variant is never read.
2. **Before the rules.** The spec's BA1, BS1 and PM2 cut-offs become the
   gene's parameters (a gene in `--acmg-gene-file` keeps the user's
   values, all of them). PM2 uses its own cut-off (0 for "absent") and an
   allowed gnomAD allele count ("one allele allowed"), never beside a
   filtering AF above BS1's cut-off. A cut-off that names its statistic
   reads that value (`inputs.pathogenic_statistic_from`). A FAF cut-off
   reads a missing FAF as 0 at any AC: gnomAD v4's group-max FAF leaves
   out the founder groups and gives none for an allele seen once or twice
   or found only in those groups. A record of a gnomAD dataset (exomes,
   genomes) with no FAF in the store at all (v2 / v3, which leave the
   column NULL) reads a FAF cut-off on the rule's own statistic instead;
   a v3 file loaded over a v4 file of the same dataset is not told apart. A missing `af_grpmax` falls back to `af`. PM2 on
   a named statistic is `not_met` when BS1 could be met beside it: BS1's
   statistic (a spec BS1 cut-off naming none reads the FAF) past BS1's
   cut-off on a PASS record with AN >= 2,000. PM1 residues and PP2 / BP1 go to the
   protein rules; per-gene SpliceAI cut-offs replace 0.2 / 0.1 in the
   splice route and in BP7.
3. **After the rules.**
   - A spec's BA1 / BS1 cut-off that names no statistic, or names
     `faf95_grpmax`, is a filtering allele frequency: met on another
     statistic (gnomAD gives no FAF95 for a variant seen once or twice) is
     withdrawn. A cut-off that names `af_grpmax` or `af` is read on that
     value (`af_grpmax` missing: `af`) and is not withdrawn.
   - BS1 Supporting from the spec's Supporting band (not beside PM2 met
     after the spec's own changes to it), and the spec's BS1 strength (Very Strong for the Hearing Loss
     recessive genes).
   - BS1 is `not_met` (`action` `ba1_met`) when BA1 is met after the
     spec's changes, and `not_met` (`above_upper_bound`) at a statistic
     past the band's `threshold_hi` (above it, or at it for a
     `threshold_hi_op` `<` band).
   - PP3 / BP4 bands of the spec replace the calibrated band only when the
     band is for the run's primary predictor (`--acmg-predictor`); a spec
     that does not apply PP3 or BP4 to missense variants makes the missense
     route `not_met`.
   - A criterion the spec does not use is `not_met`. A met strength the
     spec does not list drops to the strongest listed strength below it,
     or to `not_met` when none is below; PM2 takes the spec's one listed
     strength. PVS1's tree is unchanged: its strength is capped to the
     strengths the spec lists, unless a PVS1 strength rule of the spec
     (below) gave it.
   - Every changed record gets `inputs.cspec` (`spec_id`, `version`,
     `action`, `from`), the spec in its `source` and the reason. The caps
     run after these changes.
4. PP4 at the spec's strength when the spec lists one and the evidence
   file asserts PP4 for the variant. A criterion that arrives
   `not_evaluable` keeps its `missing_input` under a spec that uses it;
   under a spec that does not use it, or a spec that switches the
   missense route off, it becomes `not_met` and `inputs.cspec.from` says
   `not_evaluable`. No spec's PS4 proband scale is
   curated yet; PS4 keeps Richards 2015. A `probands` entry also scores
   the case-store count of `--acmg-ps4-case-store`
   ([below](#ps4-from-the-case-store)).

**PVS1 strengths the spec states.** Many specifications give PVS1 a
strength by leaf of the Abou Tayoun tree, by exon or by codon range
("nonsense or frameshift variants that disrupt the critical function of
glutamylation in ORF15" is full PVS1 for RPGR, where the tree's NF3 leaf
gives Strong). The curated file holds these as `pvs1_strength` entries,
each with the quote it was read from and the text's sha256 like every
curated row. An entry's `pvs1` block names:

| Key | Meaning |
|---|---|
| `leaves` | tree leaves it covers (`NF1`..`NF6`, `SS1`..`SS10`, `IC1`..`IC3`, `NULL0`; `SS_START`: a +/-1,2 site of the exon holding the start codon, which the tree leaves `not_evaluable`) |
| `variant_types` | optional: `nonsense`, `frameshift`, `splice_donor`, `splice_acceptor`, `start_lost` |
| `exons` | optional, 1-based on the MANE Select transcript: the skipped exon of a splice variant, else the exon of the first changed coding base; `exon_basis` `ptc`: the exon of the new stop codon on the altered transcript ("PTCs in exon 10") |
| `codons` | optional `[first, last]` (`last` null: to the end); `codon_basis` `variant` (the first changed codon, the default) or `ptc` (the new stop codon the tree translated) |
| `readthrough` | optional: `true` for a frameshift whose new frame passes the reference stop codon (CDKL5: full PVS1), `false` for a truncation; without the FASTA it is unknown and matches neither |
| `exon_count`, `protein_length` | the MANE Select transcript the numbers were read against; a store whose transcript differs applies nothing |
| `outcome` | `Very Strong`, `Strong`, `Moderate`, `Supporting` or `not_met` |
| `spec_transcript` | required: the transcript the spec numbers exons and codons on (its `preferredTranscript`, or the one its PVS1 text names) |
| `mane_select`, `mane_refseq` | required / optional: the MANE Select model the rule's numbers are on (GENCODE id, version included) and its MANE RefSeq match |
| `transcript_note` | required when `spec_transcript` is neither MANE id: how its numbers carry over (identical exon structure and coding sequence, or the exact map applied) |
| `renumbered_from` | the spec's own `exons` / `codons` where the rule's were mapped onto MANE Select |

The rule runs on the MANE Select transcript of the spec's own gene only,
and only when the store's transcript id (with its version) is the rule's
`mane_select` or `mane_refseq`. The loader refuses a rule without
`spec_transcript` and `mane_select`, and one whose spec transcript is
another transcript or version with no `transcript_note`. A rule whose
`spec_transcript` the snapshot no longer names (as the spec's transcript
of the gene or in the rule's own text, whole accession and version)
loads as `auto` and applies nothing. A stored rule without `mane_select`
(a store loaded before these keys) applies nothing until `annotations
load-cspec` reloads it. Rules for two different MANE models never tie.

The shipped rules name GENCODE v45 MANE Select models, id and version.
A store whose transcripts come from another GENCODE release can carry
another version of the same model (ENST00000269305.9 in place of .8),
and a rule on it applies nothing. Either case is reported. When a rule
of the variant's spec covers the tree's leaf on the store's MANE Select
model and none is on that model, the PVS1 record keeps the tree's
strength and `inputs.cspec_pvs1_skipped` says why: `skipped: true`,
`spec_id`, `version`, `rules` (how many covered the leaf),
`store_transcript`, `kind` and `reason`. `kind` is `stale_rules` ("rules
stored before the transcript check; rerun annotations load-cspec") or
`transcript_mismatch` ("rules on <ids>, store model <id>", with
`rule_transcripts`). The run then warns once: `db evidence --acmg` adds a
line to `notes` (printed to stderr) and `acmg.cspec_pvs1_skipped` (counts:
`variants`, `stale_rules`, `transcript_mismatch`, `specs`, `reload`); the
`vcfclick-acmg` benchmark classifier adds `warnings` and
`cspec_pvs1_skipped` to its predictions, and `benchmark-acmg run` prints
the warning to stderr and keeps it in `report.json`. A run with nothing
skipped has none of these keys. `annotations load-cspec` with transcripts
loaded prints how many PVS1 strength rules are on a MANE Select model of
the store and warns with the rule ids of the others.
Rules are tried most specific first: the number of variant keys set
(`exons`, `codons`, `variant_types`, `readthrough`), then of transcript
guards (`exon_count`, `protein_length`), then the lower `rule_id`. The
loader refuses two rules of one spec that tie on that rank, can match one
variant and give different outcomes. Where the tree stops before a leaf
for a missing table (ClinVar at the critical-region node: any of NF3-NF6
can follow; gnomAD at the LoF-frequency node: NF4-NF6), each leaf still
reachable picks its rule as above; when every one gets a rule and all
give one outcome, that outcome applies and `matched.possible_leaves`
lists them, else the record stays `not_evaluable`. The record keeps the tree's leaf and path, and
`inputs.cspec_pvs1` gives `spec_id`, `version`, `rule_id`, `matched` (the
leaf, exon, codons and read-through read), `outcome`, `tree` (the tree's
`met` and `strength`), `quote`, `spec_transcript` and, for a mapped
rule, `renumbered_from`; the spec is in its `source` and reason.
The RPGR rule (GN106) covers NF3 only: an ORF15 truncation the tree puts
at NF4 (LoF frequent in the exon), NF5 or NF6 keeps the tree's outcome,
since the spec's text ties full PVS1 to disrupting glutamylation and
gives no ORF15 boundary. The
registry's strength fields do not cap it again. 151 rules from 43
specifications ship (those whose text gives a leaf, exon or codon
strength in words); a spec that refers only to an attached decision tree
gives none. MECP2 (GN036) is left out: its codons are on NM_004992.4,
and the store's MANE Select transcript is a 498-residue isoform. A store
loaded before these entries needs `annotations load-cspec` again.

Each rule's transcript was checked against MANE Select (GENCODE v45,
MANE v1.3 RefSeq match), from the RefSeq records of both:

- 31 specs number on the MANE Select transcript itself (CEP290: its
  GENCODE id).
- 9 name another version of it (TP53, GAA, DICER1, TCF4, FOXG1, IDUA,
  KCNQ1; GCK, whose PVS1 text uses NM_000162.3; FBN1, unversioned, leaf
  rules only). Each has the same exons and coding sequence (NM_000162.3,
  a record without exon features, matches the MANE spliced sequence on
  GRCh38 across all 9 junctions), so the numbers stand.
- 3 name another transcript. SLC9A6 (GN033, NM_006359.2, 669 residues;
  MANE NM_001379110.1, 679): exons 3 and 10 are MANE exons 4 and 11,
  codons 564-601 and 602-669 are 574-611 and 612-679; "up to p.A563"
  (spec codons 1-52 are not on MANE, MANE codons 91-123 and 488-517 are
  not on the spec's) and the initiation-codon rule (MANE's start codon
  is 5' of the spec's) are dropped. UBE3A (GN037, NM_130838.2, 852;
  MANE NM_130839.5, 872): codon c is MANE codon c + 20 and exons 7 and 8
  are 9 and 10; the initiation-codon rule is dropped. NF1 (GN109,
  NM_000267.3): its one rule (initiation codon) names no number, and both
  transcripts share the start codon.
- Both remapped specs also state a strength for a frameshift that reads
  through the stop codon (SLC9A6 Moderate, UBE3A full PVS1), which the
  earlier curation left out; the two rules are added, and the truncation
  bands they would tie with (GN033 Strong, GN037 Strong and Moderate)
  carry `readthrough: false`. Without the FASTA a frameshift's
  read-through is unknown, so neither applies to it.

A map is kept only when every codon of a range lands on consecutive MANE
codons with an identical coding sequence, and an exon has an identical
MANE exon; otherwise the rule is dropped and the tree decides.

When a spec was applied to any variant, the evidence document lists the
`cspec` source (release: the snapshot's access date) and its attribution
line: "ClinGen CSpec registry (cspec.genome.network), Clinical Genome
Resource, www.clinicalgenome.org, accessed DATE, CC0 1.0."

`--acmg-generic` (`VCFCLICK_ACMG_GENERIC=1` in the benchmark) applies the
generic rules only. Known limits: generic BA1 / BS1 compare with `>`,
several specs with `>=`; specs written for gnomAD v2 thresholds are
applied to gnomAD v4.1 filtering AFs; predictor bands for REVEL, CADD or
BayesDel drive nothing in a run whose primary predictor is AlphaMissense
(only GN104 CYP1B1 and GN159 DDX41 give AlphaMissense bands).

### BA1 exception list

Table `acmg_ba1_exceptions` of the annotation store holds the nine variants
of Ghosh 2018 Table 1, the same nine the ClinGen SVI page posts as "BA1
Exception List" (2018-07-30). The paper gives GRCh37 positions; the GRCh38
alleles are the ClinVar records of the listed variation IDs.

| Gene | Variant | ClinVar ID | GRCh38 |
|---|---|---|---|
| ACAD9 | NM_014049.4:c.-44_-41dupTAAG | 1018 | chr3:128879647 C>CTAAG |
| GJB2 | NM_004004.5:c.109G>A (p.Val37Ile) | 17023 | chr13:20189473 C>T |
| HFE | NM_000410.3:c.187C>G (p.His63Asp) | 10 | chr6:26090951 C>G |
| HFE | NM_000410.3:c.845G>A (p.Cys282Tyr) | 9 | chr6:26092913 G>A |
| MEFV | NM_000243.2:c.1105C>T (p.Pro369Ser) | 2551 | chr16:3249586 G>A |
| MEFV | NM_000243.2:c.1223G>A (p.Arg408Gln) | 2552 | chr16:3249468 C>T |
| PIBF1 | NM_006346.2:c.1214G>A (p.Arg405Gln) | 217689 | chr13:72835359 G>A |
| ACADS | NM_000017.3:c.511C>T (p.Arg171Trp) | 3830 | chr12:120737875 C>T |
| BTD | NM_000060.4:c.1330G>C (p.Asp444His) | 1900 | chr3:15645186 G>C |

Every writer connection to the store writes the table. A reader also uses
the list in `annotations/acmg_ba1.py`, so a store without the table never
lets BA1 call one of these benign.

## Remote front-ends

The MCP tool `variant_evidence` and `POST /api/evidence` ([WEB.md](WEB.md))
return the JSON of `db evidence --format json` for the same inputs. They
take `acmg`, `acmg_predictor`, `acmg_allow_pp5_bp6`, `acmg_phenotype_fit`,
`acmg_pvs1_exclude_expert_panel`, `acmg_generic`,
`acmg_splice_location_only`, `acmg_lb_two_supporting`,
`acmg_phenotype_assessment`, `acmg_pp4_phenotype` and `acmg_ps4_case_store`
as the flags of the same names, and `evidence`. An ACMG option without
`acmg` is an `error`, as the CLI refuses it.

- `evidence` is a list of objects with the columns of an `--evidence-file`
  (`pmids` a string or a list), validated by the code that reads the file.
  At most 200 records and 65536 bytes of JSON. A bad record is an
  `error` naming it (`record 2: no PMID; ...`). The document names the
  source `(inline records)` in `acmg.settings.evidence_file`, and each record is the file line below its
  number (record 1 is line 2), so the same rows in a file give the same
  document apart from that name.
- No remote caller makes the server read a file. There is no parameter for
  the evidence file, the gene file, the segregation file or the reference
  FASTA, HPO terms are never `@FILE`, and the web route refuses an unknown
  body field. Without a FASTA the PVS1 nodes and PS1 / PM5 that read it are
  `not_evaluable` with their missing input, as a CLI run without `--fasta`.
- `acmg_ps4_case_store` reads the other cases on the machine, but the
  result holds their digests only: each counted, not counted and excluded
  row keeps `case` (a digest) and an allowlisted `reason`, nothing else (no
  case id or name, genotype, similarity or database name). A digest is
  never resolved to a name remotely; only `db case report` on the terminal
  does that. Its reasons carry no similarity or kinship number. The
  first call creates the per-home key file
  `$VCFCLICK_HOME/cases/.case_store_key` (mode 0600), as `db case` does;
  nothing else is written.
- `proband` and `acmg_phenotype_fit` are at most 256
  characters, `variant` at most 20000 and one `hpo` entry at most 6000. The web route refuses an
  over-long field with 422 and a body whose Content-Length is over 262144
  bytes with 413, before parsing it.

## Gene file

`--acmg-gene-file` is tab-separated with a header naming `gene` and any of:

| Column | Meaning |
|---|---|
| `bs1_af` | BS1 threshold (a VCEP CSpec value or your own maximum credible AF) |
| `prevalence`, `allelic_contribution`, `genetic_contribution`, `penetrance` | Whiffin 2017 inputs, dominant model; used when `bs1_af` is empty |
| `ba1_af` | a gene-specific BA1 threshold; refused when below the gene's BS1 threshold |
| `bs2_early_onset` | true when full penetrance is expected at an early age (BS2) |
| `lof_mechanism` | true: LoF is a disease mechanism of the gene (PVS1 may apply); false: it is not (PVS1 `not_met`) |
| `reduced_penetrance` | true: PP1 counts affected carriers' meioses only (Jarvik 2016); empty or false: full penetrance |
| `source` | where the values come from, echoed in each record's `inputs` |

```text
gene	bs1_af	ba1_af	bs2_early_onset	source
MYH7	0.00004	0.001	false	CSpec MYH7 v2
GJB2			true	my lab
```

Lines starting with `#` are skipped. A variant in several listed genes
uses the gene with the highest BS1 threshold for BA1, BS1, PM2 and BS2
(ties go to the first by name); the records then list every listed gene
in `inputs.gene_file_genes` and the one used in `inputs.gene_params_from`.
A gene with a `bs1_af` above 5% and no `ba1_af` gets its BS1 threshold as
its BA1 threshold.

## JSON

With `--acmg` each variant record gains `acmg`:

```json
"acmg": {
  "criteria": [{"code": "PM2", "direction": "pathogenic", "met": "met",
                "strength": "Supporting", "points": 1, "inputs": {...},
                "missing_input": null, "rule": "...", "source": "...",
                "reason": "absent from gnomAD, median depth 30"}, ...],
  "points": 1, "class": "VUS", "override": null, "met": ["PM2_Supporting"],
  "source": "Tavtigian 2020 Hum Mutat 41:1734 (doi:10.1002/humu.24088)",
  "acmg2015": {"class": "VUS", "rule": "...", "source": "...", "agrees": true}
}
```

and the document gains `acmg` with `banner`, `settings` (thresholds, gene
file, exception list version), `counts` per class and `disagree_with_2015`.
Schema 1.7 ([EVIDENCE.md](EVIDENCE.md)); 1.3 added `phenotype_fit`,
`segregation_file` and `external_segregation_variants` to `settings`; 1.4
added `fasta` and `pvs1_clinvar_mechanism` (true except in the
benchmark's ablation run) to `settings` and the PVS1 record (with `inputs.leaf`,
`inputs.transcript`, `inputs.transcript_source` and `inputs.path`); 1.5
added `pvs1_exclude_expert_panel` and `pvs1_critical_min_clinvar` to
`settings`, `inputs.capped_from` to a capped BP4 record,
`inputs.reduced_penetrance`, `inputs.counting` and
`inputs.sibships[].hits_rp` to PP1 (and `inputs.reduced_penetrance` to
BS4) for a flagged gene, and `n_informative_affected` to each segregate
hit PP1 lists; 1.6 added the BP7 record, `predictor`, `spliceai_pp3` and
`spliceai_bp4` to `settings`, `inputs.route`, `inputs.missense_status`,
`inputs.splice_route` / `inputs.missense_route`, `inputs.protein_change` and `inputs.withdrawn_from`
to PP3 and BP4, `inputs.withdrawn_by` to a PP3 the PVS1 rule withdrew and
`inputs.capped_from` to a PP3 or PM1 lowered by the PP3 + PM1 cap. 1.6 also added the PS1, PM5, PM4, BP3, PM1, PP2 and BP1
records, `inputs.subsumed_by` to a PM4 beside PVS1 and
`protein_exclude_expert_panel` to `settings`; 1.6 also added
`evidence_file`, `user_evidence_rows` and `phenotype_assessment` to
`settings` and the PS3, BS3, PS4 and PP4 records. 1.7 added
`acmg_generic` and `cspec` (the loaded specifications, or null) to
`settings`, `acmg.cspec` to each variant when specifications are loaded
(the spec applied, or `spec_id` null and the reason), and `inputs.cspec`
to a record a spec changed. Without `--acmg` neither key is written.

## Decisions

Recorded 2026-12-17:

- PM2 stays at the BS1 threshold / 10 unless a CSpec gives the gene's
  own PM2 cut-off.
- `lof_mechanism` false gives PVS1 `not_met` (leaf `MECH0`), not
  `not_evaluable`: the gene file is an assertion that LoF is not the
  mechanism.
- The M6 predictor calibration check is accepted as the one-sided check
  Pejaver 2022 and Bergquist 2025 use: each band's likelihood ratio must
  reach its strength's lower bound.
- AlphaMissense is recorded as CC BY 4.0, per Zenodo record 10813168,
  although the file's own header still says CC BY-NC-SA 4.0
  ([PREDICTORS.md](PREDICTORS.md#sources-and-licences)).
- A `db push` bundle keeps failing closed: SIFT and PolyPhen scores and any
  annotation key without a declared licence are stripped.
- BP4 is capped at Strong; PP1 reads a gene-file `reduced_penetrance`;
  duplicate predictor alleles keep the MANE Select row's score; PVS1 can
  leave expert-panel ClinVar records out of its counts; the critical-region
  proxy stays at one ClinVar variant. Each is described above, in
  [PREDICTORS.md](PREDICTORS.md) and in [BENCHMARK.md](BENCHMARK.md#pvs1).
- Protein criteria (M9b): a Likely pathogenic ClinVar comparator lowers
  PS1 to Moderate and PM5 to Supporting; PM5 is not added when PS1 is met
  at the same residue; an in-frame indel without a repeat mask is
  `not_evaluable` for PM4 and BP3; PS1 and PM5 translate from `--fasta`
  instead of reading `hgvsp`, which bcftools csq does not write; PM4 is
  not combined with PVS1 (Abou Tayoun 2018). The Likely pathogenic
  strengths follow the wording of 61 (PS1_Moderate) and 71
  (PM5_Supporting) of the 122 released ClinGen CSpecs read on 2026-12-17.
  These are vcfclick's readings, open to change by a CSpec.

## Adding a criterion

`cli/acmg_criteria.py` holds `CriterionRecord`, `AcmgContext` and the
registry. A rule module registers a function per code with
`@criterion("PS2", PATHOGENIC, source="...")` and is listed in
`RULE_MODULES`; `@preparer(name)` registers a batch lookup over every
variant of a run, whose value a rule reads at `ctx.extra[name]`. Fields
are added to the context and the record, never renamed or removed.

## Benchmark

`benchmark-acmg run --classifier vcfclick-acmg` runs this engine on the
ERepo truth set ([BENCHMARK.md](BENCHMARK.md#vcfclick-acmg-classifier)). It
reads only the annotation store named by `VCFCLICK_ANNOTATIONS_DB`
(`VCFCLICK_ACMG_GENE_FILE` names a gene file); PP5 and BP6 stay off, since
ClinVar is part of the truth.
