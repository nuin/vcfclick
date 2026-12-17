# In silico predictor scores

`vcfclick annotations load-predictor` loads missense and splice predictor
scores into the annotation store table `predictor_scores`. `db evidence`
reads them for its `INSILICO_PATHOGENIC` and `INSILICO_BENIGN` items, with
the calibrated band each score falls in. No ACMG criterion is decided here.

## Sources and licences

| Source (`--source`) | Column | File | Licence (`license_spdx`) | How to obtain |
|---|---|---|---|---|
| `alphamissense` | `alphamissense` | `AlphaMissense_hg38.tsv.gz` | `CC-BY-4.0`, redistribution `attribution` | downloaded from [Zenodo 10813168](https://zenodo.org/records/10813168) when `--file` is omitted; refused unless its sha256 is the pinned one |
| `revel` | `revel` | `revel-v1.3_all_chromosomes.zip` (or the CSV inside) | `LicenseRef-REVEL-non-commercial`, redistribution `no` | your own download from the [REVEL site](https://sites.google.com/site/revelgenomics/downloads) |
| `bayesdel` | `bayesdel_noaf` | a TSV with chrom, pos, ref, alt and `BayesDel_noAF_score` (a dbNSFP extract works) | `LicenseRef-BayesDel-unverified-non-commercial`, redistribution `no` | your own copy |
| `cadd` | `cadd_phred` | `whole_genome_SNVs.tsv.gz` (CADD v1.7) or a region extract, `PHRED` column | `LicenseRef-CADD-non-commercial`, redistribution `no` | your own download from [cadd.gs.washington.edu](https://cadd.gs.washington.edu/download) |
| `spliceai` | `spliceai_max`, `spliceai_detail` | `spliceai_scores.raw.snv.hg38.vcf.gz` (precomputed, INFO/SpliceAI) | `LicenseRef-SpliceAI-academic-non-commercial`, redistribution `no` | your own download from Illumina BaseSpace (login) |

AlphaMissense: the Zenodo record and the AlphaMissense README both license
the predictions under CC BY 4.0. The file's own first lines still read
"Licensed under CC BY-NC-SA 4.0", the licence of the first release; the
bytes are the ones the CC BY 4.0 record lists (md5
`9fd167735f16a1b87da6eb3e4c25fcb5`, sha256
`0516cfd71c0767ac8f9c469252d429000e94e02c008b6e3a46d4b4646fcd3475`). A
download with another hash is deleted and refused. A `--file` with another
hash loads: a notice says the licence is not verified, and its
`annotation_sources` row records the hash, the licence
`LicenseRef-AlphaMissense-unverified` and redistribution `no` (an older
CC BY-NC-SA 4.0 file still circulates). Reports that show a pinned
AlphaMissense score print "AlphaMissense predictions (Cheng et al. 2023,
Science 381:eadg7492), CC BY 4.0"; an unverified one says the licence is
not verified. The pin fixes the bytes, not the licence text inside them.
vcfclick records the pinned file as CC BY 4.0, per the Zenodo record,
although its header says CC BY-NC-SA 4.0 (a decision of 2026-12-17,
[ACMG.md](ACMG.md#decisions)).

REVEL, BayesDel, CADD and SpliceAI are free for non-commercial use only.
vcfclick never downloads them. A load prints a notice, the
`annotation_sources` row says redistribution `no`, and `db evidence` prints a
non-commercial line for each one whose score it shows. The REVEL Zenodo copy
(record 7072866) says ODbL 1.0, and the REVEL site says non-commercial;
vcfclick takes the stricter one.

## Loading

```bash
vcfclick annotations load-predictor --source alphamissense
vcfclick annotations load-predictor --source revel --file revel-v1.3_all_chromosomes.zip
vcfclick annotations load-predictor --source cadd --file whole_genome_SNVs.tsv.gz --genes BRCA1,TP53
vcfclick annotations load-predictor --source spliceai --file spliceai.snv.vcf.gz --regions panel.bed
```

- One column per source. A load fills its own column and leaves the other
  sources' columns alone.
- By default a load replaces its source: the values it loaded before are
  cleared first. `--append` keeps them, to load target genes in batches.
- `--regions BED` or `--genes SYMBOLS` keeps only the rows inside those
  intervals. Gene coordinates come from `refseq_genes` (`annotations load`).
  With a tabix index next to the file (`.tbi` or `.csi`) and `tabix` on
  PATH, only those regions are read. Otherwise the file is scanned once and
  filtered. AlphaMissense ships without an index; `tabix -s 1 -b 2 -e 2
  AlphaMissense_hg38.tsv.gz` makes one in 10 s. With it, `--genes BRCA1,TP53`
  loads 15,032 alleles in 0.8 s, the same rows a full load holds for the
  two genes.
- CADD (87 GB, about 9 billion rows) and SpliceAI precomputed files are
  meant for region loads: a whole-genome load stages every row before it
  writes, which needs disk for all of them.
- Chromosome names are stored `chr`-prefixed (`1`, `chr1` and `MT`, `chrM`
  are the same contig), whichever spelling the file uses. A tabix region
  asks for the name the index lists (`tabix -l`): `chrM` reads `M`, `MT` or
  `chrM`, whichever the file has.
- The store is GRCh38. A file that names GRCh37 is refused: `hg19`,
  `GRCh37`, `b37` or `hs37d5` in its file name, a `##reference` line naming
  them, CADD's `## CADD GRCh37-v1.7` line, or a VCF `##contig` line giving
  chr1 the GRCh37 length (249,250,621). A REVEL file with no `grch38_pos`
  column (REVEL 1.0 has hg19 positions only) is refused too.
  `--assume-grch38` loads such a file and takes its positions as GRCh38.
  A BayesDel extract whose `pos` column holds hg19 positions has no marker
  to check; take dbNSFP's `pos(1-based)` (GRCh38), not `hg19_pos(1-based)`.
- A file that scores an allele more than once (one row per transcript)
  keeps the score of the row on the MANE Select transcript, when the file
  names transcripts (AlphaMissense `transcript_id`, REVEL
  `Ensembl_transcriptid`, several ids joined with `;`) and the store holds
  MANE Select transcripts (`annotations load-transcripts`). Ids compare
  without their version; of several MANE rows the highest score is kept.
  Otherwise, and for files without transcript ids, the highest score is
  kept. `score_rule` maps each source to `mane` or `max` for such an
  allele; an allele scored once has no entry. Load the transcripts first: a
  predictor loaded before them keeps the highest score until it is
  reloaded. The load prints how many alleles took each rule and how many
  MANE scores differ from the highest.
- On the full files with the GENCODE v45 MANE Select set (19,204
  transcripts), 2026-12-17:

  | File | Alleles scored more than once | MANE Select row | Of those, differ from the highest | Highest (no MANE row) |
  |---|---|---|---|---|
  | AlphaMissense hg38 | 603,296 (663,287 extra rows) | 417,833 | 25,643 | 185,463 |
  | REVEL v1.3 | 3,967,090 (4,101,696 extra rows) | 3,150,726 | 997,613 | 816,364 |

- dbNSFP-style cells holding one value per transcript (`0.31;.;0.12`) keep
  the highest number. `NaN` and infinite values are skipped, in the loader
  and in the reader of cohort INFO / CSQ fields.
- SpliceAI: `spliceai_max` is the highest of DS_AG, DS_AL, DS_DG and DS_DL
  over the row's genes; `spliceai_detail` keeps the INFO value.
- `--release` records a release when the file name and header name none
  (REVEL `revel-v1.3...` is `v1.3`, CADD `## CADD GRCh38-v1.7` is
  `v1.7 GRCh38`, SpliceAI `SpliceAIv1.3` is `v1.3`, a dbNSFP file name gives
  `dbNSFP 4.4a`).
- `source_release` in each row maps each filled column's source to its
  release; `annotations sources` shows each source's row.

Memory: DuckDB reads the file as a stream, with `memory_limit` 2 GB and a
temporary spill directory (`VCFCLICK_PREDICTOR_MEMORY` changes the limit). A
load that touches more than 2 million rows rewrites the table sorted by
position; smaller loads update it in place.

Measured on an Apple M3 Max (16 cores), starting from an empty store:

| Load | Rows read | Alleles stored | Wall time | Peak RSS | Store size |
|---|---|---|---|---|---|
| AlphaMissense hg38, full | 71,697,556 | 71,034,269 | 49 to 62 s | 3.0 GB | 382 MB |
| REVEL v1.3, full, after AlphaMissense (table rewritten) | 81,590,735 | 77,489,039 | 93 s | 3.4 GB | 1.0 GB (577 MB live, 377 MB free blocks the next write reuses) |
| AlphaMissense, MANE rule, store with transcripts only (2026-12-17) | 71,697,556 | 71,034,269 | 51 s | 3.1 GB | +384 MB |
| REVEL, MANE rule, after it (table rewritten) | 81,590,735 | 77,489,039 | 76 s | 3.9 GB | +643 MB |

The MANE rule runs inside the same streaming GROUP BY (each row's
transcript ids joined with the MANE set), so it adds no pass over the
file.

Reloading a full source into a store that already holds full AlphaMissense
and REVEL columns (about 79 million rows) rewrites the table through a
full outer join and spilled more than 20 GB of temporary files before a
disk guard stopped it, on this branch and on the code before it
(2026-12-17). To apply the MANE rule to such a store, load the predictors
into a new store that holds the transcripts, or keep that much free disk
for the temporary directory.

## Reading at query time

`db evidence` reads, per variant and per source:

1. `predictor_scores`, when it scores the allele;
2. else an INFO key in `variants.info_extra` written by a dbNSFP-style
   annotator: `AlphaMissense_score`, `REVEL_score`, `BayesDel_noAF_score`,
   `CADD_phred`, `SpliceAI_pred_DS_AG` / `_AL` / `_DG` / `_DL`, with or
   without the SnpSift `dbNSFP_` prefix, or a SpliceAI `SpliceAI=` value;
3. else the same field names inside the raw CSQ or ANN string, over the
   entries for the row's ALT. The field order comes from the `Format:` of
   the ingested VCF's header, read from the path the ingestion recorded;
   when that file has moved, only INFO keys are read and the document's
   `notes` says so. BCSQ (bcftools csq) carries no predictor fields.

Reading the store: one join of the document's variants against
`predictor_scores`. On the 79.5M-row store above, 1, 100 or 1,000 variants
take 0.4 to 0.6 s.

No typed column is added at ingest. A score read from the cohort carries
the source table `variants.info_extra`, the release `ingest <id> (<date>)
(<key or field>)`, and the predictor's licence (dbNSFP-derived values keep
their component's terms). An AlphaMissense score read from the cohort is
licensed `LicenseRef-cohort-annotation`: the annotator's AlphaMissense file
and its hash are unknown, so the CC BY 4.0 release is not assumed, and the
attribution says the licence is that of the cohort's annotation source, not
verified.

## Calibrated bands

`--predictor alphamissense|revel|bayesdel|cadd` on `db evidence` picks the
primary predictor (AlphaMissense by default). Its score's band decides
`met`: `INSILICO_PATHOGENIC` is met for a `PP3_*` band, `INSILICO_BENIGN`
for a `BP4_*` band. Both items carry the band and every score found. The
bands apply to missense variants only: a variant whose consequence entries
hold no missense entry gets no band. CADD scores every SNV, so a CADD score
gets a band only when a consequence entry says missense; with no consequence
entry for the allele both items are `not_evaluable`, `missing_input`
`consequence (missense status)`, and the score stays in `value`.
AlphaMissense, REVEL and BayesDel score missense alleles only: an allele
with no consequence entry still gets their band, and the reason says its
missense status is unknown. `strength` and `points` stay null; a
later classifier decides them, and how many predictors it may count.

| Predictor | BP4 Very Strong | BP4 Strong | BP4 Moderate | BP4 Supporting | PP3 Supporting | PP3 Moderate | PP3 Strong |
|---|---|---|---|---|---|---|---|
| AlphaMissense | | | <= 0.099 | <= 0.169 | >= 0.792 | >= 0.906 | >= 0.990 |
| REVEL | <= 0.003 | <= 0.016 | <= 0.183 | <= 0.290 | >= 0.644 | >= 0.773 | >= 0.932 |
| BayesDel noAF | | | <= -0.36 | <= -0.18 | >= 0.13 | >= 0.27 | >= 0.50 |
| CADD PHRED | | <= 0.15 | <= 17.3 | <= 22.7 | >= 25.3 | >= 28.1 | |

REVEL, BayesDel and CADD: Pejaver et al., Am J Hum Genet 2022;109:2163,
Table 2. AlphaMissense: Bergquist et al., Genet Med 2025;27:101402, Table 1;
its 3-point interval (0.972 to 0.989) is part of Moderate here. The
developer's 0.564 threshold is not a calibrated band.

## Validation

`python -m benchmark.predictor_calibration calibrate` rebuilds the check
below; `spot-check` compares 100 random lines of a source file with the
store. It reads the file with its own parser (fixed column names, its own
chromosome and number parsing), sharing no code with the loader, and draws
the lines before any filter: a line with no position or score is drawn too,
and its allele must then be absent from the store. `--regions BED` limits
the draw to the regions a store was loaded with.

Truth set: ClinVar 2026-12-08, SNVs with a missense molecular consequence,
2 stars or more, P/LP against B/LB, whose Variation ID the 2020-12-19
release does not list (first submitted after 2020). LR+ per band with a 95%
bootstrap interval (2,000 resamples), against the LR+ bounds of its
strength at prior 0.0441 (Pejaver 2022 Table 1: Supporting 2.406, Moderate
5.790, Strong 33.53, Very Strong 1,124; the benign bounds are their
reciprocals).

Of 69,477 2-star missense P/LP and B/LB SNVs, 20,412 are absent from the
2020-12-19 release (782,867 Variation IDs): 7,664 P/LP and 12,748 B/LB. P / B:
variants in the band.

| Band | AlphaMissense P / B | LR+ (95% CI) | REVEL P / B | LR+ (95% CI) | LR+ bounds |
|---|---|---|---|---|---|
| PP3_Strong | 2,108 / 20 | 170.5 (117.1, 287.3) | 2,722 / 20 | 221.6 (150.4, 376.4) | [33.53, 1,124) |
| PP3_Moderate | 2,181 / 129 | 27.36 (23.17, 32.77) | 2,732 / 125 | 35.58 (30.02, 42.75) | [5.790, 33.53) |
| PP3_Supporting | 887 / 150 | 9.568 (8.144, 11.54) | 915 / 217 | 6.864 (5.938, 7.952) | [2.406, 5.790) |
| indeterminate | 1,822 / 2,565 | 1.149 | 1,027 / 2,128 | 0.786 | |
| BP4_Supporting | 157 / 2,631 | 0.097 (0.081, 0.113) | 123 / 2,067 | 0.097 (0.081, 0.115) | (0.1727, 0.4156] |
| BP4_Moderate | 52 / 6,166 | 0.014 (0.010, 0.018) | 74 / 7,241 | 0.017 (0.013, 0.020) | (0.0298, 0.1727] |
| BP4_Strong | | | 0 / 532 | 0.002 (0.001, 0.002), Haldane | (0.0009, 0.0298] |
| BP4_Very Strong | | | 0 / 31 | 0.026 (0.019, 0.040), Haldane | <= 0.0009 |

Inside the published interval, Supporting and Moderate bands: 1 of 8
(AlphaMissense PP3_Moderate). Strong: AlphaMissense PP3_Strong, REVEL
PP3_Strong and BP4_Strong. Every other band falls outside on the stronger
side. Every band reaches its strength (LR+ at or above the PP3 bound, at or
below the BP4 bound), the check Pejaver 2022 and Bergquist 2025 apply to
their ClinVar 2020 sets ("met or exceeded"), except REVEL BP4 Very Strong:
31 benign variants and no pathogenic one cannot show an LR below 0.0009.

`--rare` adds the two Pejaver filters the ClinVar VCF can apply: every
population AF it carries (AF_EXAC, AF_ESP, AF_TGP) below 0.01, and a gene
with at least one P/LP variant. It removes 3,551 benign variants (16,861
left). Inside the interval then: 3 of 8 Supporting and Moderate bands
(AlphaMissense PP3_Moderate 22.89; REVEL PP3_Moderate 29.11, PP3_Supporting
5.674). AlphaMissense PP3_Supporting stays above its range (8.538, CI 7.063
to 10.37), and all four benign Supporting and Moderate bands stay below
theirs (LR+ 0.015 to 0.093). The same bands reach their strength as above.
The remaining gap from Pejaver's sets: they removed the tools' training
variants, and ClinVar submitters may have used these predictors when
classifying, which inflates LR+ on ClinVar.

Spot check, 100 random lines per source (seed 20261214), read with the
independent parser: AlphaMissense 100 of 100 (71,697,556 lines) and REVEL
100 of 100 (82,100,677 lines) match the store, each against the highest
value the file gives the allele.
