#!/usr/bin/env bash
# Build the annotation store of the `vcfclick-acmg` benchmark run in
# docs/BENCHMARK.md ("vcfclick-acmg classifier"), then run the classifier.
#
#   scripts/acmg_benchmark_store.sh regions TRUTH_DIR WORK
#   scripts/acmg_benchmark_store.sh fetch   WORK            (network)
#   scripts/acmg_benchmark_store.sh load    WORK REVEL_ZIP  (local files)
#   scripts/acmg_benchmark_store.sh run     TRUTH_DIR WORK SPLIT
#   scripts/acmg_benchmark_store.sh load-frequencies WORK  (gnomAD and
#       coverage only, into a WORK/store.duckdb holding the predictors)
#   scripts/acmg_benchmark_store.sh load-pvs1 WORK GFF3 CLINVAR_VCF SUMMARY \
#       DOSAGE_TSV CONSTRAINT_TSV   (PVS1 tables, local files)
#   scripts/acmg_benchmark_store.sh run-pvs1 TRUTH_DIR WORK SPLIT GFF3 FASTA
#   scripts/acmg_benchmark_store.sh load-repeats WORK SIMPLEREPEAT  (the PM4 /
#       BP3 repeat mask: your own UCSC hg38 simpleRepeat.txt.gz, from
#       hgdownload.soe.ucsc.edu/goldenPath/hg38/database/; research use)
#   scripts/acmg_benchmark_store.sh open-store SRC_STORE WORK SNAPSHOT  (the
#       open-only CSpec store: a copy of SRC_STORE, the M9b store `load-pvs1`
#       and `load-repeats` built, with REVEL, BayesDel, CADD and SpliceAI
#       set NULL and their source rows removed, then `annotations load-cspec
#       --dir SNAPSHOT`, a saved registry snapshot (`load-cspec --save`))
#   scripts/acmg_benchmark_store.sh run-cspec TRUTH_DIR WORK SPLIT GFF3 FASTA ARM [PROTEIN [CASE]]
#       (ARM cspec or generic; leak-free flags on; output WORK/runs/SPLIT_ARM;
#       PROTEIN 1, the default, or dated: VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL;
#       CASE oracle: --case-evidence-oracle, output WORK/runs/SPLIT_ARM_oracle)
#       (VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=1 on run-pvs1: the
#       leak-free PS1 / PM5 run)
#       (VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1: the leak-free PVS1 run;
#       VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0: the ClinVar route closed)
#
# TRUTH_DIR is the output of `benchmark-acmg truth` (truth version
# 7ec24a0f7d61 for the documented run). WORK holds every file this script
# writes; the store is WORK/store.duckdb. REVEL_ZIP is your own copy of
# revel-v1.3_all_chromosomes.zip (non-commercial licence; not downloaded).
# Needs bcftools, bgzip, tabix and curl; `uv run vcfclick` from the repo.
#
# Sources:
#   gnomAD v4.1 sites, exomes and genomes, per chromosome:
#     https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/{exomes,genomes}/gnomad.{exomes,genomes}.v4.1.sites.<chrom>.vcf.bgz
#     read over tabix-HTTPS for the truth regions only; gnomAD v4.1 has no
#     chrM VCF, so chrM is skipped
#   gnomAD v4.0 exome coverage summary (4.1 GB download):
#     https://storage.googleapis.com/gcp-public-data--gnomad/release/4.0/coverage/exomes/gnomad.exomes.v4.0.coverage.summary.tsv.bgz
#   gnomAD v3.0.1 genome coverage summary (streamed, not stored):
#     https://storage.googleapis.com/gcp-public-data--gnomad/release/3.0.1/coverage/genomes/gnomad.genomes.r3.0.1.coverage.summary.tsv.bgz
#   AlphaMissense hg38, Zenodo 10813168 (downloaded and sha256-checked by
#     `annotations load-predictor --source alphamissense`)
#   REVEL v1.3 (REVEL_ZIP)
#
# Region rule: every truth variant position (both splits, all chromosomes)
# padded by 5 bp on each side; positions at most 1,000 bp apart share one
# region. Truth 7ec24a0f7d61 gives 1,226 regions.
set -euo pipefail

GNOMAD=https://storage.googleapis.com/gcp-public-data--gnomad/release
KEEP='^INFO/AF,INFO/AF_grpmax,INFO/AC,INFO/AN,INFO/nhomalt,INFO/fafmax_faf95_max'
VCFCLICK=(uv run --quiet vcfclick)

usage() { sed -n '5,30p' "$0" >&2; exit 2; }

# Keep the header and the rows of a gnomAD coverage summary (locus chrN:pos
# in column 1, sorted) whose position falls in a region of REG.
covfilter() {
  awk -v REG="$1" '
    BEGIN {
      FS = "\t"
      while ((getline line < REG) > 0) {
        split(line, a, "\t"); c = a[1]; n[c]++
        s[c, n[c]] = a[2] + 0; e[c, n[c]] = a[3] + 0
      }
      cur = ""
    }
    NR == 1 { print; next }
    {
      i = index($1, ":"); c = substr($1, 1, i - 1); p = substr($1, i + 1) + 0
      if (c != cur) { cur = c; k = 1 }
      if (!(c in n)) next
      while (k <= n[c] && e[c, k] < p) k++
      if (k <= n[c] && s[c, k] <= p) print
    }'
}

regions() {
  local truth=$1 work=$2
  mkdir -p "$work/regions"
  python3 -I - "$truth/truth.json" > "$work/regions/truth_regions.tsv" <<'PY'
import collections, json, sys

pos = collections.defaultdict(set)
for r in json.load(open(sys.argv[1]))["records"]:
    c, p, _ref, _alt = r["variant"].split(":")
    pos[c].add(int(p))
for c in sorted(pos):
    ps = sorted(pos[c])
    s = e = ps[0]
    for p in ps[1:]:
        if p - e <= 1000:
            e = p
        else:
            print(f"{c}\t{max(1, s - 5)}\t{e + 5}")
            s = e = p
    print(f"{c}\t{max(1, s - 5)}\t{e + 5}")
PY
  wc -l < "$work/regions/truth_regions.tsv"
}

fetch() {
  local work=$1 reg ds c f
  reg=$work/regions/truth_regions.tsv
  mkdir -p "$work/gnomad" "$work/coverage"
  cd "$work/gnomad"
  for ds in exomes genomes; do
    : > "list.$ds.txt"
    for c in $(cut -f1 "$reg" | sort -u); do
      [ "$c" = chrM ] && continue
      f=gnomad.$ds.v4.1.sites.$c.truth.vcf.bgz
      awk -v c="$c" '$1 == c' "$reg" > "reg.$c.tsv"
      if [ ! -s "$f.done" ]; then
        for try in 1 2 3 4 5; do
          if bcftools view -R "reg.$c.tsv" -Ou \
              "$GNOMAD/4.1/vcf/$ds/gnomad.$ds.v4.1.sites.$c.vcf.bgz" \
            | bcftools annotate -x "$KEEP" -Oz -o "$f"; then
            tabix -f -p vcf "$f" && echo ok > "$f.done" && break
          fi
          sleep 10
        done
        [ -s "$f.done" ] || { echo "fetch failed: $ds $c" >&2; exit 1; }
      fi
      echo "$f" >> "list.$ds.txt"
    done
    bcftools concat -f "list.$ds.txt" -Oz -o "gnomad.$ds.v4.1.sites.truth.vcf.bgz"
    tabix -f -p vcf "gnomad.$ds.v4.1.sites.truth.vcf.bgz"
  done
  cd "$work/coverage"
  curl -sS --retry 10 -o gnomad.exomes.v4.0.coverage.summary.tsv.bgz \
    "$GNOMAD/4.0/coverage/exomes/gnomad.exomes.v4.0.coverage.summary.tsv.bgz"
  bgzip -dc gnomad.exomes.v4.0.coverage.summary.tsv.bgz | covfilter "$reg" \
    | bgzip > gnomad.exomes.v4.0.coverage.truth.tsv.bgz
  # about 3 billion rows: hours with awk
  curl -sS --retry 10 \
    "$GNOMAD/3.0.1/coverage/genomes/gnomad.genomes.r3.0.1.coverage.summary.tsv.bgz" \
    | bgzip -dc | covfilter "$reg" | bgzip > gnomad.genomes.r3.0.1.coverage.truth.tsv.bgz
}

# The predictors are loaded before any transcripts, so an allele a file
# scores twice keeps the highest score (score_rule `max`). For the MANE
# Select rule, load the transcripts first; reloading full predictor columns
# into a full store spills more than 20 GB (docs/PREDICTORS.md).
load() {
  local work=$1 revel=$2
  export VCFCLICK_ANNOTATIONS_DB=$work/store.duckdb
  [ -e "$VCFCLICK_ANNOTATIONS_DB" ] && { echo "$VCFCLICK_ANNOTATIONS_DB exists" >&2; exit 1; }
  "${VCFCLICK[@]}" annotations load-predictor --source alphamissense
  "${VCFCLICK[@]}" annotations load-predictor --source revel --file "$revel"
  load_frequencies "$work"
}

# gnomAD and coverage only, into an existing store (one holding the
# predictor scores already).
load_frequencies() {
  local work=$1
  export VCFCLICK_ANNOTATIONS_DB=$work/store.duckdb
  "${VCFCLICK[@]}" annotations load-gnomad "$work/gnomad/gnomad.exomes.v4.1.sites.truth.vcf.bgz"
  "${VCFCLICK[@]}" annotations load-gnomad "$work/gnomad/gnomad.genomes.v4.1.sites.truth.vcf.bgz"
  "${VCFCLICK[@]}" annotations load-coverage --bin-size 1 \
    --file "$work/coverage/gnomad.exomes.v4.0.coverage.truth.tsv.bgz"
  "${VCFCLICK[@]}" annotations load-coverage --bin-size 1 \
    --file "$work/coverage/gnomad.genomes.r3.0.1.coverage.truth.tsv.bgz"
}

run() {
  local truth=$1 work=$2 split=$3
  VCFCLICK_ANNOTATIONS_DB=$work/store.duckdb VCFCLICK_HOME=$work/home \
    "${VCFCLICK[@]}" benchmark-acmg run --truth "$truth" \
    --classifier vcfclick-acmg --split "$split" -o "$work/runs/$split"
}

# PVS1 (M8): transcripts, ClinVar, ClinGen dosage and constraint, into a
# copy of a store `load` built. Local files: the GENCODE v45 GFF3, the
# ClinVar VCF and variant_summary.txt.gz, ClinGen_gene_curation_list_GRCh38.tsv
# and gnomad.v4.1.2.constraint_metrics.tsv.bgz.
load_pvs1() {
  local work=$1 gff=$2 clinvar=$3 summary=$4 dosage=$5 constraint=$6
  export VCFCLICK_ANNOTATIONS_DB=$work/store.duckdb
  "${VCFCLICK[@]}" annotations load-transcripts --gff "$gff"
  "${VCFCLICK[@]}" annotations load-clinvar --vcf "$clinvar" --summary "$summary"
  "${VCFCLICK[@]}" annotations load-dosage --file "$dosage"
  "${VCFCLICK[@]}" annotations load-constraint --file "$constraint"
}

# The repeat mask of PM4 and BP3 (M9b).
load_repeats() {
  VCFCLICK_ANNOTATIONS_DB=$1/store.duckdb "${VCFCLICK[@]}" annotations load-repeats --file "$2"
}

# The run with the consequence step and PVS1's FASTA.
run_pvs1() {
  local truth=$1 work=$2 split=$3 gff=$4 fasta=$5
  VCFCLICK_ANNOTATIONS_DB=$work/store.duckdb VCFCLICK_HOME=$work/home \
    VCFCLICK_BACKEND=${VCFCLICK_BACKEND:-duckdb} \
    "${VCFCLICK[@]}" benchmark-acmg run --truth "$truth" \
    --classifier vcfclick-acmg --split "$split" --csq-gff "$gff" \
    --fasta "$fasta" -o "$work/runs/$split"
}

# The open-only store of the CSpec run (docs/BENCHMARK.md, "ClinGen CSpec"):
# only AlphaMissense among the predictors.
open_store() {
  local src=$1 work=$2 snap=$3
  export VCFCLICK_ANNOTATIONS_DB=$work/store.duckdb
  [ -e "$VCFCLICK_ANNOTATIONS_DB" ] && { echo "$VCFCLICK_ANNOTATIONS_DB exists" >&2; exit 1; }
  cp "$src" "$VCFCLICK_ANNOTATIONS_DB"
  uv run --quiet python -I - "$VCFCLICK_ANNOTATIONS_DB" <<'PY'
import sys

import duckdb

con = duckdb.connect(sys.argv[1])
con.execute(
    "UPDATE predictor_scores SET revel = NULL, bayesdel_noaf = NULL, "
    "cadd_phred = NULL, spliceai_max = NULL, spliceai_detail = NULL"
)
con.execute(
    "DELETE FROM annotation_sources "
    "WHERE source IN ('revel', 'bayesdel', 'cadd', 'spliceai')"
)
con.execute("CHECKPOINT")
con.close()
PY
  "${VCFCLICK[@]}" annotations load-cspec --dir "$snap"
  uv run --quiet python -I -c \
    'from annotations.predictors import column_counts; print("predictor rows", column_counts())'
}

run_cspec() {
  local truth=$1 work=$2 split=$3 gff=$4 fasta=$5 arm=$6 protein=${7:-1} case=${8:-} generic
  local oracle=() suffix=
  case "$arm" in cspec) generic=0 ;; generic) generic=1 ;; *) usage ;; esac
  case "$protein" in 1 | dated) ;; *) usage ;; esac
  case "$case" in '') ;; oracle) oracle=(--case-evidence-oracle); suffix=_oracle ;; *) usage ;; esac
  VCFCLICK_ACMG_GENERIC=$generic \
    VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1 \
    VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=$protein \
    VCFCLICK_ANNOTATIONS_DB=$work/store.duckdb VCFCLICK_HOME=$work/home_${split}_$arm \
    VCFCLICK_BACKEND=${VCFCLICK_BACKEND:-duckdb} \
    "${VCFCLICK[@]}" benchmark-acmg run --truth "$truth" \
    --classifier vcfclick-acmg --split "$split" --csq-gff "$gff" \
    --fasta "$fasta" ${oracle[@]+"${oracle[@]}"} -o "$work/runs/${split}_$arm$suffix"
}

abs() { mkdir -p "$1" && (cd "$1" && pwd); }

cmd=${1:-}
shift || true
case "$cmd" in
  regions) [ $# -eq 2 ] || usage; regions "$1" "$(abs "$2")" ;;
  fetch) [ $# -eq 1 ] || usage; fetch "$(abs "$1")" ;;
  load) [ $# -eq 2 ] || usage; load "$(abs "$1")" "$2" ;;
  load-frequencies) [ $# -eq 1 ] || usage; load_frequencies "$(abs "$1")" ;;
  run) [ $# -eq 3 ] || usage; run "$1" "$(abs "$2")" "$3" ;;
  load-pvs1) [ $# -eq 6 ] || usage; load_pvs1 "$(abs "$1")" "$2" "$3" "$4" "$5" "$6" ;;
  run-pvs1) [ $# -eq 5 ] || usage; run_pvs1 "$1" "$(abs "$2")" "$3" "$4" "$5" ;;
  load-repeats) [ $# -eq 2 ] || usage; load_repeats "$(abs "$1")" "$2" ;;
  open-store) [ $# -eq 3 ] || usage; open_store "$1" "$(abs "$2")" "$3" ;;
  run-cspec) { [ $# -ge 6 ] && [ $# -le 8 ]; } || usage
    run_cspec "$1" "$(abs "$2")" "$3" "$4" "$5" "$6" "${7:-1}" "${8:-}" ;;
  *) usage ;;
esac
