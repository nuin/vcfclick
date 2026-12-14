#!/usr/bin/env bash
# Stream the exome regions of the 1000 Genomes high-coverage phased panel
# (GRCh38, 3,202 samples, GT only) for the rank benchmark background pool.
#
#   scripts/fetch_1kgp_exome_background.sh POOL_IDS COARSE_BED EXACT_BED OUTDIR [JOBS] [CHROMS] [PARTS]
#
# POOL_IDS    one sample id per line (`vcfclick benchmark-rank pool` writes it)
# COARSE_BED  padded CDS regions merged across 2 kb gaps: fewer remote seeks
# EXACT_BED   padded CDS regions; cut the fetched records to these
# JOBS        parts fetched at once (default 12)
# CHROMS      space-separated list, default "chr1 .. chr22 chrX"; pass "chr22"
#             for a one-chromosome slice
# PARTS       split each chromosome's regions into this many parts, each its
#             own job (default 4). A remote -R read is bound by request
#             latency, so parallel parts finish sooner.
#
# Each part is fetched with `bcftools view -R <part bed> -S POOL_IDS` into
# OUTDIR/raw_<chrom>_p<k>.vcf.gz (retried 4 times; a part with a .done marker
# is skipped on a rerun), then the parts are joined in order, cut to
# EXACT_BED, split to biallelic records and written to
# OUTDIR/background.vcf.gz. chr22 alone took 11 minutes in one job. For the
# 60-sample pool, whole chromosomes in 8 jobs ran 20 minutes and finished
# none; 4 parts per chromosome in 16 to 24 jobs then finished the rest in
# about 37 minutes, 840,597 records after the cut.
# INFO/AF stays the 3,202-sample frequency (bcftools updates only AC and AN
# on a subset); `benchmark-rank run` writes the superpopulation maximum. The phased panel has no FORMAT/GQ, DP or AD, so the quality
# gates of a preset cannot bind on this background; the run reports that.
set -euo pipefail

POOL=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
COARSE=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
EXACT=$(cd "$(dirname "$3")" && pwd)/$(basename "$3")
OUT=$4 JOBS=${5:-12}
CHROMS=${6:-"chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"}
PARTS=${7:-4}
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
cd "$OUT" # bcftools saves the remote .tbi in the working directory

fetch() {
  local c=$1 k=$2 url f bed n
  if [ "$c" = chrX ]; then
    url=$BASE/1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz
  else
    url=$BASE/1kGP_high_coverage_Illumina.$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
  fi
  f="$OUT/raw_${c}_p$k.vcf.gz"
  [ -e "$f.done" ] && return 0
  # part k of PARTS: an equal share of the chromosome's regions, in order
  bed="$OUT/coarse_${c}_p$k.bed"
  n=$(awk -v c="$c" '$1 == c' "$COARSE" | wc -l)
  awk -v c="$c" '$1 == c' "$COARSE" |
    awk -v k="$k" -v p="$PARTS" -v n="$n" 'NR > int(n * k / p) && NR <= int(n * (k + 1) / p)' >"$bed"
  if [ ! -s "$bed" ]; then
    touch "$f.done"
    return 0
  fi
  for try in 1 2 3 4; do
    if bcftools view -R "$bed" -S "$POOL" --force-samples -Oz -o "$f" "$url" &&
      bcftools index -t -f "$f"; then
      touch "$f.done"
      return 0
    fi
    sleep 10
  done
  echo "$c part $k failed" >&2
  return 1
}
export -f fetch
export POOL COARSE OUT BASE PARTS

for c in $CHROMS; do
  for k in $(seq 0 $((PARTS - 1))); do echo "$c $k"; done
done | xargs -P "$JOBS" -L 1 bash -c 'fetch $0 $1'

files=()
for c in $CHROMS; do
  for k in $(seq 0 $((PARTS - 1))); do
    if [ -s "$OUT/raw_${c}_p$k.vcf.gz" ]; then files+=("$OUT/raw_${c}_p$k.vcf.gz"); fi
  done
done
# -R on overlapping regions can repeat a record: -a -D drops exact duplicates
bcftools concat -a -D "${files[@]}" -Ou |
  bcftools view -T "$EXACT" -Ou |
  bcftools norm -m - -Oz -o "$OUT/background.vcf.gz"
bcftools index -t -f "$OUT/background.vcf.gz"
