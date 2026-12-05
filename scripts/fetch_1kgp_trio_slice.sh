#!/usr/bin/env bash
# Stream a region of 1000 Genomes high-coverage chr22 for a list of samples.
#
#   scripts/fetch_1kgp_trio_slice.sh SAMPLES REGION_START REGION_END OUTDIR [JOBS]
#
# The remote VCF holds 3,202 samples, so bcftools reads every sample column of
# each record and keeps the listed ones (chr22:20,000,000-36,300,000 for 60 samples took 63 minutes with 8 jobs and
# left a 323 MB file).
# The region is cut into 1 Mb chunks fetched JOBS at a time (default 6), each
# written to OUTDIR/chunk_<start>.vcf.gz, then joined and split to biallelic
# records in OUTDIR/slice.norm.vcf.gz. Nothing else is stored.
set -euo pipefail

SAMPLES=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
START=$2 END=$3 OUT=$4 JOBS=${5:-6}
URL=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.vcf.gz
CHUNK=1000000
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
# bcftools saves the remote .tbi in the working directory: work inside OUT
cd "$OUT"

fetch() {
  local s=$1 e=$2 f
  f="$OUT/chunk_$(printf %09d "$s").vcf.gz"
  [ -s "$f.done" ] && return 0
  for try in 1 2 3 4; do
    if bcftools view -r "chr22:$s-$e" -S "$SAMPLES" --force-samples -Oz -o "$f" "$URL" &&
      bcftools index -t -f "$f"; then
      touch "$f.done"
      return 0
    fi
    sleep 5
  done
  echo "chunk $s failed" >&2
  return 1
}
export -f fetch
export SAMPLES URL OUT

s=$START
while [ "$s" -le "$END" ]; do
  e=$((s + CHUNK - 1))
  [ "$e" -gt "$END" ] && e=$END
  echo "$s $e"
  s=$((e + 1))
done | xargs -P "$JOBS" -L 1 bash -c 'fetch $0 $1'

# Records on a chunk boundary belong to one chunk only (-r selects by start position
# for SNVs, but a deletion starting before the boundary can overlap two), so the
# join drops exact duplicates.
bcftools concat -a -D "$OUT"/chunk_*.vcf.gz -Ou |
  bcftools norm -m - -Oz -o "$OUT/slice.norm.vcf.gz"
bcftools index -t -f "$OUT/slice.norm.vcf.gz"
