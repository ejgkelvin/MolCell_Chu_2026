#!/bin/bash
#SBATCH -J MCF7_HOMER_GAIN
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=12G
#SBATCH -t 08:00:00
#SBATCH -o logs/MCF7_HOMER_GAIN.%j.out
#SBATCH -e logs/MCF7_HOMER_GAIN.%j.err

set -eo pipefail

mkdir -p 13_motif_promoter_GAIN logs

GAIN_BED="downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed"
UNIVERSE_BED="counts/H3K27ac_union_peaks.bed"
GTF="$HOME/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"

OUTDIR="13_motif_promoter_GAIN"
PROMOTER_BED="${OUTDIR}/hg38_promoters_TSS2kb.bed"
FOREGROUND="${OUTDIR}/MCF7_GAIN_promoters_foreground.bed"
PROM_UNIVERSE="${OUTDIR}/MCF7_promoter_universe.bed"
BACKGROUND="${OUTDIR}/MCF7_GAIN_promoters_background.bed"
HOMER_OUT="${OUTDIR}/homer_results"

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh

# -----------------------------
# 1) Build promoter BED with bedtools_env
# -----------------------------
set +u
conda activate bedtools_env
set -u

which bedtools

awk -F '\t' 'BEGIN{OFS="\t"}
  $0 !~ /^#/ && $3=="transcript" {
    chr=$1; start=$4; end=$5; strand=$7;

    if(strand=="+"){
      tss=start;
    } else if(strand=="-"){
      tss=end;
    } else {
      next;
    }

    pstart=tss-2000;
    if(pstart<1) pstart=1;
    pend=tss+2000;

    print chr, pstart-1, pend;
  }' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
| bedtools merge -i - \
> "$PROMOTER_BED"

bedtools intersect -u \
  -a "$GAIN_BED" \
  -b "$PROMOTER_BED" \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$FOREGROUND"

bedtools intersect -u \
  -a "$UNIVERSE_BED" \
  -b "$PROMOTER_BED" \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$PROM_UNIVERSE"

bedtools subtract \
  -a "$PROM_UNIVERSE" \
  -b "$FOREGROUND" \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$BACKGROUND"

echo "Foreground n = $(wc -l < "$FOREGROUND")"
echo "Promoter universe n = $(wc -l < "$PROM_UNIVERSE")"
echo "Background n = $(wc -l < "$BACKGROUND")"

# -----------------------------
# 2) Run HOMER with homer_env
# -----------------------------
set +u
conda activate homer_env
set -u

which findMotifsGenome.pl
findMotifsGenome.pl 2>&1 | head -5 || true

findMotifsGenome.pl \
  "$FOREGROUND" \
  hg38 \
  "$HOMER_OUT" \
  -bg "$BACKGROUND" \
  -size given \
  -mask \
  -p 2

echo "Done."
