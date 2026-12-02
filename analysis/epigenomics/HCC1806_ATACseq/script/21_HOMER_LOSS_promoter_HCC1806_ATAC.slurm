#!/bin/bash
#SBATCH -J HCC1806_HOMER_pL
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=16G
#SBATCH -t 0-08:00
#SBATCH -o 09_logs/HCC1806_HOMER_pL.%j.out
#SBATCH -e 09_logs/HCC1806_HOMER_pL.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 19_HOMER_ATAC/runs
mkdir -p 19_HOMER_ATAC/tmp

set +u
source ~/.bashrc
conda activate bedtools_env
set -u

UNION=05_union/HCC1806_ATAC_unionPeaks.bed
LOSS=11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_DOWN.bed

OUTDIR=19_HOMER_ATAC/runs/HCC1806_ATAC_Tegto_LOSS_promoter_HOMER
FG=19_HOMER_ATAC/tmp/HCC1806_ATAC_Tegto_LOSS_promoter_foreground.bed
BG=19_HOMER_ATAC/tmp/HCC1806_ATAC_Tegto_LOSS_promoter_background.bed

LC_ALL=C sort -k1,1 -k2,2n "$UNION" > 19_HOMER_ATAC/tmp/union.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n "$LOSS"  > 19_HOMER_ATAC/tmp/loss.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n 10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed > 19_HOMER_ATAC/tmp/promoter.sorted.bed

# promoter-overlapping union peak universe
bedtools intersect -u \
  -a 19_HOMER_ATAC/tmp/union.sorted.bed \
  -b 19_HOMER_ATAC/tmp/promoter.sorted.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 19_HOMER_ATAC/tmp/union_promoter_universe.bed

# foreground = signal-defined LOSS peaks that overlap promoter universe
bedtools intersect -u \
  -a 19_HOMER_ATAC/tmp/loss.sorted.bed \
  -b 19_HOMER_ATAC/tmp/union_promoter_universe.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$FG"

# background = promoter universe minus foreground
bedtools intersect -v \
  -a 19_HOMER_ATAC/tmp/union_promoter_universe.bed \
  -b "$FG" \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$BG"

echo "Foreground count:"
wc -l "$FG"
echo "Background count:"
wc -l "$BG"

set +u
conda activate homer_env
set -u

if ! command -v findMotifsGenome.pl >/dev/null 2>&1; then
  echo "ERROR: findMotifsGenome.pl not found in homer_env PATH."
  exit 1
fi

rm -rf "$OUTDIR"
mkdir -p "$OUTDIR"

findMotifsGenome.pl \
  "$FG" hg38 "$OUTDIR" \
  -bg "$BG" \
  -size given \
  -mask \
  -p 2

echo "Done:"
echo "  $OUTDIR"
echo "  $OUTDIR/knownResults.txt"
