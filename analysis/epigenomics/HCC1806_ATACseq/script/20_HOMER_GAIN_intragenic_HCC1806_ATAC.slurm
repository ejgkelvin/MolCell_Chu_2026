#!/bin/bash
#SBATCH -J HCC1806_HOMER_iG
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=16G
#SBATCH -t 0-08:00
#SBATCH -o 09_logs/HCC1806_HOMER_iG.%j.out
#SBATCH -e 09_logs/HCC1806_HOMER_iG.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 19_HOMER_ATAC/runs
mkdir -p 19_HOMER_ATAC/tmp

set +u
source ~/.bashrc
conda activate bedtools_env
set -u

GTF=~/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf
UNION=05_union/HCC1806_ATAC_unionPeaks.bed
GAIN=11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_UP.bed

OUTDIR=19_HOMER_ATAC/runs/HCC1806_ATAC_Tegto_GAIN_intragenic_HOMER
FG=19_HOMER_ATAC/tmp/HCC1806_ATAC_Tegto_GAIN_intragenic_foreground.bed
BG=19_HOMER_ATAC/tmp/HCC1806_ATAC_Tegto_GAIN_intragenic_background.bed

awk -F '\t' 'BEGIN{OFS="\t"}
$0 !~ /^#/ && $3=="gene" {
  chr=$1; start=$4-1; end=$5; strand=$7; attrs=$9
  gene_id=""; gene_name=""
  if (match(attrs, /gene_id "([^"]+)"/, a)) gene_id=a[1]
  if (match(attrs, /gene_name "([^"]+)"/, b)) gene_name=b[1]
  if (start < 0) start = 0
  if (gene_id != "") print chr, start, end, gene_id, gene_name, strand
}' "$GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
> 19_HOMER_ATAC/tmp/hg38.v32.genes.bed

LC_ALL=C sort -k1,1 -k2,2n "$UNION" > 19_HOMER_ATAC/tmp/union.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n "$GAIN"  > 19_HOMER_ATAC/tmp/gain.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n 10_anno/hg38.v32.promoter_TSSpm2kb.canon.bed > 19_HOMER_ATAC/tmp/promoter.sorted.bed
LC_ALL=C sort -k1,1 -k2,2n 19_HOMER_ATAC/tmp/hg38.v32.genes.bed > 19_HOMER_ATAC/tmp/genes.sorted.bed

bedtools intersect -u \
  -a 19_HOMER_ATAC/tmp/union.sorted.bed \
  -b 19_HOMER_ATAC/tmp/genes.sorted.bed \
| bedtools intersect -v \
  -a - \
  -b 19_HOMER_ATAC/tmp/promoter.sorted.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> 19_HOMER_ATAC/tmp/union_intragenic_universe.bed

bedtools intersect -u \
  -a 19_HOMER_ATAC/tmp/gain.sorted.bed \
  -b 19_HOMER_ATAC/tmp/union_intragenic_universe.bed \
| LC_ALL=C sort -k1,1 -k2,2n \
> "$FG"

bedtools intersect -v \
  -a 19_HOMER_ATAC/tmp/union_intragenic_universe.bed \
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
  echo "ERROR: findMotifsGenome.pl still not found in homer_env PATH."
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
