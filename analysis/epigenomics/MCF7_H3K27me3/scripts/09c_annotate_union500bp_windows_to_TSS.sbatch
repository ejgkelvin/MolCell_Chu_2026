#!/usr/bin/env bash
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -J MCF7_H3K27me3_winAnnot
#SBATCH -o logs/MCF7_H3K27me3_winAnnot.%j.out
#SBATCH -e logs/MCF7_H3K27me3_winAnnot.%j.err

set -euo pipefail

cd /home/cc452/sicinskilab/cc452/MCF7_H3K27me3

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bedtools_env
set -u

SIG_TAB="09_scatter_inputs/chipSignals_MCF7_H3K27me3_unionPeaks_500bp.tab"
TSS_BED="downstream/annotation_bedtools/tss.bed"

OUTDIR="09_scatter_inputs/window_annotation"
WIN_BED="${OUTDIR}/chipSignals_MCF7_H3K27me3_unionPeaks_500bp.windows.bed"
WIN_SORTED="${OUTDIR}/chipSignals_MCF7_H3K27me3_unionPeaks_500bp.windows.sorted.bed"
TSS_SORTED="${OUTDIR}/tss.sorted.bed"
OUT_ANNOT="${OUTDIR}/chipSignals_MCF7_H3K27me3_unionPeaks_500bp.closestTSS.tsv"

test -s "${SIG_TAB}"
test -s "${TSS_BED}"

# build exact BED from the signal table windows
awk 'BEGIN{FS=OFS="\t"}
NR==1 {next}
{
  print $1, $2, $3, "win_" NR-1
}' "${SIG_TAB}" > "${WIN_BED}"

LC_ALL=C sort -k1,1 -k2,2n "${WIN_BED}" > "${WIN_SORTED}"
LC_ALL=C sort -k1,1 -k2,2n "${TSS_BED}" > "${TSS_SORTED}"

bedtools closest \
  -a "${WIN_SORTED}" \
  -b "${TSS_SORTED}" \
  -D a \
  -t first \
  > "${OUT_ANNOT}"

echo "Wrote: ${OUT_ANNOT}"
echo
echo "Line count:"
wc -l "${OUT_ANNOT}"
echo
echo "Preview:"
head -5 "${OUT_ANNOT}"
