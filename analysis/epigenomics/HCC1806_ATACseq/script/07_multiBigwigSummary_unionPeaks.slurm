#!/bin/bash
#SBATCH -J HCC1806_ATAC_mBW
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH -t 0-04:00
#SBATCH -o 09_logs/HCC1806_ATAC_mBW.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_mBW.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 08_multiBW_peaks

set +u
source ~/.bashrc
conda activate deeptools_env
set -u

multiBigwigSummary BED-file \
  --bwfiles \
    03_bw/HCC1806DMSO1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO3_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF3_aln.tn5shift.CPM.bw \
  --BED 05_union/HCC1806_ATAC_unionPeaks.bed \
  --outFileName 08_multiBW_peaks/HCC1806_ATAC_unionPeaks_CPM.npz \
  --outRawCounts 08_multiBW_peaks/HCC1806_ATAC_unionPeaks_CPM.mBW.tab \
  -p 4

echo "Done: 08_multiBW_peaks/HCC1806_ATAC_unionPeaks_CPM.mBW.tab"
