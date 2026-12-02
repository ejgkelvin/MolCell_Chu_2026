#!/bin/bash
#SBATCH -J HCC1806_ATAC_mat
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 0-06:00
#SBATCH -o 09_logs/HCC1806_ATAC_mat.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_mat.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 12_signal_defined_heatmaps

set +u
source ~/.bashrc
conda activate deeptools_env
set -u

computeMatrix reference-point \
  --referencePoint center \
  -S \
    03_bw/HCC1806DMSO1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO3_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF3_aln.tn5shift.CPM.bw \
  -R 11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_UP.bed \
  -b 2000 \
  -a 2000 \
  --binSize 50 \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  -p 4 \
  -o 12_signal_defined_heatmaps/HCC1806_ATAC_Tegto_signal_defined_UP.matrix.gz

computeMatrix reference-point \
  --referencePoint center \
  -S \
    03_bw/HCC1806DMSO1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO3_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF3_aln.tn5shift.CPM.bw \
  -R 11_signal_defined_from_mBW/HCC1806_ATAC_Tegto_signal_defined_DOWN.bed \
  -b 2000 \
  -a 2000 \
  --binSize 50 \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  -p 4 \
  -o 12_signal_defined_heatmaps/HCC1806_ATAC_Tegto_signal_defined_DOWN.matrix.gz

echo "Done:"
echo "  12_signal_defined_heatmaps/HCC1806_ATAC_Tegto_signal_defined_UP.matrix.gz"
echo "  12_signal_defined_heatmaps/HCC1806_ATAC_Tegto_signal_defined_DOWN.matrix.gz"
