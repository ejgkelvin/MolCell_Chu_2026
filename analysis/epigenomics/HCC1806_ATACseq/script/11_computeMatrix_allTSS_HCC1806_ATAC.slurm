#!/bin/bash
#SBATCH -J HCC1806_ATAC_TSS
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 0-08:00
#SBATCH -o 09_logs/HCC1806_ATAC_TSS.%j.out
#SBATCH -e 09_logs/HCC1806_ATAC_TSS.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

mkdir -p 08_tss

set +u
source ~/.bashrc
conda activate deeptools_env
set -u

computeMatrix reference-point \
  --referencePoint TSS \
  -S \
    03_bw/HCC1806DMSO1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806DMSO3_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF1_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF2_aln.tn5shift.CPM.bw \
    03_bw/HCC1806PF3_aln.tn5shift.CPM.bw \
  -R 10_anno/hg38.v32.TSS.transcripts.1bp.canon.bed \
  -b 2000 \
  -a 2000 \
  --binSize 50 \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  -p 4 \
  -o 08_tss/HCC1806_ATAC_allTSS.matrix.gz

echo "Done:"
echo "  08_tss/HCC1806_ATAC_allTSS.matrix.gz"
