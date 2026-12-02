#!/bin/bash
#SBATCH -J DU145_ATAC_sigHM
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 0-06:00
#SBATCH -o 09_logs/DU145_ATAC_sigHM.%j.out
#SBATCH -e 09_logs/DU145_ATAC_sigHM.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

cd "${SLURM_SUBMIT_DIR}"

mkdir -p 12_signal_defined_heatmaps

BW1=03_bw/DU145DMSO1_aln.tn5shift.CPM.bw
BW2=03_bw/DU145DMSO2_aln.tn5shift.CPM.bw
BW3=03_bw/DU145DMSO3_aln.tn5shift.CPM.bw
BW4=03_bw/DU145PF1_aln.tn5shift.CPM.bw
BW5=03_bw/DU145PF2_aln.tn5shift.CPM.bw
BW6=03_bw/DU145PF3_aln.tn5shift.CPM.bw

UPBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_UP.bed
DOWNBED=11_signal_defined_from_mBW/DU145_ATAC_Tegto_signal_defined_DOWN.bed

computeMatrix reference-point \
  --referencePoint center \
  -R "${UPBED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" "${BW5}" "${BW6}" \
  -a 2000 -b 2000 \
  --binSize 50 \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  -p 4 \
  -o 12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_UP.matrix.gz \
  --outFileSortedRegions 12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_UP.sorted_regions.bed

computeMatrix reference-point \
  --referencePoint center \
  -R "${DOWNBED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" "${BW5}" "${BW6}" \
  -a 2000 -b 2000 \
  --binSize 50 \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  -p 4 \
  -o 12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_DOWN.matrix.gz \
  --outFileSortedRegions 12_signal_defined_heatmaps/DU145_ATAC_Tegto_signal_defined_DOWN.sorted_regions.bed
