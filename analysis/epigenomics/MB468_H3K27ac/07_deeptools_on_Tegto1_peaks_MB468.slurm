#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-02:00
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH --job-name MB468_H3K27ac_cm_Tegto1Peaks
#SBATCH -o logs/%j.cmTegto1.out
#SBATCH -e logs/%j.cmTegto1.err

set -eo pipefail
mkdir -p logs 07_deeptools_Tegto1Peaks downstream

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

PEAKDIR=04_peaks_macs2
BW=03_bigwig
OUT=07_deeptools_Tegto1Peaks

P="${PEAKDIR}/MB468_Tegto_1_peaks.narrowPeak"
[[ -s "${P}" ]] || { echo "[ERROR] Missing peak file: ${P}" >&2; exit 1; }

# Make a clean BED3 (sorted)
awk 'BEGIN{OFS="\t"} NF>=3 {print $1,$2,$3}' "${P}" \
| LC_ALL=C sort -k1,1 -k2,2n \
> downstream/MB468_Tegto_1.peaks.bed

echo "[INFO] Tegto1 peaks: $(wc -l < downstream/MB468_Tegto_1.peaks.bed)"

# Switch to deepTools
set +u
conda activate deeptools_env
set -u

THREADS=${SLURM_CPUS_PER_TASK:-8}

for bw in \
  ${BW}/MB468_Veh_1.CPM.bw \
  ${BW}/MB468_Veh_2.CPM.bw \
  ${BW}/MB468_Tegto_1.CPM.bw \
  ${BW}/MB468_Tegto_2.CPM.bw
do
  [[ -s "$bw" ]] || { echo "[ERROR] Missing bigWig: $bw" >&2; exit 1; }
done

computeMatrix reference-point \
  --referencePoint center \
  -b 3000 -a 3000 \
  --binSize 25 \
  --sortRegions descend --sortUsing mean \
  --missingDataAsZero \
  -p "${THREADS}" \
  -R downstream/MB468_Tegto_1.peaks.bed \
  -S \
    ${BW}/MB468_Veh_1.CPM.bw \
    ${BW}/MB468_Veh_2.CPM.bw \
    ${BW}/MB468_Tegto_1.CPM.bw \
    ${BW}/MB468_Tegto_2.CPM.bw \
  -o ${OUT}/MB468_on_Tegto1Peaks.matrix.gz \
  --outFileNameMatrix ${OUT}/MB468_on_Tegto1Peaks.matrix.tab \
  --outFileSortedRegions ${OUT}/MB468_on_Tegto1Peaks.sortedRegions.bed

plotHeatmap -m ${OUT}/MB468_on_Tegto1Peaks.matrix.gz \
  -out ${OUT}/MB468_on_Tegto1Peaks.heatmap.pdf \
  --zMax 50

plotProfile -m ${OUT}/MB468_on_Tegto1Peaks.matrix.gz \
  -out ${OUT}/MB468_on_Tegto1Peaks.profile.pdf

echo "[OK] Done: $(date)"
