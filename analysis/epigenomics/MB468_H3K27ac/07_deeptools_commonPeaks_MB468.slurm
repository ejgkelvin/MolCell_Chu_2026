#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-02:00
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH --job-name MB468_H3K27ac_commonPeaks
#SBATCH -o logs/%j.commonPeaks.out
#SBATCH -e logs/%j.commonPeaks.err

set -eo pipefail
mkdir -p logs 07_deeptools_commonPeaks downstream

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bedtools_env
set -u

PEAKDIR=04_peaks_macs2
BW=03_bigwig
OUT=07_deeptools_commonPeaks

# Inputs
P1="${PEAKDIR}/MB468_Veh_1_peaks.narrowPeak"
P2="${PEAKDIR}/MB468_Veh_2_peaks.narrowPeak"
P3="${PEAKDIR}/MB468_Tegto_1_peaks.narrowPeak"
P4="${PEAKDIR}/MB468_Tegto_2_peaks.narrowPeak"

for f in "$P1" "$P2" "$P3" "$P4"; do
  [[ -s "$f" ]] || { echo "[ERROR] Missing peak file: $f" >&2; exit 1; }
done

# Build "common peaks" = overlap in all 4
# Step1: keep BED3 + sort
to_bed3_sorted () {
  local in="$1"
  local out="$2"
  awk 'BEGIN{OFS="\t"} NF>=3 {print $1,$2,$3}' "$in" \
  | LC_ALL=C sort -k1,1 -k2,2n > "$out"
}

to_bed3_sorted "$P1" downstream/MB468_Veh_1.peaks.bed
to_bed3_sorted "$P2" downstream/MB468_Veh_2.peaks.bed
to_bed3_sorted "$P3" downstream/MB468_Tegto_1.peaks.bed
to_bed3_sorted "$P4" downstream/MB468_Tegto_2.peaks.bed

# multiinter: segments shared by all 4 peak sets (count==4)
bedtools multiinter -i \
  downstream/MB468_Veh_1.peaks.bed \
  downstream/MB468_Veh_2.peaks.bed \
  downstream/MB468_Tegto_1.peaks.bed \
  downstream/MB468_Tegto_2.peaks.bed \
| awk 'BEGIN{OFS="\t"} $4==4 {print $1,$2,$3}' \
> downstream/MB468_commonPeaks_all4.bed

# Merge adjacent segments
LC_ALL=C sort -k1,1 -k2,2n downstream/MB468_commonPeaks_all4.bed \
| bedtools merge -i - \
> downstream/MB468_commonPeaks_all4.merged.bed

echo "[INFO] Common peak segments (raw):   $(wc -l < downstream/MB468_commonPeaks_all4.bed)"
echo "[INFO] Common peak segments (merge): $(wc -l < downstream/MB468_commonPeaks_all4.merged.bed)"

# Switch to deepTools env for computeMatrix/plotHeatmap/plotProfile
set +u
conda activate deeptools_env
set -u

THREADS=${SLURM_CPUS_PER_TASK:-8}

# BigWigs (CPM) — must exist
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
  -R downstream/MB468_commonPeaks_all4.merged.bed \
  -S \
    ${BW}/MB468_Veh_1.CPM.bw \
    ${BW}/MB468_Veh_2.CPM.bw \
    ${BW}/MB468_Tegto_1.CPM.bw \
    ${BW}/MB468_Tegto_2.CPM.bw \
  -o ${OUT}/MB468_commonPeaks_all4.matrix.gz \
  --outFileNameMatrix ${OUT}/MB468_commonPeaks_all4.matrix.tab \
  --outFileSortedRegions ${OUT}/MB468_commonPeaks_all4.sortedRegions.bed

plotHeatmap -m ${OUT}/MB468_commonPeaks_all4.matrix.gz \
  -out ${OUT}/MB468_commonPeaks_all4.heatmap.pdf \
  --zMax 50

plotProfile -m ${OUT}/MB468_commonPeaks_all4.matrix.gz \
  -out ${OUT}/MB468_commonPeaks_all4.profile.pdf

echo "[OK] Done: $(date)"
