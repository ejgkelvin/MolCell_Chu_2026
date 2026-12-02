#!/bin/bash
#SBATCH -J H3K27ac_dt_GAINLOSS
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -o slurm_dt_GAINLOSS_%j.out
#SBATCH -e slurm_dt_GAINLOSS_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env
set -u

OUT="downstream/deeptools_GAIN_LOSS"
mkdir -p "${OUT}"

GAIN="downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed"
LOSS="downstream/H3K27ac_LOSS_in_Tegto_padj0.05_lfc1.bed"
[[ -s "${GAIN}" ]] || { echo "[ERROR] Missing: ${GAIN}"; exit 1; }
[[ -s "${LOSS}" ]] || { echo "[ERROR] Missing: ${LOSS}"; exit 1; }

BWS=(
  MCF7_Veh_H3K27ac_1_aln.bam.bw
  MCF7_Veh_H3K27ac_2_aln.bam.bw
  MCF7_Veh_H3K27ac_3_aln.bam.bw
  MCF7_Tegto_H3K27ac_1_aln.bam.bw
  MCF7_Tegto_H3K27ac_2_aln.bam.bw
  MCF7_Tegto_H3K27ac_3_aln.bam.bw
)

for bw in "${BWS[@]}"; do
  [[ -s "$bw" ]] || { echo "[ERROR] Missing bigWig: $bw"; exit 1; }
done

# ---- GAIN peaks: center + 3kb window ----
computeMatrix reference-point \
  -S "${BWS[@]}" \
  -R "${GAIN}" \
  --referencePoint center \
  -b 3000 -a 3000 \
  --binSize 25 \
  --missingDataAsZero \
  --sortRegions descend --sortUsing mean \
  -o "${OUT}/matrix_GAIN_center_6kb.gz" \
  --outFileSortedRegions "${OUT}/GAIN_sortedRegions.bed"

plotProfile -m "${OUT}/matrix_GAIN_center_6kb.gz" \
  -out "${OUT}/GAIN_profile.png" \
  --perGroup \
  --plotTitle "H3K27ac signal at GAIN peaks (Tegto vs Veh)" \
  --refPointLabel "Peak center" \
  --regionsLabel "GAIN"

plotHeatmap -m "${OUT}/matrix_GAIN_center_6kb.gz" \
  -out "${OUT}/GAIN_heatmap.png" \
  --plotTitle "GAIN peaks" \
  --refPointLabel "Peak center" \
  --regionsLabel "GAIN" \
  --whatToShow "heatmap and colorbar"

# ---- LOSS peaks ----
computeMatrix reference-point \
  -S "${BWS[@]}" \
  -R "${LOSS}" \
  --referencePoint center \
  -b 3000 -a 3000 \
  --binSize 25 \
  --missingDataAsZero \
  --sortRegions descend --sortUsing mean \
  -o "${OUT}/matrix_LOSS_center_6kb.gz" \
  --outFileSortedRegions "${OUT}/LOSS_sortedRegions.bed"

plotProfile -m "${OUT}/matrix_LOSS_center_6kb.gz" \
  -out "${OUT}/LOSS_profile.png" \
  --perGroup \
  --plotTitle "H3K27ac signal at LOSS peaks (Tegto vs Veh)" \
  --refPointLabel "Peak center" \
  --regionsLabel "LOSS"

plotHeatmap -m "${OUT}/matrix_LOSS_center_6kb.gz" \
  -out "${OUT}/LOSS_heatmap.png" \
  --plotTitle "LOSS peaks" \
  --refPointLabel "Peak center" \
  --regionsLabel "LOSS" \
  --whatToShow "heatmap and colorbar"

echo "[INFO] Done. Outputs in ${OUT}"
ls -lh "${OUT}" | sed -n '1,200p'
