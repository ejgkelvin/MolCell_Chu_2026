#!/bin/bash
#SBATCH -J K27me3_profiles
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -o logs/slurm_profiles_%j.out
#SBATCH -e logs/slurm_profiles_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env
set -u

mkdir -p downstream/profiles

BWS=(
  bigwig/MCF7_Veh_H3K27me3_1_aln.bam.bw
  bigwig/MCF7_Veh_H3K27me3_2_aln.bam.bw
  bigwig/MCF7_Tegto_H3K27me3_1_aln.bam.bw
  bigwig/MCF7_Tegto_H3K27me3_2_aln.bam.bw
)

LABELS=(Veh_1 Veh_2 Tegto_1 Tegto_2)

for SET in GAIN LOSS; do
  BED="downstream/H3K27me3_${SET}_in_Tegto_padj0.05_lfc1.bed"

  computeMatrix reference-point \
    -S "${BWS[@]}" \
    -R "$BED" \
    --referencePoint center \
    -a 5000 -b 5000 \
    --binSize 50 \
    --missingDataAsZero \
    -o "downstream/profiles/H3K27me3_${SET}_matrix.gz"

  plotProfile \
    -m "downstream/profiles/H3K27me3_${SET}_matrix.gz" \
    --perGroup \
    --samplesLabel "${LABELS[@]}" \
    -o "downstream/profiles/H3K27me3_${SET}_profile.png" \
    --plotTitle "H3K27me3 ${SET} peaks (Tegto vs Veh)"

  plotHeatmap \
    -m "downstream/profiles/H3K27me3_${SET}_matrix.gz" \
    -o "downstream/profiles/H3K27me3_${SET}_heatmap.png" \
    --samplesLabel "${LABELS[@]}" \
    --whatToShow 'heatmap and colorbar' \
    --heatmapHeight 10 --heatmapWidth 4 \
    --plotTitle "H3K27me3 ${SET} peaks"
done
