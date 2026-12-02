#!/bin/bash
#SBATCH -J MCF7_H3K27ac_heatmap
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -o logs/MCF7_H3K27ac_heatmap.%j.out
#SBATCH -e logs/MCF7_H3K27ac_heatmap.%j.err

set -eo pipefail

mkdir -p downstream/deeptools_GAIN_LOSS logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

BW1="03_bigwig/MCF7_Veh_1.CPM.bw"
BW2="03_bigwig/MCF7_Veh_2.CPM.bw"
BW3="03_bigwig/MCF7_Veh_3.CPM.bw"
BW4="03_bigwig/MCF7_Tegto_1.CPM.bw"
BW5="03_bigwig/MCF7_Tegto_2.CPM.bw"
BW6="03_bigwig/MCF7_Tegto_3.CPM.bw"

GAIN_BED="downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed"
LOSS_BED="downstream/H3K27ac_LOSS_in_Tegto_padj0.05_lfc1.bed"

OUTDIR="downstream/deeptools_GAIN_LOSS"

computeMatrix reference-point \
  --referencePoint center \
  -R "${GAIN_BED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" "${BW5}" "${BW6}" \
  -a 3000 \
  -b 3000 \
  --binSize 25 \
  --skipZeros \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  --numberOfProcessors 4 \
  -o "${OUTDIR}/matrix_GAIN_center_6kb.gz" \
  --outFileNameMatrix "${OUTDIR}/GAIN.matrix.tab" \
  --outFileSortedRegions "${OUTDIR}/GAIN.sortedRegions.bed"

plotHeatmap \
  -m "${OUTDIR}/matrix_GAIN_center_6kb.gz" \
  -out "${OUTDIR}/GAIN_heatmap.png" \
  --dpi 600 \
  --whatToShow "plot, heatmap and colorbar" \
  --sortRegions no \
  --samplesLabel Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3 \
  --regionsLabel "GAIN in Tegto" \
  --xAxisLabel "Distance to center (kb)" \
  --yAxisLabel "H3K27ac signal (CPM)" \
  --plotTitle "MCF7 H3K27ac - GAIN in Tegto" \
  --averageTypeSummaryPlot mean \
  --legendLocation none \
  --colorMap Reds \
  --zMin 0 \
  --zMax 2.0 \
  --heatmapHeight 10 \
  --heatmapWidth 3.2

computeMatrix reference-point \
  --referencePoint center \
  -R "${LOSS_BED}" \
  -S "${BW1}" "${BW2}" "${BW3}" "${BW4}" "${BW5}" "${BW6}" \
  -a 3000 \
  -b 3000 \
  --binSize 25 \
  --skipZeros \
  --missingDataAsZero \
  --sortRegions descend \
  --sortUsing mean \
  --numberOfProcessors 4 \
  -o "${OUTDIR}/matrix_LOSS_center_6kb.gz" \
  --outFileNameMatrix "${OUTDIR}/LOSS.matrix.tab" \
  --outFileSortedRegions "${OUTDIR}/LOSS.sortedRegions.bed"

plotHeatmap \
  -m "${OUTDIR}/matrix_LOSS_center_6kb.gz" \
  -out "${OUTDIR}/LOSS_heatmap.png" \
  --dpi 600 \
  --whatToShow "plot, heatmap and colorbar" \
  --sortRegions no \
  --samplesLabel Veh_1 Veh_2 Veh_3 Tegto_1 Tegto_2 Tegto_3 \
  --regionsLabel "LOSS in Tegto" \
  --xAxisLabel "Distance to center (kb)" \
  --yAxisLabel "H3K27ac signal (CPM)" \
  --plotTitle "MCF7 H3K27ac - LOSS in Tegto" \
  --averageTypeSummaryPlot mean \
  --legendLocation none \
  --colorMap Reds \
  --zMin 0 \
  --zMax 2.0 \
  --heatmapHeight 10 \
  --heatmapWidth 3.2

echo "Done."
