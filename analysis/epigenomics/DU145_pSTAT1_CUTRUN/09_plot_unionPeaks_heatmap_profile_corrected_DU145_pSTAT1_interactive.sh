#!/bin/bash
set -euo pipefail

mkdir -p logs unionPeaks_plots_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

BED="union_peaks_corrected/DU145_pSTAT1_corrected.union_summit250bp_merged.named.bed"

BWS=(
  "bigwig_corrected/DU145_Veh_1.CPM.bw"
  "bigwig_corrected/DU145_Veh_2.CPM.bw"
  "bigwig_corrected/DU145_Veh_3.CPM.bw"
  "bigwig_corrected/DU145_Tegto_1.CPM.bw"
  "bigwig_corrected/DU145_Tegto_2.CPM.bw"
  "bigwig_corrected/DU145_Tegto_3.CPM.bw"
)

LABELS=(
  "Veh_1"
  "Veh_2"
  "Veh_3"
  "Tegto_1"
  "Tegto_2"
  "Tegto_3"
)

[[ -f "$BED" ]] || { echo "Missing BED: $BED"; exit 1; }
for bw in "${BWS[@]}"; do
  [[ -f "$bw" ]] || { echo "Missing bigWig: $bw"; exit 1; }
done

computeMatrix reference-point \
  --referencePoint center \
  -R "$BED" \
  -S "${BWS[@]}" \
  --samplesLabel "${LABELS[@]}" \
  -a 2000 \
  -b 2000 \
  --binSize 20 \
  --skipZeros \
  -p 4 \
  --missingDataAsZero \
  -o unionPeaks_plots_corrected/DU145_pSTAT1_unionPeaks_6samples.mat.gz \
  --outFileSortedRegions unionPeaks_plots_corrected/DU145_pSTAT1_unionPeaks_6samples.sorted_regions.bed

plotHeatmap \
  -m unionPeaks_plots_corrected/DU145_pSTAT1_unionPeaks_6samples.mat.gz \
  -out unionPeaks_plots_corrected/DU145_pSTAT1_unionPeaks_6samples.heatmap.pdf \
  --plotTitle "DU145 pSTAT1 CUT&RUN on union peaks" \
  --whatToShow 'heatmap and colorbar' \
  --sortRegions descend \
  --sortUsing mean \
  --averageTypeSummaryPlot mean \
  --colorMap Reds \
  --heatmapHeight 12 \
  --heatmapWidth 6 \
  --startLabel "-2 kb" \
  --endLabel "+2 kb" \
  --refPointLabel "Center"

plotProfile \
  -m unionPeaks_plots_corrected/DU145_pSTAT1_unionPeaks_6samples.mat.gz \
  -out unionPeaks_plots_corrected/DU145_pSTAT1_unionPeaks_6samples.profile.pdf \
  --plotTitle "DU145 pSTAT1 CUT&RUN average profile on union peaks" \
  --averageType mean \
  --perGroup \
  --plotHeight 6 \
  --plotWidth 8 \
  --yAxisLabel "CPM signal" \
  --startLabel "-2 kb" \
  --endLabel "+2 kb" \
  --refPointLabel "Center"

echo "Union peak heatmap/profile plotting finished."
