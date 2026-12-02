#!/bin/bash
set -euo pipefail

mkdir -p logs TSS_plots_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

BED="tss_bed/GRCh38.94.protein_coding.transcript_TSS.plusminus2kb.clipped.bed"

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
  --missingDataAsZero \
  -p 4 \
  -o TSS_plots_corrected/DU145_pSTAT1_allTSS_6samples.mat.gz \
  --outFileSortedRegions TSS_plots_corrected/DU145_pSTAT1_allTSS_6samples.sorted_regions.bed

plotHeatmap \
  -m TSS_plots_corrected/DU145_pSTAT1_allTSS_6samples.mat.gz \
  -out TSS_plots_corrected/DU145_pSTAT1_allTSS_6samples.heatmap.pdf \
  --plotTitle "DU145 pSTAT1 CUT&RUN on all protein-coding TSS" \
  --whatToShow 'heatmap and colorbar' \
  --sortRegions descend \
  --sortUsing mean \
  --averageTypeSummaryPlot mean \
  --colorMap Reds \
  --heatmapHeight 12 \
  --heatmapWidth 6 \
  --startLabel "-2 kb" \
  --endLabel "+2 kb" \
  --refPointLabel "TSS"

plotProfile \
  -m TSS_plots_corrected/DU145_pSTAT1_allTSS_6samples.mat.gz \
  -out TSS_plots_corrected/DU145_pSTAT1_allTSS_6samples.profile.pdf \
  --plotTitle "DU145 pSTAT1 CUT&RUN average profile on all protein-coding TSS" \
  --averageType mean \
  --perGroup \
  --plotHeight 6 \
  --plotWidth 8 \
  --yAxisLabel "CPM signal" \
  --startLabel "-2 kb" \
  --endLabel "+2 kb" \
  --refPointLabel "TSS"

echo "All-TSS heatmap/profile plotting finished."
