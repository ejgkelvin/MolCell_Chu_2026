#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-4:00
#SBATCH -n 1
#SBATCH --mem=8G
#SBATCH --job-name=plot_all_mats_pdf
#SBATCH -o %j.out
#SBATCH -e %j.err

set -euo pipefail
export MPLBACKEND=Agg

OUTDIR="plots"
mkdir -p "$OUTDIR"

shopt -s nullglob
for MATRIX in matrices/*_matrix.gz *_matrix.gz; do
  [ -e "$MATRIX" ] || continue
  BASE=$(basename "${MATRIX%_matrix.gz}")

  if [[ "$BASE" =~ (log2|diff|ratio|fc|fold) ]]; then
    CMAP="RdBu_r"; ZARGS=(--zMid 0)
  else
    CMAP="OrRd";   ZARGS=()
  fi

  plotHeatmap \
    -m "$MATRIX" \
    -out "$OUTDIR/${BASE}.pdf" \
    --plotFileFormat pdf \
    --whatToShow "plot and heatmap" \
    --plotType lines \
    --averageTypeSummaryPlot mean \
    --legendLocation upper-right \
    --colorMap "$CMAP" \
    --refPointLabel "center" \
    --startLabel "-2 kb" \
    --endLabel "+2 kb" \
    --sortRegions descend \
    --sortUsing mean \
    --interpolationMethod bicubic \
    --missingDataColor lightgrey \
    --yAxisLabel "" \
    "${ZARGS[@]}"

  echo "✓ $OUTDIR/${BASE}.pdf"
done

echo "All plots in $OUTDIR/"








