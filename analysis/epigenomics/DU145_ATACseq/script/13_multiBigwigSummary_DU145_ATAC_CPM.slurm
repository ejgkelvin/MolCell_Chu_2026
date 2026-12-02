#!/bin/bash
#SBATCH -J DU145_ATAC_mBW
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -o 09_logs/%x.%j.out
#SBATCH -e 09_logs/%x.%j.err

export BASHRCSOURCED=1
set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env

mkdir -p 08_multiBW 09_logs

# -----------------------------
# INPUT bigWigs (CPM)
# -----------------------------
BWS=(
  03_bw/DU145DMSO1_aln.tn5shift.CPM.bw
  03_bw/DU145DMSO2_aln.tn5shift.CPM.bw
  03_bw/DU145DMSO3_aln.tn5shift.CPM.bw
  03_bw/DU145PF1_aln.tn5shift.CPM.bw
  03_bw/DU145PF2_aln.tn5shift.CPM.bw
  03_bw/DU145PF3_aln.tn5shift.CPM.bw
)

# Verify inputs exist
for f in "${BWS[@]}"; do
  [ -e "$f" ] || { echo "ERROR: missing bigWig $f"; exit 1; }
done

# Labels (must match order above)
LABELS=(
  DU145_DMSO1 DU145_DMSO2 DU145_DMSO3
  DU145_PF1   DU145_PF2   DU145_PF3
)

OUTNPZ="08_multiBW/DU145_ATAC_CPM.multiBigwigSummary.npz"
OUTTAB="08_multiBW/DU145_ATAC_CPM.multiBigwigSummary.tab"

# -----------------------------
# multiBigwigSummary
# Use bins mode for genome-wide similarity.
# binSize 1000 is a good default; change to 500 for finer.
# -----------------------------
multiBigwigSummary bins \
  -b "${BWS[@]}" \
  --labels "${LABELS[@]}" \
  --binSize 1000 \
  --numberOfProcessors 8 \
  -out "$OUTNPZ" \
  --outRawCounts "$OUTTAB"

# -----------------------------
# Correlation heatmaps
# -----------------------------
plotCorrelation \
  -in "$OUTNPZ" \
  --corMethod pearson \
  --whatToPlot heatmap \
  --skipZeros \
  --plotNumbers \
  --colorMap RdYlBu \
  -o 08_multiBW/DU145_ATAC_CPM.corr.pearson.heatmap.pdf \
  --outFileCorMatrix 08_multiBW/DU145_ATAC_CPM.corr.pearson.matrix.tsv

plotCorrelation \
  -in "$OUTNPZ" \
  --corMethod spearman \
  --whatToPlot heatmap \
  --skipZeros \
  --plotNumbers \
  --colorMap RdYlBu \
  -o 08_multiBW/DU145_ATAC_CPM.corr.spearman.heatmap.pdf \
  --outFileCorMatrix 08_multiBW/DU145_ATAC_CPM.corr.spearman.matrix.tsv

# -----------------------------
# PCA
# -----------------------------
plotPCA \
  -in "$OUTNPZ" \
  --transpose \
  --plotTitle "DU145 ATAC-seq (CPM bigWigs) PCA" \
  -o 08_multiBW/DU145_ATAC_CPM.PCA.pdf

conda deactivate
echo "Done."
