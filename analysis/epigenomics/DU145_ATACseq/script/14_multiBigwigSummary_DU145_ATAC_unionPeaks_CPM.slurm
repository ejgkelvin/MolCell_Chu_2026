#!/bin/bash
#SBATCH -J DU145_ATAC_mBWpeaks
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

mkdir -p 08_multiBW_peaks 09_logs

BED="05_union/DU145_ATAC_unionPeaks.bed"
[ -e "$BED" ] || { echo "ERROR: missing BED $BED"; exit 1; }

# CPM bigWigs
BWS=(
  03_bw/DU145DMSO1_aln.tn5shift.CPM.bw
  03_bw/DU145DMSO2_aln.tn5shift.CPM.bw
  03_bw/DU145DMSO3_aln.tn5shift.CPM.bw
  03_bw/DU145PF1_aln.tn5shift.CPM.bw
  03_bw/DU145PF2_aln.tn5shift.CPM.bw
  03_bw/DU145PF3_aln.tn5shift.CPM.bw
)

for f in "${BWS[@]}"; do
  [ -e "$f" ] || { echo "ERROR: missing bigWig $f"; exit 1; }
done

LABELS=(DU145_DMSO1 DU145_DMSO2 DU145_DMSO3 DU145_PF1 DU145_PF2 DU145_PF3)

OUTNPZ="08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.mBW.npz"
OUTTAB="08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.mBW.tab"

# BED-file mode summarizes signal over each interval in BED (here: union peaks)
multiBigwigSummary BED-file \
  --BED "$BED" \
  -b "${BWS[@]}" \
  --labels "${LABELS[@]}" \
  --numberOfProcessors 8 \
  -out "$OUTNPZ" \
  --outRawCounts "$OUTTAB"

# Correlations
plotCorrelation \
  -in "$OUTNPZ" \
  --corMethod pearson \
  --whatToPlot heatmap \
  --skipZeros \
  --plotNumbers \
  --colorMap RdYlBu \
  -o 08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.corr.pearson.heatmap.pdf \
  --outFileCorMatrix 08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.corr.pearson.matrix.tsv

plotCorrelation \
  -in "$OUTNPZ" \
  --corMethod spearman \
  --whatToPlot heatmap \
  --skipZeros \
  --plotNumbers \
  --colorMap RdYlBu \
  -o 08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.corr.spearman.heatmap.pdf \
  --outFileCorMatrix 08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.corr.spearman.matrix.tsv

# PCA
plotPCA \
  -in "$OUTNPZ" \
  --transpose \
  --plotTitle "DU145 ATAC (union peaks; CPM bigWigs) PCA" \
  -o 08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.PCA.pdf

conda deactivate
echo "Done."
