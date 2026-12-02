#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-02:00
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --job-name MB468_H3K27ac_bwQC
#SBATCH -o logs/%j.bwQC.out
#SBATCH -e logs/%j.bwQC.err

set -eo pipefail
mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

IN=03_bigwig
QC=${IN}/qc
mkdir -p "${QC}"

THREADS=${SLURM_CPUS_PER_TASK:-8}

# Only CPM bigWigs from Veh + Tegto
BWS=$(ls ${IN}/MB468_Veh_*.CPM.bw ${IN}/MB468_Tegto_*.CPM.bw 2>/dev/null || true)
[[ -n "${BWS}" ]] || { echo "[ERROR] No bigWigs found in ${IN}/" >&2; exit 1; }

multiBigwigSummary bins -b ${BWS} \
  -bs 10000 \
  -p "${THREADS}" \
  -o "${QC}/mbws_10kb.npz" \
  --outRawCounts "${QC}/mbws_10kb.rawCounts.tsv"

plotCorrelation -in "${QC}/mbws_10kb.npz" \
  --corMethod spearman \
  --whatToPlot heatmap \
  --plotNumbers \
  -o "${QC}/corr_spearman_heatmap.pdf"

plotPCA -in "${QC}/mbws_10kb.npz" \
  -o "${QC}/pca.pdf"

echo "[INFO] Done: $(date)"
