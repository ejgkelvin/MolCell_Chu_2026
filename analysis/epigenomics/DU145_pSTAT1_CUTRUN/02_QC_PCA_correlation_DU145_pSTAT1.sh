#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -J DU145_pSTAT1_QC
#SBATCH -o logs/DU145_pSTAT1_QC_%j.out
#SBATCH -e logs/DU145_pSTAT1_QC_%j.err

set -euo pipefail

mkdir -p logs qc

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

THREADS="${SLURM_CPUS_PER_TASK:-4}"

BAMS=(
  "bam/DU145_Veh_1.sorted.bam"
  "bam/DU145_Veh_2.sorted.bam"
  "bam/DU145_Veh_3.sorted.bam"
  "bam/DU145_Tegto_1.sorted.bam"
  "bam/DU145_Tegto_2.sorted.bam"
  "bam/DU145_Tegto_3.sorted.bam"
)

LABELS=(
  "Veh_1"
  "Veh_2"
  "Veh_3"
  "Tegto_1"
  "Tegto_2"
  "Tegto_3"
)

for bam in "${BAMS[@]}"; do
    [[ -f "$bam" ]] || { echo "Missing BAM: $bam"; exit 1; }
done

# -----------------------------------
# 1) genome-wide bin count summary
# -----------------------------------
multiBamSummary bins \
  --bamfiles "${BAMS[@]}" \
  --labels "${LABELS[@]}" \
  --binSize 10000 \
  -p "$THREADS" \
  --outFileName qc/DU145_pSTAT1.multiBamSummary.npz \
  --outRawCounts qc/DU145_pSTAT1.multiBamSummary.counts.tab

# -----------------------------------
# 2) PCA
# -----------------------------------
plotPCA \
  -in qc/DU145_pSTAT1.multiBamSummary.npz \
  -o qc/DU145_pSTAT1.PCA.pdf \
  --outFileNameData qc/DU145_pSTAT1.PCA.tab \
  --plotTitle "DU145 pSTAT1 CUT&RUN PCA" \
  --transpose \
  --colors red red red blue blue blue

# -----------------------------------
# 3) Pearson correlation heatmap
# -----------------------------------
plotCorrelation \
  -in qc/DU145_pSTAT1.multiBamSummary.npz \
  --corMethod pearson \
  --whatToPlot heatmap \
  --colorMap RdYlBu \
  --plotNumbers \
  --plotTitle "DU145 pSTAT1 CUT&RUN Pearson correlation" \
  -o qc/DU145_pSTAT1.correlation_heatmap.pearson.pdf \
  --outFileCorMatrix qc/DU145_pSTAT1.correlation_pearson.tab

# -----------------------------------
# 4) Spearman correlation heatmap
# -----------------------------------
plotCorrelation \
  -in qc/DU145_pSTAT1.multiBamSummary.npz \
  --corMethod spearman \
  --whatToPlot heatmap \
  --colorMap RdYlBu \
  --plotNumbers \
  --plotTitle "DU145 pSTAT1 CUT&RUN Spearman correlation" \
  -o qc/DU145_pSTAT1.correlation_heatmap.spearman.pdf \
  --outFileCorMatrix qc/DU145_pSTAT1.correlation_spearman.tab

# -----------------------------------
# 5) sample scatterplot matrix
# -----------------------------------
plotCorrelation \
  -in qc/DU145_pSTAT1.multiBamSummary.npz \
  --corMethod pearson \
  --whatToPlot scatterplot \
  --plotTitle "DU145 pSTAT1 CUT&RUN scatterplot matrix" \
  -o qc/DU145_pSTAT1.correlation_scatterplot.pearson.pdf

echo "QC done."
