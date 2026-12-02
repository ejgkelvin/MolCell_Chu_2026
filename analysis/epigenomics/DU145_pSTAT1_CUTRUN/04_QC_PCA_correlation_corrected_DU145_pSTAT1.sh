#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 06:00:00
#SBATCH -J DU145_pSTAT1_QCfix
#SBATCH -o logs/DU145_pSTAT1_QCfix_%j.out
#SBATCH -e logs/DU145_pSTAT1_QCfix_%j.err

set -euo pipefail

mkdir -p logs qc_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

THREADS="${SLURM_CPUS_PER_TASK:-4}"

BAMS=(
  "corrected_names/bam/DU145_Veh_1.sorted.bam"
  "corrected_names/bam/DU145_Veh_2.sorted.bam"
  "corrected_names/bam/DU145_Veh_3.sorted.bam"
  "corrected_names/bam/DU145_Tegto_1.sorted.bam"
  "corrected_names/bam/DU145_Tegto_2.sorted.bam"
  "corrected_names/bam/DU145_Tegto_3.sorted.bam"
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

multiBamSummary bins \
  --bamfiles "${BAMS[@]}" \
  --labels "${LABELS[@]}" \
  --binSize 10000 \
  -p "$THREADS" \
  --outFileName qc_corrected/DU145_pSTAT1_corrected.multiBamSummary.npz \
  --outRawCounts qc_corrected/DU145_pSTAT1_corrected.multiBamSummary.counts.tab

plotPCA \
  -in qc_corrected/DU145_pSTAT1_corrected.multiBamSummary.npz \
  -o qc_corrected/DU145_pSTAT1_corrected.PCA.pdf \
  --outFileNameData qc_corrected/DU145_pSTAT1_corrected.PCA.tab \
  --plotTitle "DU145 pSTAT1 CUT&RUN PCA (corrected labels)" \
  --transpose \
  --colors red red red blue blue blue

plotCorrelation \
  -in qc_corrected/DU145_pSTAT1_corrected.multiBamSummary.npz \
  --corMethod pearson \
  --whatToPlot heatmap \
  --colorMap RdYlBu \
  --plotNumbers \
  --plotTitle "DU145 pSTAT1 CUT&RUN Pearson correlation (corrected labels)" \
  -o qc_corrected/DU145_pSTAT1_corrected.correlation_heatmap.pearson.pdf \
  --outFileCorMatrix qc_corrected/DU145_pSTAT1_corrected.correlation_pearson.tab

plotCorrelation \
  -in qc_corrected/DU145_pSTAT1_corrected.multiBamSummary.npz \
  --corMethod spearman \
  --whatToPlot heatmap \
  --colorMap RdYlBu \
  --plotNumbers \
  --plotTitle "DU145 pSTAT1 CUT&RUN Spearman correlation (corrected labels)" \
  -o qc_corrected/DU145_pSTAT1_corrected.correlation_heatmap.spearman.pdf \
  --outFileCorMatrix qc_corrected/DU145_pSTAT1_corrected.correlation_spearman.tab

echo "Corrected-label QC done."
