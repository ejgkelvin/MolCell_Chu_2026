#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 06:00:00
#SBATCH -J DU145_pSTAT1_bwfix
#SBATCH --array=0-7
#SBATCH -o logs/DU145_pSTAT1_bwfix_%A_%a.out
#SBATCH -e logs/DU145_pSTAT1_bwfix_%A_%a.err

set -euo pipefail

mkdir -p logs bigwig_corrected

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
  "corrected_names/bam/DMSOInput_aln.bam"
  "corrected_names/bam/PFInput_aln.bam"
)

BAM="${BAMS[$SLURM_ARRAY_TASK_ID]}"
[[ -f "$BAM" ]] || { echo "Missing BAM: $BAM"; exit 1; }

sample=$(basename "$BAM" .bam)
sample=$(basename "$sample" .sorted)

echo "Processing $sample"

bamCoverage \
  -b "$BAM" \
  -o "bigwig_corrected/${sample}.CPM.bw" \
  --outFileFormat bigwig \
  --binSize 10 \
  --normalizeUsing CPM \
  --extendReads \
  --centerReads \
  --ignoreDuplicates \
  -p "$THREADS"

echo "Finished $sample"
