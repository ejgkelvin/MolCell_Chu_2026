#!/bin/bash
#SBATCH -J fastqc_MCF7K27me3
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 06:00:00
#SBATCH -o logs/slurm_fastqc_%j.out
#SBATCH -e logs/slurm_fastqc_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate fastqc_env
set -u

mkdir -p qc_fastq/fastqc

# collect fastqs
mapfile -t FQS < <(cut -f3-4 scripts/samples.tsv | tail -n +2 | tr '\t' '\n')

fastqc -t "${SLURM_CPUS_PER_TASK}" -o qc_fastq/fastqc "${FQS[@]}"

conda activate multiqc_env || true
multiqc -o qc_fastq qc_fastq/fastqc
