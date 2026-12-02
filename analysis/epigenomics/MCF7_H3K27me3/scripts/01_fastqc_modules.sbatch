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

mkdir -p qc_fastq/fastqc logs

module load fastqc/0.12.1

# MultiQC optional (only if available as module)
module load multiqc 2>/dev/null || true

FQDIR=~/sicinskilab/raw_data/Chen/MCF7_H3K27me3
FQS=(
  "$FQDIR/MCF7_Veh_H3K27me3_1_R1.fastq.gz"
  "$FQDIR/MCF7_Veh_H3K27me3_1_R2.fastq.gz"
  "$FQDIR/MCF7_Veh_H3K27me3_2_R1.fastq.gz"
  "$FQDIR/MCF7_Veh_H3K27me3_2_R2.fastq.gz"
  "$FQDIR/MCF7_Tagto_H3K27me3_1_R1.fastq.gz"
  "$FQDIR/MCF7_Tagto_H3K27me3_1_R2.fastq.gz"
  "$FQDIR/MCF7_Tagto_H3K27me3_2_R1.fastq.gz"
  "$FQDIR/MCF7_Tagto_H3K27me3_2_R2.fastq.gz"
)

for f in "${FQS[@]}"; do
  [[ -s "$f" ]] || { echo "Missing/empty FASTQ: $f"; exit 2; }
done

fastqc -t "${SLURM_CPUS_PER_TASK}" -o qc_fastq/fastqc "${FQS[@]}"

if command -v multiqc >/dev/null 2>&1; then
  mkdir -p qc_fastq
  multiqc -o qc_fastq qc_fastq/fastqc
else
  echo "NOTE: multiqc module not available; skipping MultiQC."
fi
