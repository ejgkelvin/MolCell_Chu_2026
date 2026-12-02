#!/bin/bash
#SBATCH -J macs2_K27me3
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 10:00:00
#SBATCH -o logs/slurm_macs2_%j.out
#SBATCH -e logs/slurm_macs2_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate macs2_env
set -u

mkdir -p downstream/macs2

for bam in bam/MCF7_Veh_H3K27me3_1_aln.bam bam/MCF7_Veh_H3K27me3_2_aln.bam \
           bam/MCF7_Tegto_H3K27me3_1_aln.bam bam/MCF7_Tegto_H3K27me3_2_aln.bam
do
  base=$(basename "$bam" _aln.bam)
  macs2 callpeak -t "$bam" -f BAMPE -g hs -n "$base" \
    --outdir downstream/macs2 \
    --broad --broad-cutoff 0.01
done
