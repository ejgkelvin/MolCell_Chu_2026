#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-08:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --job-name DU145_H3K27ac_macs2
#SBATCH -o logs/%j.macs2.out
#SBATCH -e logs/%j.macs2.err

set -eo pipefail
mkdir -p logs 04_peaks_macs2

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate macs2_env
set -u

IN=bam
OUT=04_peaks_macs2

for bam in ${IN}/DU145_Veh_*.bam ${IN}/DU145_Tegto_*.bam; do
  [[ -s "${bam}" ]] || { echo "[WARN] missing BAM: ${bam} (skip)"; continue; }
  base=$(basename "${bam}" .bam)
  echo "[INFO] MACS2 callpeak: ${base}"
  macs2 callpeak -t "${bam}" -f BAMPE -g hs -q 0.01 -n "${base}" --outdir "${OUT}"
done

echo "[INFO] Done: $(date)"
