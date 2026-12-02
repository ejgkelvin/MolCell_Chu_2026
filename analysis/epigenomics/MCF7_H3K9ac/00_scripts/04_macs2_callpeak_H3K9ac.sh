#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-08:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --job-name MCF7_H3K9ac_macs2
#SBATCH -o logs/%j.macs2.out
#SBATCH -e logs/%j.macs2.err

set -eo pipefail
mkdir -p logs 05_macs2

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate macs2_env
set -u

IN=02_alignment
OUT=05_macs2

for bam in ${IN}/MCF7_Veh_*_H3K9ac.sorted.bam ${IN}/MCF7_Tegto_*_H3K9ac.sorted.bam; do
  [[ -s "${bam}" ]] || continue
  base=$(basename "${bam}" .sorted.bam)

  macs2 callpeak -t "${bam}" -f BAMPE -g hs \
    -n "${base}" --outdir "${OUT}" \
    -q 0.01
done

ls -lh ${OUT}/*_peaks.narrowPeak 2>/dev/null || true
