#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-06:00
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH --job-name MB468_H3K27ac_macs2
#SBATCH -o logs/%j.macs2.out
#SBATCH -e logs/%j.macs2.err

set -eo pipefail
mkdir -p logs 04_peaks_macs2

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate macs2_env
set -u

SHEET="${1:-samples_mb468_align.tsv}"
IN=02_alignment
OUT=04_peaks_macs2

[[ -s "${SHEET}" ]] || { echo "[ERROR] Missing TSV: ${SHEET}" >&2; exit 1; }

while IFS=$'\t' read -r sample_id condition r1 r2; do
  [[ "${sample_id}" == "sample_id" ]] && continue
  bam="${IN}/${sample_id}.sorted.bam"
  [[ -s "${bam}" ]] || { echo "[ERROR] Missing BAM: ${bam}" >&2; exit 1; }

  echo "[INFO] MACS2 callpeak: ${sample_id}"
  macs2 callpeak -t "${bam}" \
    -f BAMPE -g hs -q 0.01 \
    -n "${sample_id}" --outdir "${OUT}"
done < "${SHEET}"

echo "[OK] MACS2 done: $(date)"
