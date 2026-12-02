#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-06:00
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --job-name DU145_H3K27ac_bw
#SBATCH -o logs/%j.bw.out
#SBATCH -e logs/%j.bw.err

set -eo pipefail
mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

IN=bam
OUT=03_bigwig
QC=${OUT}/qc
mkdir -p "${OUT}" "${QC}"

THREADS=${SLURM_CPUS_PER_TASK:-8}

for bam in ${IN}/DU145_Veh_*.bam ${IN}/DU145_Tegto_*.bam; do
  [[ -s "${bam}" ]] || { echo "[WARN] missing BAM: ${bam} (skip)"; continue; }

  base=$(basename "${bam}" .bam)
  bw="${OUT}/${base}.CPM.bw"

  bamCoverage -b "${bam}" -o "${bw}" \
    --binSize 25 \
    --normalizeUsing CPM \
    --extendReads \
    -p "${THREADS}"
done

echo "[INFO] Done: $(date)"
