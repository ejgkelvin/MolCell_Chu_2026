#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-06:00
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --job-name MCF7_H3K9ac_bw
#SBATCH -o logs/%j.bw.out
#SBATCH -e logs/%j.bw.err

set -eo pipefail
mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

IN=02_alignment
OUT=03_bigwig
QC=${OUT}/qc
mkdir -p "${OUT}" "${QC}"

THREADS=${SLURM_CPUS_PER_TASK:-8}

# Canonical set only: Veh + Tegto (avoid double-running Tagto symlinked data)
for bam in ${IN}/MCF7_Veh_*_H3K9ac.sorted.bam ${IN}/MCF7_Tegto_*_H3K9ac.sorted.bam; do
  [[ -s "${bam}" ]] || { echo "[WARN] missing BAM: ${bam} (skip)"; continue; }

  base=$(basename "${bam}" .sorted.bam)
  bw="${OUT}/${base}.CPM.bw"

  bamCoverage -b "${bam}" -o "${bw}" \
    --binSize 25 \
    --normalizeUsing CPM \
    --extendReads \
    -p "${THREADS}"
done
