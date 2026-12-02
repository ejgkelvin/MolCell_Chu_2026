#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-06:00
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH --job-name MCF7_H3K27ac_bwCPM
#SBATCH -o logs/%j.bwCPM.out
#SBATCH -e logs/%j.bwCPM.err

set -eo pipefail
mkdir -p logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deeptools_env
set -u

IN="."              # BAMs are in current folder per your ls
OUT="03_bigwig"
mkdir -p "${OUT}"

THREADS=${SLURM_CPUS_PER_TASK:-8}

echo "[INFO] Start: $(date)  host=$(hostname)  pwd=$(pwd)"
echo "[INFO] bamCoverage: $(which bamCoverage)"
echo "[INFO] THREADS=${THREADS}"

run_one () {
  local bam="$1"
  local outbw="$2"

  [[ -s "${bam}" ]] || { echo "[ERROR] Missing BAM: ${bam}" >&2; exit 1; }

  bamCoverage -b "${bam}" -o "${outbw}" \
    --binSize 25 \
    --normalizeUsing CPM \
    --extendReads \
    -p "${THREADS}"

  [[ -s "${outbw}" ]] || { echo "[ERROR] Failed to create: ${outbw}" >&2; exit 1; }
}

# Veh
run_one "${IN}/MCF7_Veh_H3K27ac_1_aln.bam" "${OUT}/MCF7_Veh_1.CPM.bw"
run_one "${IN}/MCF7_Veh_H3K27ac_2_aln.bam" "${OUT}/MCF7_Veh_2.CPM.bw"
run_one "${IN}/MCF7_Veh_H3K27ac_3_aln.bam" "${OUT}/MCF7_Veh_3.CPM.bw"

# Tegto
run_one "${IN}/MCF7_Tegto_H3K27ac_1_aln.bam" "${OUT}/MCF7_Tegto_1.CPM.bw"
run_one "${IN}/MCF7_Tegto_H3K27ac_2_aln.bam" "${OUT}/MCF7_Tegto_2.CPM.bw"
run_one "${IN}/MCF7_Tegto_H3K27ac_3_aln.bam" "${OUT}/MCF7_Tegto_3.CPM.bw"

echo "[OK] Done: $(date)"
