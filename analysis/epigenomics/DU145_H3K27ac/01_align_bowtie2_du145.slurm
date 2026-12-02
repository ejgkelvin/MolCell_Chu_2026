#!/bin/bash
#SBATCH -J DU145_H3K27ac_align
#SBATCH -p short
#SBATCH -t 0-12:00
#SBATCH -c 12
#SBATCH --mem=60G
#SBATCH -o logs/%j.01_align.out
#SBATCH -e logs/%j.01_align.err

set -euo pipefail
mkdir -p logs bam

SHEET="${1:-samples_du145_align.tsv}"
[[ -s "${SHEET}" ]] || { echo "[ERROR] Missing TSV: ${SHEET}" >&2; exit 1; }

# Bowtie2 index prefix (known-good from your prior script)
IDX="$HOME/sicinskilab/reference_data/hg38"

# Tools from conda env (robust in Slurm shells)
BOWTIE2="$HOME/.conda/envs/bowtie_env/bin/bowtie2"
SAMTOOLS="$HOME/.conda/envs/bowtie_env/bin/samtools"

[[ -x "${BOWTIE2}" ]] || { echo "[ERROR] bowtie2 not executable: ${BOWTIE2}" >&2; exit 1; }
[[ -x "${SAMTOOLS}" ]] || { echo "[ERROR] samtools not executable: ${SAMTOOLS}" >&2; exit 1; }

# Validate index prefix (accepts .bt2 or .bt2l)
ls "${IDX}".*.bt2* >/dev/null 2>&1 || {
  echo "[ERROR] Bowtie2 index prefix not valid: ${IDX}" >&2
  echo "        Expected files like ${IDX}.1.bt2 or ${IDX}.1.bt2l" >&2
  exit 1
}

# CUT&RUN alignment params (match your manifest)
BT2_ARGS=(--very-sensitive --no-mixed --no-discordant -X 2000)

echo "[INFO] Using SHEET=${SHEET}"
echo "[INFO] Using IDX=${IDX}"
echo "[INFO] Using THREADS=${SLURM_CPUS_PER_TASK}"

while IFS=$'\t' read -r sample_id condition r1 r2; do
  [[ "${sample_id}" == "sample_id" ]] && continue

  r1_expanded=$(eval echo "${r1}")
  r2_expanded=$(eval echo "${r2}")

  echo "[INFO] Align ${sample_id} (${condition})"
  [[ -s "${r1_expanded}" ]] || { echo "[ERROR] Missing R1: ${r1_expanded}" >&2; exit 1; }
  [[ -s "${r2_expanded}" ]] || { echo "[ERROR] Missing R2: ${r2_expanded}" >&2; exit 1; }

  log="logs/${sample_id}.bowtie2.log"
  out_bam="bam/${sample_id}.bam"

  "${BOWTIE2}" -p "${SLURM_CPUS_PER_TASK}" -q \
    "${BT2_ARGS[@]}" \
    -x "${IDX}" \
    -1 "${r1_expanded}" -2 "${r2_expanded}" 2> "${log}" \
  | "${SAMTOOLS}" view -@ "${SLURM_CPUS_PER_TASK}" -bh - \
  | "${SAMTOOLS}" sort -@ "${SLURM_CPUS_PER_TASK}" -o "${out_bam}" -

  "${SAMTOOLS}" index "${out_bam}"
done < "${SHEET}"

echo "[OK] Alignment complete. BAMs in bam/ ; logs in logs/"
