#!/usr/bin/env bash
set -euo pipefail

SHEET="${1:-samples_mb468_align.tsv}"
THREADS="${2:-12}"

# SAME hg38 bowtie2 index prefix you used elsewhere
HG38_BOWTIE2_INDEX_PREFIX="/n/data2/dfci/cancerbio/sicinski/reference_data/bowtie2/hg38/hg38"

OUT_BAM_DIR="bam"
LOG_DIR="logs"
mkdir -p "${OUT_BAM_DIR}" "${LOG_DIR}"

# -------------------------
# Activate conda env (bowtie2 + samtools)
# -------------------------
if [[ -f "$HOME/.bashrc" ]]; then
  source "$HOME/.bashrc"
fi
conda activate bowtie_env

command -v bowtie2 >/dev/null 2>&1 || { echo "[ERROR] bowtie2 not found after conda activate bowtie_env" >&2; exit 1; }
command -v samtools >/dev/null 2>&1 || { echo "[ERROR] samtools not found after conda activate bowtie_env" >&2; exit 1; }

tail -n +2 "${SHEET}" | while IFS=$'\t' read -r sample_id condition r1 r2; do
  echo "[INFO] Align: ${sample_id} (${condition})"

  r1_expanded=$(eval echo "${r1}")
  r2_expanded=$(eval echo "${r2}")

  [[ -s "${r1_expanded}" ]] || { echo "[ERROR] Missing R1: ${r1_expanded}" >&2; exit 1; }
  [[ -s "${r2_expanded}" ]] || { echo "[ERROR] Missing R2: ${r2_expanded}" >&2; exit 1; }

  log="${LOG_DIR}/${sample_id}.bowtie2.log"
  out_bam="${OUT_BAM_DIR}/${sample_id}.bam"

  bowtie2 --very-sensitive --no-mixed --no-discordant -X 2000 \
    -x "${HG38_BOWTIE2_INDEX_PREFIX}" \
    -1 "${r1_expanded}" -2 "${r2_expanded}" \
    -p "${THREADS}" 2> "${log}" \
  | samtools view -bS - \
  | samtools sort -@ "${THREADS}" -o "${out_bam}"

  samtools index "${out_bam}"
done

echo "[OK] Done. BAMs: ${OUT_BAM_DIR}/ ; logs: ${LOG_DIR}/"
