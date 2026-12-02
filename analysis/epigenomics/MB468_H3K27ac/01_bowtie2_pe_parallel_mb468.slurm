#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-12:00
#SBATCH -c 20
#SBATCH --mem=64G
#SBATCH --job-name MB468_H3K27ac_bowtie2_P
#SBATCH -o logs/%j.bowtie2P.out
#SBATCH -e logs/%j.bowtie2P.err

set -euo pipefail

# -----------------------
# Config
# -----------------------
SHEET="${1:-samples_mb468_align.tsv}"     # TSV: sample_id condition r1 r2
NPAR="${2:-2}"                            # max concurrent samples
IDX=~/sicinskilab/reference_data/hg38

OUT=02_alignment
LOG=${OUT}/logs
FLAG=${OUT}/flagstat
mkdir -p logs "${OUT}" "${LOG}" "${FLAG}"

# -----------------------
# Conda env (same as your MCF7 script)
# -----------------------
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bowtie_env
set -u

echo "[INFO] Start: $(date)  Host: $(hostname)  PWD: $(pwd)"
echo "[INFO] bowtie2: $(which bowtie2)"
echo "[INFO] samtools: $(which samtools)"
echo "[INFO] IDX=${IDX}"
echo "[INFO] SHEET=${SHEET}"
echo "[INFO] NPAR=${NPAR}"

[[ -s "${SHEET}" ]] || { echo "[ERROR] Missing TSV: ${SHEET}" >&2; exit 1; }

# -----------------------
# Split CPUs across NPAR parallel samples
# -----------------------
CPUS=${SLURM_CPUS_PER_TASK:-20}
if [[ "${NPAR}" -lt 1 ]]; then NPAR=1; fi
if [[ "${NPAR}" -gt "${CPUS}" ]]; then NPAR="${CPUS}"; fi

PER=$((CPUS/NPAR))
if [[ "${PER}" -lt 3 ]]; then PER=3; fi

BT2_P=$((PER-2))
if [[ "${BT2_P}" -lt 2 ]]; then BT2_P=2; fi

ST_V=1
ST_S=1

echo "[INFO] Total CPUs=${CPUS}; NPAR=${NPAR}; Per-sample=${PER}; bowtie2 -p ${BT2_P}"

align_one () {
  local sample="$1"
  local r1="$2"
  local r2="$3"
  local bam="${OUT}/${sample}.sorted.bam"
  local blog="${LOG}/${sample}.bowtie2.log"
  local flag="${FLAG}/${sample}.flagstat.txt"

  # Expand ~ if present
  local r1e; r1e=$(eval echo "${r1}")
  local r2e; r2e=$(eval echo "${r2}")

  [[ -s "${r1e}" ]] || { echo "[ERROR] Missing R1: ${r1e}" >&2; return 1; }
  [[ -s "${r2e}" ]] || { echo "[ERROR] Missing R2: ${r2e}" >&2; return 1; }

  echo "[INFO] (${sample}) bowtie2 start"
  bowtie2 -p "${BT2_P}" -q --local -x "${IDX}" \
    -1 "${r1e}" -2 "${r2e}" 2> "${blog}" \
  | samtools view -@ "${ST_V}" -bh - \
  | samtools sort -@ "${ST_S}" -o "${bam}" -

  samtools index "${bam}"
  samtools flagstat "${bam}" > "${flag}"
  echo "[INFO] (${sample}) done."
}

# -----------------------
# Launch up to NPAR jobs at a time (NO PIPELINE SUBSHELL)
# -----------------------
pids=()

# Read header then loop over remaining lines in the SAME shell
{
  IFS=$'\t' read -r _hdr1 _hdr2 _hdr3 _hdr4
  while IFS=$'\t' read -r sample_id condition r1 r2; do
    [[ -z "${sample_id}" ]] && continue
    echo "[INFO] Queue ${sample_id} (${condition})"

    while [[ $(jobs -rp | wc -l) -ge "${NPAR}" ]]; do
      sleep 5
    done

    align_one "${sample_id}" "${r1}" "${r2}" &
    pids+=($!)
  done
} < "${SHEET}"

# Wait for all launched jobs and propagate failures
fail=0
for pid in "${pids[@]}"; do
  if ! wait "${pid}"; then
    fail=1
  fi
done

if [[ "${fail}" -ne 0 ]]; then
  echo "[ERROR] One or more alignments failed." >&2
  exit 1
fi

echo "[INFO] All done: $(date)"
