#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-12:00
#SBATCH -c 20
#SBATCH --mem=64G
#SBATCH --job-name MCF7_H3K9ac_bowtie2_P4
#SBATCH -o %j.bowtie2P4.out
#SBATCH -e %j.bowtie2P4.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

set -euo pipefail

# conda env with bowtie2 + samtools
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bowtie_env

RAW=~/sicinskilab/raw_data/Chen/MCF7_H3K9ac
IDX=~/sicinskilab/reference_data/hg38
OUT=alignment
LOG=${OUT}/logs
mkdir -p "${OUT}" "${LOG}"

echo "[INFO] Host: $(hostname)"
echo "[INFO] Start: $(date)"
echo "[INFO] PWD:  $(pwd)"
echo "[INFO] RAW=${RAW}"
echo "[INFO] IDX=${IDX}"
echo "[INFO] bowtie2: $(which bowtie2)"
echo "[INFO] samtools: $(which samtools)"

# Split CPUs across 4 parallel samples
CPUS=${SLURM_CPUS_PER_TASK:-20}
PER=$((CPUS/4))          # 20/4=5
if [[ "${PER}" -lt 3 ]]; then PER=3; fi

# Thread allocation within each sample
BT2_P=$((PER-2))         # e.g. 5 -> 3
if [[ "${BT2_P}" -lt 2 ]]; then BT2_P=2; fi
ST_V=1
ST_S=1

echo "[INFO] Total CPUs=${CPUS}; Per-sample=${PER}; bowtie2 -p ${BT2_P}, samtools view -@ ${ST_V}, sort -@ ${ST_S}"

align_one () {
  local sample="$1"
  local r1="$2"
  local r2="$3"

  local bam="${OUT}/${sample}.sorted.bam"
  local log="${LOG}/${sample}.bowtie2.log"
  local flag="${LOG}/${sample}.flagstat.txt"

  [[ -s "${RAW}/${r1}" ]] || { echo "[ERROR] (${sample}) Missing R1: ${RAW}/${r1}" >&2; exit 1; }
  [[ -s "${RAW}/${r2}" ]] || { echo "[ERROR] (${sample}) Missing R2: ${RAW}/${r2}" >&2; exit 1; }

  echo "[INFO] (${sample}) aligning..."
  bowtie2 -p "${BT2_P}" -q --local -x "${IDX}" \
    -1 "${RAW}/${r1}" -2 "${RAW}/${r2}" 2> "${log}" \
  | samtools view -@ "${ST_V}" -bS - \
  | samtools sort -@ "${ST_S}" -o "${bam}" -

  samtools index "${bam}"
  samtools flagstat "${bam}" > "${flag}"
  echo "[INFO] (${sample}) done."
}

# 4 in parallel
align_one "MCF7_Veh_1_H3K9ac" \
  "20250610_MCF7_Veh_H3K9ac_1_CC13220_S122_L007_R1_001.fastq.gz" \
  "20250610_MCF7_Veh_H3K9ac_1_CC13220_S122_L007_R2_001.fastq.gz" &
pid1=$!

align_one "MCF7_Veh_2_H3K9ac" \
  "20250610_MCF7_Veh_H3K9ac_2_CC13220_S123_L007_R1_001.fastq.gz" \
  "20250610_MCF7_Veh_H3K9ac_2_CC13220_S123_L007_R2_001.fastq.gz" &
pid2=$!

align_one "MCF7_Tagto_1_H3K9ac" \
  "20250610_MCF7_Tagto_H3K9ac_1_CC13220_S124_L007_R1_001.fastq.gz" \
  "20250610_MCF7_Tagto_H3K9ac_1_CC13220_S124_L007_R2_001.fastq.gz" &
pid3=$!

align_one "MCF7_Tagto_2_H3K9ac" \
  "20250610_MCF7_Tagto_H3K9ac_2_CC13220_S125_L007_R1_001.fastq.gz" \
  "20250610_MCF7_Tagto_H3K9ac_2_CC13220_S125_L007_R2_001.fastq.gz" &
pid4=$!

wait ${pid1}
wait ${pid2}
wait ${pid3}
wait ${pid4}

echo "[INFO] All samples finished: $(date)"
