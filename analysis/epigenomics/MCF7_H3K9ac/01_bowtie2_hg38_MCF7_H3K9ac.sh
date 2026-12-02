#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-12:00
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH --job-name MCF7_H3K9ac_bowtie2
#SBATCH -o %j.bowtie2.out
#SBATCH -e %j.bowtie2.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

set -euo pipefail

# -------------------------
# CONDA ENV (bowtie2 + samtools)
# -------------------------
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bowtie_env

echo "[INFO] which bowtie2:  $(which bowtie2)"
echo "[INFO] bowtie2 --version:"
bowtie2 --version | head -n 1 || true
echo "[INFO] which samtools: $(which samtools)"
echo "[INFO] samtools --version:"
samtools --version | head -n 1 || true

# -------------------------
# SETTINGS
# -------------------------
RAW=~/sicinskilab/raw_data/Chen/MCF7_H3K9ac
IDX=~/sicinskilab/reference_data/hg38
OUT=alignment
LOG=${OUT}/logs

mkdir -p "${OUT}" "${LOG}"

echo "[INFO] Host: $(hostname)"
echo "[INFO] Start: $(date)"
echo "[INFO] RAW=${RAW}"
echo "[INFO] IDX=${IDX}"

# -------------------------
# SAMPLE MAP
# -------------------------
cat > ${OUT}/samples.tsv <<'EOT'
MCF7_Veh_1_H3K9ac	20250610_MCF7_Veh_H3K9ac_1_CC13220_S122_L007_R1_001.fastq.gz	20250610_MCF7_Veh_H3K9ac_1_CC13220_S122_L007_R2_001.fastq.gz
MCF7_Veh_2_H3K9ac	20250610_MCF7_Veh_H3K9ac_2_CC13220_S123_L007_R1_001.fastq.gz	20250610_MCF7_Veh_H3K9ac_2_CC13220_S123_L007_R2_001.fastq.gz
MCF7_Tagto_1_H3K9ac	20250610_MCF7_Tagto_H3K9ac_1_CC13220_S124_L007_R1_001.fastq.gz	20250610_MCF7_Tagto_H3K9ac_1_CC13220_S124_L007_R2_001.fastq.gz
MCF7_Tagto_2_H3K9ac	20250610_MCF7_Tagto_H3K9ac_2_CC13220_S125_L007_R1_001.fastq.gz	20250610_MCF7_Tagto_H3K9ac_2_CC13220_S125_L007_R2_001.fastq.gz
EOT

# -------------------------
# RUN
# -------------------------
while IFS=$'\t' read -r sample r1 r2; do
  echo "=============================="
  echo "[INFO] Aligning: ${sample}"

  [[ -s "${RAW}/${r1}" ]] || { echo "[ERROR] Missing R1: ${RAW}/${r1}" >&2; exit 1; }
  [[ -s "${RAW}/${r2}" ]] || { echo "[ERROR] Missing R2: ${RAW}/${r2}" >&2; exit 1; }

  bam="${OUT}/${sample}.sorted.bam"
  log="${LOG}/${sample}.bowtie2.log"

  # Align -> BAM -> sort -> index
  bowtie2 -p 16 -q --local -x "${IDX}" \
    -1 "${RAW}/${r1}" -2 "${RAW}/${r2}" 2> "${log}" \
  | samtools view -@ 4 -bS - \
  | samtools sort -@ 4 -o "${bam}" -

  samtools index "${bam}"
  samtools flagstat "${bam}" > "${LOG}/${sample}.flagstat.txt"

done < ${OUT}/samples.tsv

echo "[INFO] Done: $(date)"
echo "[INFO] Outputs in: ${OUT}/"
