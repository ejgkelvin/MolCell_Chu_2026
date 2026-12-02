#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-12:00
#SBATCH -n 15
#SBATCH --job-name MCF7_H3K27me3_bt2
#SBATCH -o logs/bowtie2_%A_%a.out
#SBATCH -e logs/bowtie2_%A_%a.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu
#SBATCH --array=1-4

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

mkdir -p logs qc_fastq/fastqc qc_align bam

# --- Modules (HMS/O2 style) ---
module load gcc/6.2.0 2>/dev/null || true
module load bowtie2/2.2.9
module load samtools/1.10 2>/dev/null || module load samtools/1.9 2>/dev/null || module load samtools/1.7 2>/dev/null || true
module load fastqc/0.12.1

# --- Paths ---
IDX=~/sicinskilab/reference_data/hg38
FQDIR=~/sicinskilab/raw_data/Chen/MCF7_H3K27me3

# --- Sample table (outputs canonical: Tegto; inputs: Tagto fastqs) ---
mapfile -t SAMPLES < <(cat <<'TAB'
MCF7_Veh_H3K27me3_1    MCF7_Veh_H3K27me3_1_R1.fastq.gz    MCF7_Veh_H3K27me3_1_R2.fastq.gz
MCF7_Veh_H3K27me3_2    MCF7_Veh_H3K27me3_2_R1.fastq.gz    MCF7_Veh_H3K27me3_2_R2.fastq.gz
MCF7_Tegto_H3K27me3_1  MCF7_Tagto_H3K27me3_1_R1.fastq.gz  MCF7_Tagto_H3K27me3_1_R2.fastq.gz
MCF7_Tegto_H3K27me3_2  MCF7_Tagto_H3K27me3_2_R1.fastq.gz  MCF7_Tagto_H3K27me3_2_R2.fastq.gz
TAB
)

row="${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]}"
sample=$(echo "$row" | awk '{print $1}')
r1=$(echo "$row"     | awk '{print $2}')
r2=$(echo "$row"     | awk '{print $3}')

R1="${FQDIR}/${r1}"
R2="${FQDIR}/${r2}"

echo "[INFO] sample=${sample}"
echo "[INFO] R1=${R1}"
echo "[INFO] R2=${R2}"

# --- Sanity checks ---
[[ -s "$R1" ]] || { echo "ERROR: Missing/empty R1: $R1"; exit 2; }
[[ -s "$R2" ]] || { echo "ERROR: Missing/empty R2: $R2"; exit 2; }

# Bowtie2 index prefix check (expects ${IDX}.1.bt2 etc.)
ls -lh "${IDX}.1.bt2" "${IDX}.2.bt2" >/dev/null 2>&1 || {
  echo "ERROR: bowtie2 index not found at prefix: $IDX"
  echo "Expected files like ${IDX}.1.bt2"
  ls -lh "$(dirname "$IDX")" | head -n 50
  exit 3
}

# --- FastQC (pre-alignment) ---
# Outputs in qc_fastq/fastqc; -t uses allocated cores
fastqc -t 15 -o qc_fastq/fastqc "$R1" "$R2"

# --- Bowtie2 -> sorted BAM (avoid huge SAM) ---
# Keep your original --local behavior; --no-unal reduces output size.
bowtie2 -p 15 -q --local --no-unal -x "$IDX" \
  -1 "$R1" -2 "$R2" 2> "qc_align/${sample}.bowtie2.log" \
| samtools view -@ 15 -b - \
| samtools sort -@ 15 -m 2G -o "bam/${sample}_aln.bam" -

samtools index -@ 15 "bam/${sample}_aln.bam"
samtools flagstat "bam/${sample}_aln.bam" > "qc_align/${sample}.flagstat.txt"
samtools idxstats "bam/${sample}_aln.bam" > "qc_align/${sample}.idxstats.txt"

echo "[DONE] bam/${sample}_aln.bam"
