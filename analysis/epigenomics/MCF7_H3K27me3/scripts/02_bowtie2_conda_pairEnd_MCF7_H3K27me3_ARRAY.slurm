#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-12:00
#SBATCH -n 8
#SBATCH --mem=48G
#SBATCH --job-name MCF7_H3K27me3_bt2
#SBATCH -o logs/bowtie2_%A_%a.out
#SBATCH -e logs/bowtie2_%A_%a.err
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu
#SBATCH --array=1-4

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

mkdir -p logs qc_fastq/fastqc qc_align bam tmp_sort

module load fastqc/0.12.1

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bowtie_env
set -u

command -v bowtie2
command -v samtools

IDX=~/sicinskilab/reference_data/hg38
FQDIR=~/sicinskilab/raw_data/Chen/MCF7_H3K27me3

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

[[ -s "$R1" ]] || { echo "ERROR: Missing/empty R1: $R1"; exit 2; }
[[ -s "$R2" ]] || { echo "ERROR: Missing/empty R2: $R2"; exit 2; }

ls -lh "${IDX}.1.bt2" "${IDX}.2.bt2" >/dev/null 2>&1 || {
  echo "ERROR: bowtie2 index not found at prefix: $IDX"
  exit 3
}

# FastQC (optional; keep as you like)
fastqc -t "${SLURM_NTASKS}" -o qc_fastq/fastqc "$R1" "$R2"

# Use a dedicated tmp dir for sorting (helps stability)
export TMPDIR="${SLURM_SUBMIT_DIR}/tmp_sort/${sample}"
mkdir -p "$TMPDIR"

# Threads: keep moderate to avoid memory spikes
BT2_T="${SLURM_NTASKS}"     # 8
SORT_T=6                    # <= BT2_T
VIEW_T=6

# Sort memory PER THREAD (keep product well under --mem)
SORT_M="1G"                 # 6G + overhead; safe

bowtie2 -p "$BT2_T" -q --local --no-unal -x "$IDX" \
  -1 "$R1" -2 "$R2" 2> "qc_align/${sample}.bowtie2.log" \
| samtools view -@ "$VIEW_T" -b - \
| samtools sort -@ "$SORT_T" -m "$SORT_M" -T "$TMPDIR/${sample}.tmp" \
    -o "bam/${sample}_aln.bam" -

samtools index -@ "$VIEW_T" "bam/${sample}_aln.bam"
samtools flagstat "bam/${sample}_aln.bam" > "qc_align/${sample}.flagstat.txt"
samtools idxstats "bam/${sample}_aln.bam" > "qc_align/${sample}.idxstats.txt"

echo "[DONE] bam/${sample}_aln.bam"
