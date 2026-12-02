#!/bin/bash
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -J DU145_pSTAT1_bt2
#SBATCH --array=0-5
#SBATCH -o logs/DU145_pSTAT1_bt2_%A_%a.out
#SBATCH -e logs/DU145_pSTAT1_bt2_%A_%a.err

set -euo pipefail

mkdir -p logs bam bowtie2_logs

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate bowtie_env
set -u

THREADS="${SLURM_CPUS_PER_TASK:-8}"
BOWTIE2_INDEX="$HOME/sicinskilab/reference_data/hg38"

echo "Using bowtie2 index prefix: $BOWTIE2_INDEX"
if [[ ! -f "${BOWTIE2_INDEX}.1.bt2" && ! -f "${BOWTIE2_INDEX}.1.bt2l" ]]; then
    echo "ERROR: Bowtie2 index files not found for prefix: $BOWTIE2_INDEX"
    exit 1
fi

# Explicit sample list
R1_FILES=(
  "20260409_DU145_Veh_1_CC14031_S189_L008_R1_001.fastq.gz"
  "20260409_DU145_Veh_2_CC14031_S190_L008_R1_001.fastq.gz"
  "20260409_DU145_Veh_3_CC14031_S191_L008_R1_001.fastq.gz"
  "20260409_DU145_Tegto_1_CC14031_S192_L008_R1_001.fastq.gz"
  "20260409_DU145_Tegto_2_CC14031_S193_L008_R1_001.fastq.gz"
  "20260409_DU145_Tegto_3_CC14031_S194_L008_R1_001.fastq.gz"
)

R1="${R1_FILES[$SLURM_ARRAY_TASK_ID]}"
R2="${R1/_R1_001.fastq.gz/_R2_001.fastq.gz}"

[[ -f "$R1" ]] || { echo "Missing R1: $R1"; exit 1; }
[[ -f "$R2" ]] || { echo "Missing R2: $R2"; exit 1; }

base=$(basename "$R1" _R1_001.fastq.gz)
sample=$(echo "$base" | sed -E 's/^20260409_//; s/_CC[0-9]+_S[0-9]+_L[0-9]+$//')

echo "=========================================="
echo "Task ID : $SLURM_ARRAY_TASK_ID"
echo "Sample  : $sample"
echo "R1      : $R1"
echo "R2      : $R2"
echo "=========================================="

bowtie2 \
    -x "$BOWTIE2_INDEX" \
    -1 "$R1" \
    -2 "$R2" \
    -p "$THREADS" \
    --very-sensitive-local \
    --no-mixed \
    --no-discordant \
    -X 2000 \
    2> "bowtie2_logs/${sample}.bowtie2.log" \
| samtools view -@ "$THREADS" -bS - \
| samtools sort -@ "$THREADS" -o "bam/${sample}.sorted.bam" -

samtools index -@ "$THREADS" "bam/${sample}.sorted.bam"
samtools flagstat -@ "$THREADS" "bam/${sample}.sorted.bam" > "bam/${sample}.flagstat.txt"

echo "Finished: $sample"
