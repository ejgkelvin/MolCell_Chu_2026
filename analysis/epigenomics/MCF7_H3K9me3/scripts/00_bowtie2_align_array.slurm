#!/bin/bash
#SBATCH -J MCF7_H3K9me3_bowtie2
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -o logs/%x.%A_%a.out
#SBATCH -e logs/%x.%A_%a.err
#SBATCH --array=1-4

set -eo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate bowtie_env

# -------------------------
# Inputs
# -------------------------
IDX="$HOME/sicinskilab/reference_data/hg38"
FQDIR="$HOME/sicinskilab/raw_data/Chen/MCF7_H3K9me3"

# Keep sample base names consistent with your existing naming
SAMPLES=(
  MCF7_Veh_H3K9me3_1
  MCF7_Veh_H3K9me3_2
  MCF7_Tagto_H3K9me3_1
  MCF7_Tagto_H3K9me3_2
)

s=${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]}

r1="$FQDIR/${s}_R1.fastq.gz"
r2="$FQDIR/${s}_R2.fastq.gz"

# Canonicalize Tagto->Tegto for outputs
out_base=$(echo "$s" | sed 's/Tagto/Tegto/g')

# -------------------------
# Output
# -------------------------
bam="${out_base}_aln.bam"
bai="${bam}.bai"
bt2log="qc/${out_base}.bowtie2.log"

mkdir -p qc

echo "[INFO] sample: $s"
echo "[INFO] R1: $r1"
echo "[INFO] R2: $r2"
echo "[INFO] out: $bam"

# Sanity
test -s "$r1"
test -s "$r2"

# -------------------------
# Align + sort (streaming)
# -------------------------
# --local matches your previous run; you can switch to --very-sensitive later if desired.
# Add --no-mixed --no-discordant to enforce proper PE behavior (recommended here).
bowtie2 -p ${SLURM_CPUS_PER_TASK} -q --local --no-mixed --no-discordant \
  -x "$IDX" -1 "$r1" -2 "$r2" 2> "$bt2log" \
| samtools view -@ ${SLURM_CPUS_PER_TASK} -bS - \
| samtools sort -@ ${SLURM_CPUS_PER_TASK} -m 2G -o "$bam" -

samtools index -@ ${SLURM_CPUS_PER_TASK} "$bam"

# -------------------------
# QC
# -------------------------
samtools flagstat -@ ${SLURM_CPUS_PER_TASK} "$bam" > "qc/${out_base}.flagstat.txt"
samtools idxstats "$bam" > "qc/${out_base}.idxstats.txt"

echo "[OK] done: $bam"
