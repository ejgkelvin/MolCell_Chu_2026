#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-10:00
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH --job-name MCF7_H3K27me3_bw
#SBATCH -o logs/bamCov_%A_%a.out
#SBATCH -e logs/bamCov_%A_%a.err
#SBATCH --array=1-4
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

mkdir -p bigwig qc_bigwig

set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deeptools_env
set -u

# sample list (must match BAM names created by bowtie2 array)
mapfile -t SAMPLES < <(cat <<'TAB'
MCF7_Veh_H3K27me3_1
MCF7_Veh_H3K27me3_2
MCF7_Tegto_H3K27me3_1
MCF7_Tegto_H3K27me3_2
TAB
)

sample="${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]}"
bam="bam/${sample}_aln.bam"
out="bigwig/${sample}_aln.bam.bw"

[[ -s "$bam" ]] || { echo "ERROR: missing BAM $bam"; exit 2; }

# Parameters: keep consistent across samples
bamCoverage -b "$bam" -o "$out" \
  --binSize 25 \
  --normalizeUsing RPGC --effectiveGenomeSize 2913022398 \
  --extendReads 200 \
  --numberOfProcessors 4

# QC summary
module load ucsc-tools/475 2>/dev/null || true
bigWigInfo "$out" | egrep "basesCovered|mean|min|max|std" > "qc_bigwig/${sample}.bigWigInfo.txt"

echo "[DONE] $out"
