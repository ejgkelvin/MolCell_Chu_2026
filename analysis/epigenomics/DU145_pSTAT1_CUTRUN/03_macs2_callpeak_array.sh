#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -J DU145_pSTAT1_macs2
#SBATCH --array=0-5
#SBATCH -o logs/DU145_pSTAT1_macs2_%A_%a.out
#SBATCH -e logs/DU145_pSTAT1_macs2_%A_%a.err

set -euo pipefail

mkdir -p logs macs2

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate macs2_env
set -u

IP_BAMS=(
  "bam/DU145_Veh_1.sorted.bam"
  "bam/DU145_Veh_2.sorted.bam"
  "bam/DU145_Veh_3.sorted.bam"
  "bam/DU145_Tegto_1.sorted.bam"
  "bam/DU145_Tegto_2.sorted.bam"
  "bam/DU145_Tegto_3.sorted.bam"
)

CTRL_BAMS=(
  "bam/DMSOInput_aln.bam"
  "bam/DMSOInput_aln.bam"
  "bam/DMSOInput_aln.bam"
  "bam/PFInput_aln.bam"
  "bam/PFInput_aln.bam"
  "bam/PFInput_aln.bam"
)

IP="${IP_BAMS[$SLURM_ARRAY_TASK_ID]}"
CTRL="${CTRL_BAMS[$SLURM_ARRAY_TASK_ID]}"

[[ -f "$IP" ]]   || { echo "Missing IP BAM: $IP"; exit 1; }
[[ -f "$CTRL" ]] || { echo "Missing control BAM: $CTRL"; exit 1; }

sample=$(basename "$IP" .sorted.bam)

echo "IP   : $IP"
echo "CTRL : $CTRL"
echo "NAME : $sample"

mkdir -p "macs2/${sample}"

macs2 callpeak \
  -t "$IP" \
  -c "$CTRL" \
  -f BAMPE \
  -g hs \
  -n "$sample" \
  --outdir "macs2/${sample}" \
  -q 0.01 \
  --keep-dup all

echo "Finished MACS2 for $sample"
