#!/usr/bin/env bash
#SBATCH -J MB468_H3K27ac_align
#SBATCH -p short
#SBATCH -c 12
#SBATCH --mem=48G
#SBATCH -t 08:00:00
#SBATCH -o logs/align.%j.out
#SBATCH -e logs/align.%j.err

set -euo pipefail
mkdir -p logs

./01_align_bowtie2_mb468.sh samples_mb468_align.tsv ${SLURM_CPUS_PER_TASK}
