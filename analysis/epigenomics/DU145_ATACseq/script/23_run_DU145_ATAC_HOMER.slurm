#!/bin/bash
#SBATCH -J DU145_ATAC_HOMER
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=16G
#SBATCH -t 0-06:00
#SBATCH -o 09_logs/DU145_ATAC_HOMER.%j.out
#SBATCH -e 09_logs/DU145_ATAC_HOMER.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate homer_env
set -u

cd "${SLURM_SUBMIT_DIR}"

OUTBASE=19_HOMER_ATAC
mkdir -p "${OUTBASE}/runs"

echo "Using HOMER from:"
which findMotifsGenome.pl
findMotifsGenome.pl 2>&1 | head -n 5 || true

findMotifsGenome.pl \
  ${OUTBASE}/DU145_ATAC_Tegto_GAIN_promoter.foreground.bed \
  hg38 \
  ${OUTBASE}/runs/DU145_ATAC_Tegto_GAIN_promoter_HOMER \
  -bg ${OUTBASE}/DU145_ATAC_Tegto_GAIN_promoter.background.bed \
  -size given \
  -mask \
  -p 2

findMotifsGenome.pl \
  ${OUTBASE}/DU145_ATAC_Tegto_LOSS_promoter.foreground.bed \
  hg38 \
  ${OUTBASE}/runs/DU145_ATAC_Tegto_LOSS_promoter_HOMER \
  -bg ${OUTBASE}/DU145_ATAC_Tegto_LOSS_promoter.background.bed \
  -size given \
  -mask \
  -p 2

findMotifsGenome.pl \
  ${OUTBASE}/DU145_ATAC_Tegto_GAIN_intragenic.foreground.bed \
  hg38 \
  ${OUTBASE}/runs/DU145_ATAC_Tegto_GAIN_intragenic_HOMER \
  -bg ${OUTBASE}/DU145_ATAC_Tegto_GAIN_intragenic.background.bed \
  -size given \
  -mask \
  -p 2

echo "Done. Main outputs:"
find ${OUTBASE}/runs -name knownResults.txt -ls
