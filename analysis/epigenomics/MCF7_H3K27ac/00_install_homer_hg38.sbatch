#!/bin/bash
#SBATCH -J homer_hg38_install
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 06:00:00
#SBATCH -o slurm_homerInstall_%j.out
#SBATCH -e slurm_homerInstall_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

module load homer 2>/dev/null || true

HOMER_USER="${HOME}/.homer"
mkdir -p "${HOMER_USER}"

# Use user-local install directory
perl /n/app/homer/5.1/configureHomer.pl -list || true

# Install hg38 into user directory
perl /n/app/homer/5.1/configureHomer.pl -install hg38 -d "${HOMER_USER}"

echo "[INFO] Installed genomes in: ${HOMER_USER}"
find "${HOMER_USER}" -maxdepth 3 -type d | head -n 50
