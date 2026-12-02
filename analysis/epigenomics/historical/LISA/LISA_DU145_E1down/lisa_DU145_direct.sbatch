#!/bin/bash
#SBATCH -p short
#SBATCH -t 0-12:00
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -J LISA_DU145
#SBATCH -o LISA_%j.out
#SBATCH -e LISA_%j.err

module load miniconda3 2>/dev/null || true
source activate lisa_py310
export PYTHONNOUSERSITE=1

export LISA_PERSIST="/n/data2/dfci/cancerbio/sicinski/$USER/lisa"
export XDG_CACHE_HOME="$LISA_PERSIST/cache"
export TMPDIR="/tmp/$USER/lisa_tmp"
mkdir -p "$TMPDIR"

cd /home/cc452/sicinskilab/results/LISA/LISA_DU145_E1down

# Direct-only to avoid the DNase/H3K27ac ISD dtype crash
# Background must be > query (3044), so use 6000 (lighter than 10000)
lisa oneshot hg38 DU145_E1_down_genes.clean.txt \
  --assays Direct \
  -b 6000 \
  --seed 2556 \
  > lisa_DU145_E1down_hg38_Direct.tsv \
  2> lisa_DU145_E1down_hg38_Direct.log
