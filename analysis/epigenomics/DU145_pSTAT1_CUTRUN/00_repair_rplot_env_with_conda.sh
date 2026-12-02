#!/bin/bash
set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate rplot_env
set -u

conda install -y -n rplot_env -c conda-forge \
  r-data.table \
  r-ggplot2 \
  bioconductor-deseq2 \
  r-pheatmap \
  r-rcolorbrewer \
  r-matrixstats \
  bioconductor-apeglm \
  r-ashr \
  bioconductor-enhancedvolcano \
  r-tidyr \
  r-dplyr \
  r-tibble \
  r-readr
