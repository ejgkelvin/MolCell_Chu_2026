#!/bin/bash
set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh

ENVS=(
  "rplot_env_heatmap"
  "deseq2_env"
  "xenium_r"
  "chipanno_env"
)

for ENVNAME in "${ENVS[@]}"; do
  echo "=================================================="
  echo "Checking env: $ENVNAME"
  echo "=================================================="

  set +u
  conda activate "$ENVNAME"
  set -u

  Rscript - <<'RSCRIPT'
pkgs <- c(
  "data.table",
  "ggplot2",
  "DESeq2",
  "pheatmap",
  "RColorBrewer",
  "matrixStats",
  "apeglm",
  "ashr",
  "EnhancedVolcano",
  "tidyr",
  "dplyr",
  "tibble",
  "readr"
)

cat("R executable:\n")
print(Sys.which("R"))
cat(".libPaths():\n")
print(.libPaths())

res <- data.frame(
  package = pkgs,
  installed = vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
)
print(res, row.names = FALSE)
cat("Installed package count:", nrow(installed.packages()), "\n")
RSCRIPT

  conda deactivate
  echo
done
