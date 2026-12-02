#!/bin/bash
set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate rplot_env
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
cat("\n.libPaths():\n")
print(.libPaths())

cat("\nPackage availability in current env:\n")
res <- data.frame(
  package = pkgs,
  installed = vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
)
print(res, row.names = FALSE)

cat("\nInstalled package count:\n")
print(nrow(installed.packages()))
RSCRIPT
