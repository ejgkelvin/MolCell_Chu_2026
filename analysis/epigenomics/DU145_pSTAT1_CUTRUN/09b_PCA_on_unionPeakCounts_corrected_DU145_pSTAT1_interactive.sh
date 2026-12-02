#!/bin/bash
set -euo pipefail

mkdir -p logs qc_counts_corrected

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate deseq2_env
set -u

Rscript - <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

infile <- "counts_corrected/DU145_pSTAT1_corrected.unionPeakCounts.tsv"
outdir <- "qc_counts_corrected"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

dt <- fread(infile)

count_cols <- c("Veh_1","Veh_2","Veh_3","Tegto_1","Tegto_2","Tegto_3")
stopifnot(all(count_cols %in% colnames(dt)))

mat <- as.matrix(dt[, ..count_cols])
rownames(mat) <- dt$peak_id

# keep peaks with signal in at least 2 samples
keep <- rowSums(mat >= 10) >= 2
mat_filt <- mat[keep, , drop = FALSE]

logmat <- log2(mat_filt + 1)

pca <- prcomp(t(logmat), center = TRUE, scale. = TRUE)

pca_df <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  condition = c("Veh","Veh","Veh","Tegto","Tegto","Tegto")
)

var_expl <- (pca$sdev^2) / sum(pca$sdev^2)

p <- ggplot(pca_df, aes(PC1, PC2, color = condition, label = sample)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 4) +
  theme_bw(base_size = 12) +
  labs(
    title = "DU145 pSTAT1 CUT&RUN PCA on union-peak counts",
    x = sprintf("PC1 (%.1f%%)", 100 * var_expl[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * var_expl[2])
  )

ggsave(
  file.path(outdir, "DU145_pSTAT1_corrected.unionPeakCounts.PCA.pdf"),
  p, width = 6.5, height = 5.5
)

cor_mat <- cor(logmat, method = "pearson")

write.table(
  cor_mat,
  file = file.path(outdir, "DU145_pSTAT1_corrected.unionPeakCounts.pearson.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

pdf(file.path(outdir, "DU145_pSTAT1_corrected.unionPeakCounts.pearson_heatmap.pdf"),
    width = 6.5, height = 6)
par(mar = c(8, 8, 2, 2))
heatmap(
  cor_mat,
  symm = TRUE,
  scale = "none",
  margins = c(8, 8)
)
dev.off()

write.table(
  data.frame(sample = rownames(pca$x), pca$x),
  file = file.path(outdir, "DU145_pSTAT1_corrected.unionPeakCounts.PCA.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("Input peaks:", nrow(mat), "\n")
cat("Filtered peaks:", nrow(mat_filt), "\n")
cat("Done.\n")
RSCRIPT
