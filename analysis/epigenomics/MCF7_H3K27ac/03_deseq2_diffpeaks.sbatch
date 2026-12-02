#!/bin/bash
#SBATCH -J MCF7_H3K27ac_DESeq2
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o slurm_deseq2_%j.out
#SBATCH -e slurm_deseq2_%j.err

set -euo pipefail

# Always run from the directory where you submitted sbatch
cd "${SLURM_SUBMIT_DIR}"

# Conda activation (avoid conda hook failures under nounset)
set +u
source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
conda activate deseq2_env
set -u

echo "[INFO] Host: $(hostname)"
echo "[INFO] PWD:  $(pwd)"
echo "[INFO] R:    $(which Rscript)"

# Sanity check: counts must exist here
if [[ ! -d counts ]]; then
  echo "[ERROR] counts/ not found in $(pwd). Did you run 02 here?"
  ls -lh
  exit 1
fi

# Write the R script into the submit directory (readable, not executable)
cat > 03_deseq2_diffpeaks.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
})

counts_dir <- "counts"
fc_file    <- file.path(counts_dir, "H3K27ac_featureCounts.txt")
mc_file    <- file.path(counts_dir, "H3K27ac_multicov.tsv")

out_dir <- "deseq2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (file.exists(fc_file)) {
  message("[INFO] Reading featureCounts: ", fc_file)
  fc <- read.delim(fc_file, comment.char = "#", check.names = FALSE)
  sample_cols <- setdiff(colnames(fc), c("Geneid","Chr","Start","End","Strand","Length"))
  counts <- fc %>%
    dplyr::select(Geneid, all_of(sample_cols)) %>%
    tibble::column_to_rownames("Geneid") %>%
    as.matrix()
  peak_annot <- fc %>% dplyr::select(Geneid, Chr, Start, End) %>% dplyr::rename(peak_id = Geneid)

} else if (file.exists(mc_file)) {
  message("[INFO] Reading bedtools multicov: ", mc_file)
  mc <- read.delim(mc_file, header = FALSE, check.names = FALSE)
  stopifnot(ncol(mc) == 3 + 6)
  colnames(mc) <- c("Chr","Start","End",
                    "MCF7_Veh_H3K27ac_1_aln.bam",
                    "MCF7_Veh_H3K27ac_2_aln.bam",
                    "MCF7_Veh_H3K27ac_3_aln.bam",
                    "MCF7_Tegto_H3K27ac_1_aln.bam",
                    "MCF7_Tegto_H3K27ac_2_aln.bam",
                    "MCF7_Tegto_H3K27ac_3_aln.bam")
  mc <- mc %>% mutate(peak_id = paste0("peak_", row_number()))
  peak_annot <- mc %>% dplyr::select(peak_id, Chr, Start, End)
  counts <- mc %>% dplyr::select(-Chr,-Start,-End) %>%
    tibble::column_to_rownames("peak_id") %>% as.matrix()

} else {
  stop("[ERROR] No counts found. Expected: ", fc_file, " or ", mc_file)
}

storage.mode(counts) <- "integer"

samples <- colnames(counts)
condition <- ifelse(grepl("^MCF7_Veh_", samples), "Veh",
                    ifelse(grepl("^MCF7_Tegto_", samples), "Tegto", NA))
stopifnot(!any(is.na(condition)))

coldata <- data.frame(sample = samples,
                      condition = factor(condition, levels = c("Veh","Tegto")))
rownames(coldata) <- coldata$sample

dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition","Tegto","Veh"))

if (requireNamespace("apeglm", quietly = TRUE)) {
  res_shr <- lfcShrink(dds, coef = "condition_Tegto_vs_Veh", type = "apeglm")
} else {
  res_shr <- res
}

res_tbl <- as.data.frame(res_shr) %>%
  rownames_to_column("peak_id") %>%
  left_join(peak_annot, by = "peak_id") %>%
  arrange(padj)

write.csv(res_tbl,
          file.path(out_dir, "H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv"),
          row.names = FALSE, quote = FALSE)

v <- vst(dds, blind = TRUE)
mat <- assay(v)

cor_mat <- cor(mat, method = "spearman")
write.csv(cor_mat, file.path(out_dir, "sample_spearman_correlation.csv"), quote = FALSE)

pca <- prcomp(t(mat))
pca_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2],
                     condition = coldata$condition,
                     sample = rownames(coldata))

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = condition, label = sample)) +
  geom_point(size = 3) +
  theme_classic(base_size = 12)

ggsave(file.path(out_dir, "PCA_vst.png"), p_pca, width = 6, height = 5, dpi = 300)

png(file.path(out_dir, "MA_plot.png"), width = 900, height = 750)
plotMA(res, main = "H3K27ac peaks: Tegto vs Veh", ylim = c(-4,4))
dev.off()

message("[INFO] Done. Outputs in: ", out_dir)
RSCRIPT

chmod 644 03_deseq2_diffpeaks.R

# IMPORTANT: run via Rscript (do not execute the .R file)
Rscript 03_deseq2_diffpeaks.R
