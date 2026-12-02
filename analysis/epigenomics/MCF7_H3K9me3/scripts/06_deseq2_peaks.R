suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
})

COUNT_TSV <- "counts/union_peaks.multicov.tsv"
OUTDIR   <- "deseq2"
PREFIX   <- "MCF7_H3K9me3_Tegto_vs_Veh"
PADJ_CUT <- 0.05
LFC_CUT  <- 1.0

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

ct <- readr::read_tsv(COUNT_TSV, col_names = FALSE, show_col_types = FALSE)
stopifnot(ncol(ct) == 7)

colnames(ct) <- c("chr","start","end",
                  "MCF7_Veh_H3K9me3_1",
                  "MCF7_Veh_H3K9me3_2",
                  "MCF7_Tegto_H3K9me3_1",
                  "MCF7_Tegto_H3K9me3_2")

ct <- ct %>%
  mutate(peak_id = paste(chr, start, end, sep=":")) %>%
  select(peak_id, chr, start, end, everything())

count_mat <- ct %>%
  select(starts_with("MCF7_")) %>%
  as.data.frame()
rownames(count_mat) <- ct$peak_id
count_mat <- round(as.matrix(count_mat))

coldata <- tibble(
  sample_id = colnames(count_mat),
  condition = ifelse(grepl("_Tegto_", sample_id), "Tegto", "Veh")
) %>%
  mutate(condition = factor(condition, levels = c("Veh","Tegto"))) %>%
  as.data.frame()
rownames(coldata) <- coldata$sample_id

dds0 <- DESeqDataSetFromMatrix(countData = count_mat,
                               colData   = coldata,
                               design    = ~ condition)

keep <- rowSums(counts(dds0)) >= 10
dds0 <- dds0[keep,]

dds <- tryCatch({
  DESeq(dds0)
}, error = function(e) {
  msg <- conditionMessage(e)
  message("DESeq() failed: ", msg)
  message("Applying fallback: use gene-wise dispersions as final dispersions + Wald test.")

  dds2 <- estimateSizeFactors(dds0)
  dds2 <- estimateDispersionsGeneEst(dds2)
  dispersions(dds2) <- mcols(dds2)$dispGeneEst
  dds2 <- nbinomWaldTest(dds2)
  dds2
})

rn <- resultsNames(dds)
message("resultsNames(dds): ", paste(rn, collapse = " | "))

coef_name <- "condition_Tegto_vs_Veh"
if (!(coef_name %in% rn)) stop("Missing expected coefficient: ", coef_name)

res0 <- results(dds, name = coef_name) %>%
  as.data.frame() %>%
  rownames_to_column("peak_id") %>%
  left_join(ct %>% select(peak_id, chr, start, end), by="peak_id") %>%
  relocate(chr, start, end, .after=peak_id)

message("results() columns: ", paste(colnames(res0), collapse = ", "))

# Robustly identify FC column
fc_col <- NULL
if ("log2FoldChange" %in% colnames(res0)) {
  fc_col <- "log2FoldChange"
} else {
  # Look for any column containing 'log2FoldChange'
  hits <- colnames(res0)[grepl("log2FoldChange", colnames(res0), fixed = TRUE)]
  if (length(hits) >= 1) fc_col <- hits[1]
}

if (is.null(fc_col)) {
  stop("Could not find any log2FoldChange column. Columns are: ",
       paste(colnames(res0), collapse=", "))
}

# Rename fold-change column to log2FC
res <- res0
colnames(res)[colnames(res) == fc_col] <- "log2FC"

# Ensure padj exists (it should)
if (!("padj" %in% colnames(res))) {
  stop("No padj column found. Columns are: ", paste(colnames(res), collapse=", "))
}

res <- res %>% arrange(padj)

out_all <- file.path(OUTDIR, paste0(PREFIX, ".DESeq2_all_peaks.tsv"))
readr::write_tsv(res, out_all)

gain <- res %>% filter(!is.na(padj), padj < PADJ_CUT, log2FC >=  LFC_CUT)
loss <- res %>% filter(!is.na(padj), padj < PADJ_CUT, log2FC <= -LFC_CUT)

gain_bed <- gain %>% select(chr, start, end, peak_id, log2FC, padj)
loss_bed <- loss %>% select(chr, start, end, peak_id, log2FC, padj)

out_gain <- file.path(OUTDIR, "H3K9me3_GAIN_in_Tegto_padj0.05_lfc1.bed")
out_loss <- file.path(OUTDIR, "H3K9me3_LOSS_in_Tegto_padj0.05_lfc1.bed")

readr::write_tsv(gain_bed, out_gain, col_names = FALSE)
readr::write_tsv(loss_bed, out_loss, col_names = FALSE)

summ <- tibble(
  metric = c("tested_peaks", "sig_padj<0.05", "GAIN_padj<0.05_LFC>=1", "LOSS_padj<0.05_LFC<=-1"),
  value  = c(nrow(res),
             sum(!is.na(res$padj) & res$padj < PADJ_CUT),
             nrow(gain),
             nrow(loss))
)
readr::write_tsv(summ, file.path(OUTDIR, paste0(PREFIX, ".summary.tsv")))

message("[OK] DESeq2 done.")
message("All:  ", out_all)
message("GAIN: ", out_gain)
message("LOSS: ", out_loss)
