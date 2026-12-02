suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

fc_file <- "06_counts/HCC1806_ATAC_unionPeaks.featureCounts.txt"
dt <- fread(fc_file, data.table = FALSE, skip = "#")

count_mat <- as.matrix(dt[, -(1:6)])
rownames(count_mat) <- dt$Geneid

cn <- basename(colnames(count_mat))
cn <- sub("\\.bam$", "", cn)
cn <- sub("\\.tn5shift$", "", cn)
colnames(count_mat) <- cn

samples <- data.frame(
  sample = colnames(count_mat),
  condition = ifelse(grepl("^HCC1806PF", colnames(count_mat)), "PF", "DMSO"),
  row.names = colnames(count_mat),
  stringsAsFactors = FALSE
)
samples$condition <- factor(samples$condition, levels = c("DMSO","PF"))

dds <- DESeqDataSetFromMatrix(round(count_mat), samples, ~ condition)
dds <- dds[rowSums(counts(dds)) >= 20, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition","PF","DMSO"))
res <- lfcShrink(dds, coef = "condition_PF_vs_DMSO", res = res, type = "apeglm")

res_df <- as.data.frame(res)
res_df$peak_id <- rownames(res_df)

dir.create("07_deseq2", showWarnings = FALSE, recursive = TRUE)
write.csv(res_df, "07_deseq2/HCC1806_ATAC_PF_vs_DMSO.DESeq2.csv", row.names = FALSE)
write.csv(counts(dds, normalized = TRUE), "07_deseq2/HCC1806_ATAC_unionPeaks.normCounts.csv")

# size factors for quick check
sf <- data.frame(sample=names(sizeFactors(dds)), sizeFactor=as.numeric(sizeFactors(dds)))
write.csv(sf, "07_deseq2/HCC1806_ATAC.sizeFactors.csv", row.names=FALSE)

message("Done.")
