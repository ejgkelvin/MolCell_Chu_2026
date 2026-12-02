suppressPackageStartupMessages({
  library(data.table)
})

res <- fread("07_deseq2/DU145_ATAC_PF_vs_DMSO.DESeq2.csv")
res[, padj := as.numeric(padj)]
res[, log2FoldChange := as.numeric(log2FoldChange)]

# thresholds
PADJ_CUT <- 0.05
LFC_CUT  <- 0.5

sig <- res[!is.na(padj) & padj < PADJ_CUT & !is.na(log2FoldChange)]

up   <- sig[log2FoldChange >=  LFC_CUT]
down <- sig[log2FoldChange <= -LFC_CUT]

# peak_id is like "peak_123"; we need genomic coords from union bed
bed <- fread("05_union/DU145_ATAC_unionPeaks.bed", col.names=c("chr","start","end"))
bed[, peak_id := paste0("peak_", .I)]

m_up   <- merge(bed, up[, .(peak_id, log2FoldChange, padj)], by="peak_id")
m_down <- merge(bed, down[, .(peak_id, log2FoldChange, padj)], by="peak_id")

dir.create("07_deseq2/bed", showWarnings=FALSE, recursive=TRUE)

# BED6 + extra cols
fwrite(m_up[, .(chr,start,end,peak_id,log2FoldChange,padj)],
       "07_deseq2/bed/DU145_ATAC_PF_up.padj0.05_lfc0.5.bed",
       sep="\t", col.names=FALSE)

fwrite(m_down[, .(chr,start,end,peak_id,log2FoldChange,padj)],
       "07_deseq2/bed/DU145_ATAC_PF_down.padj0.05_lfc0.5.bed",
       sep="\t", col.names=FALSE)

cat("UP:", nrow(m_up), "DOWN:", nrow(m_down), "\n")
