suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(ggplot2)
})

# rebuild dds exactly like your main script
fc_file <- "06_counts/DU145_ATAC_unionPeaks.featureCounts.txt"
dt <- fread(fc_file, data.table = FALSE, skip = "#")
count_mat <- as.matrix(dt[, -(1:6)])
rownames(count_mat) <- dt$Geneid

cn <- basename(colnames(count_mat))
cn <- sub("\\.bam$", "", cn)
cn <- sub("\\.tn5shift$", "", cn)
colnames(count_mat) <- cn

samples <- data.frame(
  sample = colnames(count_mat),
  condition = ifelse(grepl("^DU145PF", colnames(count_mat)), "PF", "DMSO"),
  row.names = colnames(count_mat),
  stringsAsFactors = FALSE
)
samples$condition <- factor(samples$condition, levels = c("DMSO","PF"))

dds <- DESeqDataSetFromMatrix(round(count_mat), samples, ~ condition)
dds <- dds[rowSums(counts(dds)) >= 20, ]
dds <- DESeq(dds)

# size factors
sf <- data.frame(sample=names(sizeFactors(dds)), sizeFactor=as.numeric(sizeFactors(dds)))
write.csv(sf, "07_deseq2/DU145_ATAC.sizeFactors.csv", row.names=FALSE)

# VST + PCA
vsd <- vst(dds, blind=FALSE)
p <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
percentVar <- round(100 * attr(p, "percentVar"))
gp <- ggplot(p, aes(PC1, PC2, color=condition, label=name)) +
  geom_point(size=3) +
  geom_text(vjust=-0.8, size=3) +
  xlab(paste0("PC1: ", percentVar[1], "%")) +
  ylab(paste0("PC2: ", percentVar[2], "%")) +
  theme_classic(base_size=12)
ggsave("07_deseq2/DU145_ATAC.PCA.pdf", gp, width=5.2, height=4.4)

# MA plot
res <- results(dds, contrast=c("condition","PF","DMSO"))
pdf("07_deseq2/DU145_ATAC.MA.pdf", width=5.2, height=4.4)
plotMA(res, ylim=c(-3,3))
dev.off()

message("Wrote sizeFactors + PCA + MA")
