suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

in_counts <- "counts/H3K27me3_multicov.tsv"
out_dir <- "deseq2"
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

x <- read.delim(in_counts, header=FALSE, stringsAsFactors=FALSE)
stopifnot(ncol(x) >= 7)

coord <- x[,1:3]
counts <- as.matrix(x[,4:ncol(x)])
mode(counts) <- "integer"

samples <- c("MCF7_Veh_1","MCF7_Veh_2","MCF7_Tegto_1","MCF7_Tegto_2")
colnames(counts) <- samples

coldata <- data.frame(
  row.names = samples,
  condition = factor(c("Veh","Veh","Tegto","Tegto"), levels=c("Veh","Tegto"))
)

dds <- DESeqDataSetFromMatrix(countData=counts, colData=coldata, design=~condition)
dds <- DESeq(dds)

res <- results(dds, contrast=c("condition","Tegto","Veh"))
resLFC <- lfcShrink(dds, coef="condition_Tegto_vs_Veh", res=res, type="apeglm")

res_tbl <- as.data.frame(resLFC) %>%
  tibble::rownames_to_column("peak_id") %>%
  bind_cols(setNames(coord, c("Chr","Start","End")))

write.csv(res_tbl, file.path(out_dir, "H3K27me3_Tegto_vs_Veh_DESeq2_peaks.csv"),
          row.names=FALSE, quote=FALSE)
