#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

in_counts <- "06_union_counts/counts_with_header.tsv"
outdir    <- "07_deseq2"
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

cts <- read_tsv(in_counts, show_col_types = FALSE)
peak_tbl <- cts %>% select(chr, start, end)

count_mat <- cts %>%
  select(MCF7_Veh_1, MCF7_Veh_2, MCF7_Tegto_1, MCF7_Tegto_2) %>%
  as.data.frame()
rownames(count_mat) <- paste(peak_tbl$chr, peak_tbl$start, peak_tbl$end, sep=":")

coldata <- tibble(
  sample = colnames(count_mat),
  condition = c("Veh","Veh","Tegto","Tegto")
) %>% column_to_rownames("sample")

dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(count_mat)),
  colData = coldata,
  design = ~ condition
)
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition","Tegto","Veh"))

res_tbl <- as.data.frame(res) %>%
  rownames_to_column("peak_id") %>%
  separate(peak_id, into=c("chr","start","end"), sep=":", remove=FALSE) %>%
  mutate(start=as.integer(start), end=as.integer(end)) %>%
  relocate(chr,start,end,peak_id)

write_tsv(res_tbl, file.path(outdir, "MCF7_H3K9ac_Tegto_vs_Veh.DESeq2_all_peaks.tsv"))

sig_padj <- 0.05
lfc_cut  <- 1.0

gain <- res_tbl %>% filter(!is.na(padj), padj < sig_padj, log2FoldChange >=  lfc_cut)
loss <- res_tbl %>% filter(!is.na(padj), padj < sig_padj, log2FoldChange <= -lfc_cut)

write_tsv(gain, file.path(outdir, "MCF7_H3K9ac_GAIN_in_Tegto_padj0.05_lfc1.tsv"))
write_tsv(loss, file.path(outdir, "MCF7_H3K9ac_LOSS_in_Tegto_padj0.05_lfc1.tsv"))

write_tsv(gain %>% select(chr,start,end), file.path(outdir, "H3K9ac_GAIN_in_Tegto_padj0.05_lfc1.bed"))
write_tsv(loss %>% select(chr,start,end), file.path(outdir, "H3K9ac_LOSS_in_Tegto_padj0.05_lfc1.bed"))

summary_tbl <- tibble(
  metric = c("tested_peaks","sig_padj<0.05","GAIN_padj<0.05_LFC>=1","LOSS_padj<0.05_LFC<=-1"),
  value  = c(nrow(res_tbl),
             sum(!is.na(res_tbl$padj) & res_tbl$padj < sig_padj),
             nrow(gain), nrow(loss))
)
write_tsv(summary_tbl, file.path(outdir, "MCF7_H3K9ac_Tegto_vs_Veh.summary.tsv"))
print(summary_tbl)
