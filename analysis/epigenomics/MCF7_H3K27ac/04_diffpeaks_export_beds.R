suppressPackageStartupMessages({
  library(tidyverse)
})

in_csv <- "deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv"
out_dir <- "downstream"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

PADJ <- 0.05
LFC  <- 1.0

res <- read.csv(in_csv, stringsAsFactors = FALSE)

stopifnot(all(c("peak_id","log2FoldChange","padj","Chr","Start","End") %in% colnames(res)))

res2 <- res %>%
  mutate(sig = !is.na(padj) & padj < PADJ & abs(log2FoldChange) >= LFC,
         direction = case_when(
           sig & log2FoldChange >=  LFC ~ "GAIN_in_Tegto",
           sig & log2FoldChange <= -LFC ~ "LOSS_in_Tegto",
           TRUE ~ "NS"
         ))

# Summary table
sum_tbl <- res2 %>%
  count(direction) %>%
  mutate(PADJ = PADJ, LFC = LFC) %>%
  relocate(PADJ, LFC)

write.csv(sum_tbl, file.path(out_dir, "diffpeaks_summary_counts.csv"),
          row.names = FALSE, quote = FALSE)

# Export BEDs for gained/lost
bed_gain <- res2 %>%
  filter(direction == "GAIN_in_Tegto") %>%
  transmute(Chr, Start, End, peak_id, score = 0, strand = ".") %>%
  arrange(Chr, Start)

bed_loss <- res2 %>%
  filter(direction == "LOSS_in_Tegto") %>%
  transmute(Chr, Start, End, peak_id, score = 0, strand = ".") %>%
  arrange(Chr, Start)

write.table(bed_gain, file.path(out_dir, "H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(bed_loss, file.path(out_dir, "H3K27ac_LOSS_in_Tegto_padj0.05_lfc1.bed"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# Top tables
write.csv(res2 %>% filter(direction=="GAIN_in_Tegto") %>% arrange(padj) %>% head(500),
          file.path(out_dir, "Top500_GAIN_in_Tegto.csv"), row.names=FALSE, quote=FALSE)
write.csv(res2 %>% filter(direction=="LOSS_in_Tegto") %>% arrange(padj) %>% head(500),
          file.path(out_dir, "Top500_LOSS_in_Tegto.csv"), row.names=FALSE, quote=FALSE)

message("[INFO] Wrote: ", out_dir)
print(sum_tbl)
