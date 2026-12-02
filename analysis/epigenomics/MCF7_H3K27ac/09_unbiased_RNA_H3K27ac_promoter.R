suppressPackageStartupMessages({
  library(tidyverse)
})

rna_csv  <- "DEG_MCF7_Tegto_vs_Veh.csv"
peak_csv <- "deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv"
all_annot <- "downstream/annotation_bedtools/ALLPEAKS.closestTSS.annot.tsv"

out_dir <- "downstream/RNA_integration_unbiased"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

RNA_PADJ <- 0.05
RNA_LFC  <- 0.5   # <- unbiased workflow usually works better with 0.5; change if you want
PEAK_PADJ <- 0.05
PEAK_LFC  <- 1.0

pick_col <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

# RNA
rna <- read.csv(rna_csv, stringsAsFactors = FALSE, check.names = FALSE)
sym_col  <- pick_col(rna, c("symbol","SYMBOL","gene_symbol","Gene","gene","gene_name","GeneName","external_gene_name"))
lfc_col  <- pick_col(rna, c("log2FoldChange","log2FC","logFC","LFC"))
padj_col <- pick_col(rna, c("padj","qvalue","FDR","adj.P.Val"))
if (is.na(sym_col) || is.na(lfc_col) || is.na(padj_col)) stop("[ERROR] RNA columns not found.")

rna2 <- rna %>%
  transmute(symbol = as.character(.data[[sym_col]]),
            rna_log2FC = as.numeric(.data[[lfc_col]]),
            rna_padj = suppressWarnings(as.numeric(.data[[padj_col]]))) %>%
  filter(!is.na(symbol) & symbol != "") %>%
  distinct(symbol, .keep_all = TRUE) %>%
  mutate(rna_sig = !is.na(rna_padj) & rna_padj < RNA_PADJ & abs(rna_log2FC) >= RNA_LFC,
         rna_dir = case_when(
           rna_sig & rna_log2FC >=  RNA_LFC ~ "RNA_UP",
           rna_sig & rna_log2FC <= -RNA_LFC ~ "RNA_DOWN",
           TRUE ~ "RNA_NS"
         ))

# Peaks
peaks <- read.csv(peak_csv, stringsAsFactors = FALSE, check.names = FALSE) %>%
  transmute(
    peak_id = peak_id,
    peak_log2FC = as.numeric(log2FoldChange),
    peak_padj   = suppressWarnings(as.numeric(padj)),
    peak_sig = !is.na(peak_padj) & peak_padj < PEAK_PADJ & abs(peak_log2FC) >= PEAK_LFC,
    peak_dir = case_when(
      peak_sig & peak_log2FC >=  PEAK_LFC ~ "GAIN",
      peak_sig & peak_log2FC <= -PEAK_LFC ~ "LOSS",
      TRUE ~ "NS"
    )
  )

# Peak->TSS annotation for ALL peaks
a <- read.delim(all_annot, stringsAsFactors = FALSE, check.names = FALSE) %>%
  transmute(
    peak_id = peak_id,
    symbol = gene,
    dist_to_tss = as.numeric(dist_to_tss),
    is_promoter_2kb = (is_promoter_2kb == TRUE | is_promoter_2kb == "TRUE")
  ) %>%
  filter(!is.na(symbol) & symbol != "")

# Join and summarize promoter peaks per gene (UNBIASED)
# Metric choices:
#  - promoter_mean_log2FC: mean across promoter peaks (robust global shift)
#  - promoter_maxabs_log2FC: peak with max |LFC| (captures strongest regulatory point)
ap <- a %>%
  inner_join(peaks, by = "peak_id")

gene_prom <- ap %>%
  filter(is_promoter_2kb) %>%
  group_by(symbol) %>%
  summarize(
    n_promoter_peaks = n(),
    promoter_mean_log2FC = mean(peak_log2FC, na.rm = TRUE),
    promoter_median_log2FC = median(peak_log2FC, na.rm = TRUE),
    promoter_maxabs_log2FC = {
      v <- peak_log2FC
      v[which.max(abs(v))]
    },
    promoter_maxabs_peak_id = peak_id[which.max(abs(peak_log2FC))],
    any_promoter_sig_gain = any(peak_dir=="GAIN"),
    any_promoter_sig_loss = any(peak_dir=="LOSS"),
    .groups = "drop"
  )

# Integrate
int_tbl <- rna2 %>%
  full_join(gene_prom, by = "symbol") %>%
  mutate(
    # use mean log2FC for x-axis by default
    prom_metric = promoter_maxabs_log2FC,
    prom_dir = case_when(
      !is.na(prom_metric) & prom_metric >=  0 ~ "AC_NET_GAIN",
      !is.na(prom_metric) & prom_metric <   0 ~ "AC_NET_LOSS",
      TRUE ~ "AC_NA"
    ),
    quadrant = case_when(
      rna_dir=="RNA_UP"   & prom_dir=="AC_NET_GAIN" ~ "UP_with_NET_AC_GAIN",
      rna_dir=="RNA_DOWN" & prom_dir=="AC_NET_LOSS" ~ "DOWN_with_NET_AC_LOSS",
      rna_dir=="RNA_UP"   & prom_dir=="AC_NET_LOSS" ~ "UP_with_NET_AC_LOSS",
      rna_dir=="RNA_DOWN" & prom_dir=="AC_NET_GAIN" ~ "DOWN_with_NET_AC_GAIN",
      TRUE ~ "OTHER/NS"
    )
  )

write.csv(int_tbl, file.path(out_dir, "MCF7_RNA_H3K27ac_unbiased_promoter_integration.csv"),
          row.names = FALSE, quote = FALSE)

sum_tbl <- int_tbl %>% count(quadrant, sort=TRUE)
write.csv(sum_tbl, file.path(out_dir, "quadrant_counts.csv"), row.names=FALSE, quote=FALSE)

# Scatter (mean promoter metric)
plot_df <- int_tbl %>% filter(!is.na(prom_metric) & !is.na(rna_log2FC))

p <- ggplot(plot_df, aes(prom_metric, rna_log2FC, color = quadrant)) +
  geom_hline(yintercept=0, linewidth=0.35, alpha=0.7) +
  geom_vline(xintercept=0, linewidth=0.35, alpha=0.7) +
  geom_point(size=1.0, alpha=0.65) +
  theme_classic(base_size=12) +
  labs(x="Promoter H3K27ac (mean peak log2FC, Tegto vs Veh)",
       y="RNA (log2FC, Tegto vs Veh)")

ggsave(file.path(out_dir, "Quadrant_unbiased_RNA_vs_PromoterMeanH3K27ac.png"),
       p, width=6.8, height=5.6, dpi=300)

message("[INFO] Wrote: ", out_dir)
print(sum_tbl)
