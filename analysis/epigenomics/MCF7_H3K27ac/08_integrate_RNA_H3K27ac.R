suppressPackageStartupMessages({
  library(tidyverse)
})

# -----------------------------
# Inputs
# -----------------------------
rna_csv   <- "DEG_MCF7_Tegto_vs_Veh.csv"

peak_csv  <- "deseq2/H3K27ac_Tegto_vs_Veh_DESeq2_peaks.csv"

gain_annot <- "downstream/annotation_bedtools/GAIN_in_Tegto.closestTSS.annot.tsv"
loss_annot <- "downstream/annotation_bedtools/LOSS_in_Tegto.closestTSS.annot.tsv"

# -----------------------------
# Output
# -----------------------------
out_dir <- "downstream/RNA_integration"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# thresholds (you can change later)
RNA_PADJ <- 0.05
RNA_LFC  <- 1.0
PEAK_PADJ <- 0.05
PEAK_LFC  <- 1.0

# -----------------------------
# Helpers
# -----------------------------
pick_col <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(NA_character_)
  hit[[1]]
}

# -----------------------------
# Load RNA DE table
# -----------------------------
rna <- read.csv(rna_csv, stringsAsFactors = FALSE, check.names = FALSE)

sym_col  <- pick_col(rna, c("symbol","SYMBOL","gene_symbol","Gene","gene","gene_name","GeneName","external_gene_name"))
lfc_col  <- pick_col(rna, c("log2FoldChange","log2FC","logFC","LFC"))
padj_col <- pick_col(rna, c("padj","qvalue","FDR","adj.P.Val"))

if (is.na(sym_col) || is.na(lfc_col) || is.na(padj_col)) {
  stop("[ERROR] RNA table must contain gene symbol + log2FoldChange + padj.\n",
       "Found columns: ", paste(colnames(rna), collapse=", "), "\n",
       "Tried symbol candidates: symbol/SYMBOL/gene/gene_name/external_gene_name\n",
       "Tried lfc candidates: log2FoldChange/log2FC/logFC/LFC\n",
       "Tried padj candidates: padj/qvalue/FDR/adj.P.Val")
}

rna2 <- rna %>%
  transmute(
    symbol = as.character(.data[[sym_col]]),
    rna_log2FC = as.numeric(.data[[lfc_col]]),
    rna_padj   = suppressWarnings(as.numeric(.data[[padj_col]]))
  ) %>%
  filter(!is.na(symbol) & symbol != "") %>%
  distinct(symbol, .keep_all = TRUE) %>%
  mutate(
    rna_sig = !is.na(rna_padj) & rna_padj < RNA_PADJ & abs(rna_log2FC) >= RNA_LFC,
    rna_dir = case_when(
      rna_sig & rna_log2FC >=  RNA_LFC ~ "RNA_UP",
      rna_sig & rna_log2FC <= -RNA_LFC ~ "RNA_DOWN",
      TRUE ~ "RNA_NS"
    )
  )

# -----------------------------
# Load peak DE table (DESeq2 peaks)
# -----------------------------
peaks <- read.csv(peak_csv, stringsAsFactors = FALSE, check.names = FALSE)

stopifnot(all(c("peak_id","log2FoldChange","padj") %in% colnames(peaks)))

peaks2 <- peaks %>%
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

# -----------------------------
# Load peak->TSS annotation tables (from bedtools)
# -----------------------------
read_annot <- function(path, set_label) {
  df <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  # Expected columns: peak_id, gene, dist_to_tss, is_promoter_2kb, etc.
  need <- c("peak_id","gene","dist_to_tss","is_promoter_2kb")
  miss <- setdiff(need, colnames(df))
  if (length(miss) > 0) stop("[ERROR] Missing columns in ", path, ": ", paste(miss, collapse=", "))
  df %>%
    transmute(
      set = set_label,
      peak_id = peak_id,
      symbol = gene,
      dist_to_tss = as.numeric(dist_to_tss),
      is_promoter_2kb = (is_promoter_2kb == TRUE | is_promoter_2kb == "TRUE")
    )
}

gain_a <- read_annot(gain_annot, "GAIN_in_Tegto")
loss_a <- read_annot(loss_annot, "LOSS_in_Tegto")

anno <- bind_rows(gain_a, loss_a) %>%
  filter(!is.na(symbol) & symbol != "")

# join peak DE stats onto annotated peaks
anno2 <- anno %>%
  left_join(peaks2, by = "peak_id")

# -----------------------------
# Gene-level promoter summary
#   - flags: any promoter GAIN/LOSS peak
#   - promoter_peak_log2FC: choose most extreme (largest |LFC|) among promoter peaks for that gene
# -----------------------------
gene_prom <- anno2 %>%
  filter(is_promoter_2kb) %>%
  group_by(symbol) %>%
  summarize(
    any_promoter_gain = any(set == "GAIN_in_Tegto", na.rm = TRUE),
    any_promoter_loss = any(set == "LOSS_in_Tegto", na.rm = TRUE),
    # most extreme promoter peak log2FC among the annotated (significant-by-definition) sets
    promoter_peak_log2FC = {
      v <- peak_log2FC
      if (all(is.na(v))) NA_real_ else v[which.max(abs(v))]
    },
    promoter_peak_padj = {
      # p-value of that chosen peak (same index as above)
      v <- peak_log2FC
      if (all(is.na(v))) NA_real_ else peak_padj[which.max(abs(v))]
    },
    promoter_peak_id = {
      v <- peak_log2FC
      if (all(is.na(v))) NA_character_ else peak_id[which.max(abs(v))]
    },
    .groups = "drop"
  ) %>%
  mutate(
    prom_sig = !is.na(promoter_peak_padj) & promoter_peak_padj < PEAK_PADJ & abs(promoter_peak_log2FC) >= PEAK_LFC,
    prom_dir = case_when(
      prom_sig & promoter_peak_log2FC >=  PEAK_LFC ~ "AC_GAIN",
      prom_sig & promoter_peak_log2FC <= -PEAK_LFC ~ "AC_LOSS",
      TRUE ~ "AC_NS"
    )
  )

# -----------------------------
# Merge RNA + promoter-acetylation summary
# -----------------------------
int_tbl <- rna2 %>%
  full_join(gene_prom, by = "symbol") %>%
  mutate(
    rna_dir  = replace_na(rna_dir, "RNA_NS"),
    prom_dir = replace_na(prom_dir, "AC_NS"),
    quadrant = case_when(
      rna_dir == "RNA_UP"   & prom_dir == "AC_GAIN" ~ "UP_with_AC_GAIN",
      rna_dir == "RNA_DOWN" & prom_dir == "AC_LOSS" ~ "DOWN_with_AC_LOSS",
      rna_dir == "RNA_UP"   & prom_dir == "AC_LOSS" ~ "UP_with_AC_LOSS",
      rna_dir == "RNA_DOWN" & prom_dir == "AC_GAIN" ~ "DOWN_with_AC_GAIN",
      TRUE ~ "OTHER/NS"
    )
  )

write.csv(int_tbl, file.path(out_dir, "MCF7_RNA_H3K27ac_promoter_integration.csv"),
          row.names = FALSE, quote = FALSE)

# Export gene sets
write.table(int_tbl %>% filter(quadrant=="UP_with_AC_GAIN") %>% pull(symbol) %>% sort() %>% unique(),
            file.path(out_dir, "genes_UP_with_AC_GAIN.txt"),
            quote=FALSE, row.names=FALSE, col.names=FALSE)

write.table(int_tbl %>% filter(quadrant=="DOWN_with_AC_LOSS") %>% pull(symbol) %>% sort() %>% unique(),
            file.path(out_dir, "genes_DOWN_with_AC_LOSS.txt"),
            quote=FALSE, row.names=FALSE, col.names=FALSE)

write.table(int_tbl %>% filter(quadrant=="UP_with_AC_LOSS") %>% pull(symbol) %>% sort() %>% unique(),
            file.path(out_dir, "genes_UP_with_AC_LOSS.txt"),
            quote=FALSE, row.names=FALSE, col.names=FALSE)

write.table(int_tbl %>% filter(quadrant=="DOWN_with_AC_GAIN") %>% pull(symbol) %>% sort() %>% unique(),
            file.path(out_dir, "genes_DOWN_with_AC_GAIN.txt"),
            quote=FALSE, row.names=FALSE, col.names=FALSE)

# Summary counts
sum_tbl <- int_tbl %>%
  count(quadrant, sort = TRUE)
write.csv(sum_tbl, file.path(out_dir, "quadrant_counts.csv"), row.names=FALSE, quote=FALSE)

# -----------------------------
# Quadrant scatter
# x = promoter H3K27ac log2FC (chosen extreme promoter peak)
# y = RNA log2FC
# -----------------------------
plot_df <- int_tbl %>%
  filter(!is.na(promoter_peak_log2FC) & !is.na(rna_log2FC))

p <- ggplot(plot_df, aes(x = promoter_peak_log2FC, y = rna_log2FC)) +
  geom_hline(yintercept = 0, linewidth = 0.35, alpha = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.35, alpha = 0.7) +
  geom_point(aes(color = quadrant), size = 1.2, alpha = 0.75) +
  theme_classic(base_size = 12) +
  labs(
    x = "Promoter H3K27ac (peak log2FC, Tegto vs Veh)",
    y = "RNA (log2FC, Tegto vs Veh)",
    color = "Quadrant"
  )

# Optional labeling of top genes (if ggrepel installed)
if (requireNamespace("ggrepel", quietly = TRUE)) {
  top_lab <- plot_df %>%
    filter(quadrant %in% c("UP_with_AC_GAIN","DOWN_with_AC_LOSS")) %>%
    mutate(score = abs(rna_log2FC) + abs(promoter_peak_log2FC)) %>%
    arrange(desc(score)) %>%
    slice_head(n = 20)

  p <- p + ggrepel::geom_text_repel(
    data = top_lab,
    aes(label = symbol),
    size = 3.0,
    max.overlaps = 50,
    box.padding = 0.25,
    point.padding = 0.15
  )
}

ggsave(file.path(out_dir, "Quadrant_RNA_vs_PromoterH3K27ac.png"),
       p, width = 6.8, height = 5.6, dpi = 300)

message("[INFO] Wrote integration outputs to: ", out_dir)
print(sum_tbl)
