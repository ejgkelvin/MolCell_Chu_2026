#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(clusterProfiler)
  library(msigdbr)
  library(org.Hs.eg.db)
  library(enrichplot)
})

infile <- "10_gene_level_volcano/DU145_gene_level_promoter_H3K27ac_stats.tsv"
outdir <- "11_H3K27ac_genelevel_enrichment"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Load gene-level promoter H3K27ac stats
# -----------------------------
df <- read_tsv(infile, show_col_types = FALSE) %>%
  mutate(
    gene_symbol = gene_name,
    gene_symbol = ifelse(is.na(gene_symbol) | gene_symbol == "", gene_id, gene_symbol),
    gene_id_clean = sub("\\..*$", "", gene_id),
    rank_score = log2FC * (-log10(pmax(pval, 1e-300)))
  )

# keep one row per gene symbol: prefer strongest absolute rank
df_u <- df %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  group_by(gene_symbol) %>%
  slice_max(order_by = abs(rank_score), n = 1, with_ties = FALSE) %>%
  ungroup()

# -----------------------------
# Up-gene list for ORA
# -----------------------------
up_genes <- df_u %>%
  filter(pval < 0.05, log2FC > 0) %>%
  pull(gene_symbol) %>%
  unique()

write_tsv(tibble(gene_symbol = up_genes),
          file.path(outdir, "DU145_H3K27ac_promoterUp_genes.tsv"))

# -----------------------------
# Ranked list for GSEA
# -----------------------------
rank_df <- df_u %>%
  arrange(desc(rank_score)) %>%
  select(gene_symbol, rank_score)

ranks <- rank_df$rank_score
names(ranks) <- rank_df$gene_symbol
ranks <- sort(ranks, decreasing = TRUE)

write_tsv(rank_df, file.path(outdir, "DU145_H3K27ac_promoter_ranked_genes.tsv"))

# -----------------------------
# MSigDB Hallmark
# -----------------------------
msig_h <- msigdbr(species = "Homo sapiens", category = "H") %>%
  select(gs_name, gene_symbol)

# -----------------------------
# ORA: Hallmark
# -----------------------------
ora_h <- enricher(
  gene = up_genes,
  TERM2GENE = msig_h,
  pAdjustMethod = "BH"
)

ora_h_tbl <- if (!is.null(ora_h) && nrow(as.data.frame(ora_h)) > 0) {
  as_tibble(as.data.frame(ora_h))
} else {
  tibble()
}
write_tsv(ora_h_tbl, file.path(outdir, "DU145_H3K27ac_promoterUp_ORA_Hallmark.tsv"))

# -----------------------------
# ORA: GO BP
# -----------------------------
ora_go <- enrichGO(
  gene = up_genes,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  readable = TRUE
)

ora_go_tbl <- if (!is.null(ora_go) && nrow(as.data.frame(ora_go)) > 0) {
  as_tibble(as.data.frame(ora_go))
} else {
  tibble()
}
write_tsv(ora_go_tbl, file.path(outdir, "DU145_H3K27ac_promoterUp_ORA_GO_BP.tsv"))

# -----------------------------
# GSEA: Hallmark
# -----------------------------
gsea_h <- GSEA(
  geneList = ranks,
  TERM2GENE = msig_h,
  pAdjustMethod = "BH",
  minGSSize = 10,
  maxGSSize = 500,
  eps = 0
)

gsea_h_tbl <- if (!is.null(gsea_h) && nrow(as.data.frame(gsea_h)) > 0) {
  as_tibble(as.data.frame(gsea_h))
} else {
  tibble()
}
write_tsv(gsea_h_tbl, file.path(outdir, "DU145_H3K27ac_promoter_GSEA_Hallmark.tsv"))

# -----------------------------
# Plots
# -----------------------------
# Hallmark GSEA dotplot
if (nrow(gsea_h_tbl) > 0) {
  gsea_plot_df <- gsea_h_tbl %>%
    arrange(p.adjust, desc(abs(NES))) %>%
    slice_head(n = 15) %>%
    mutate(Description = factor(Description, levels = rev(Description)))

  p1 <- ggplot(gsea_plot_df, aes(x = NES, y = Description, size = -log10(p.adjust))) +
    geom_point() +
    theme_classic(base_size = 12) +
    labs(
      x = "NES",
      y = NULL,
      title = "DU145 promoter H3K27ac gain — Hallmark GSEA"
    )

  ggsave(file.path(outdir, "DU145_H3K27ac_promoter_GSEA_Hallmark_dotplot.pdf"),
         p1, width = 7.2, height = 4.8, useDingbats = FALSE)
  ggsave(file.path(outdir, "DU145_H3K27ac_promoter_GSEA_Hallmark_dotplot.png"),
         p1, width = 7.2, height = 4.8, dpi = 600)
}

# GO BP ORA barplot
if (nrow(ora_go_tbl) > 0) {
  go_plot_df <- ora_go_tbl %>%
    arrange(p.adjust, desc(Count)) %>%
    slice_head(n = 15) %>%
    mutate(Description = factor(Description, levels = rev(Description)))

  p2 <- ggplot(go_plot_df, aes(x = Count, y = Description)) +
    geom_col() +
    theme_classic(base_size = 12) +
    labs(
      x = "Gene count",
      y = NULL,
      title = "DU145 promoter H3K27ac up genes — GO BP ORA"
    )

  ggsave(file.path(outdir, "DU145_H3K27ac_promoterUp_ORA_GO_BP_barplot.pdf"),
         p2, width = 8.0, height = 5.5, useDingbats = FALSE)
  ggsave(file.path(outdir, "DU145_H3K27ac_promoterUp_ORA_GO_BP_barplot.png"),
         p2, width = 8.0, height = 5.5, dpi = 600)
}

cat("Done.\n")
cat("Input:\n")
cat("  ", infile, "\n")
cat("Outputs in:\n")
cat("  ", outdir, "\n")
cat("Up genes:", length(up_genes), "\n")
