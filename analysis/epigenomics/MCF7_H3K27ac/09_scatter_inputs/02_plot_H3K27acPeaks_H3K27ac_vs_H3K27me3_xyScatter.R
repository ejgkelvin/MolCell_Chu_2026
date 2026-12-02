#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

# =============================
# INPUT
# =============================
tab_file <- "09_scatter_inputs/MCF7_H3K27acPeaks_H3K27ac_vs_H3K27me3_multiBWSummary.tab"

AC_VEH_COLS <- c("MCF7_Veh_H3K27ac_1", "MCF7_Veh_H3K27ac_2", "MCF7_Veh_H3K27ac_3")
AC_TEG_COLS <- c("MCF7_Tegto_H3K27ac_1", "MCF7_Tegto_H3K27ac_2", "MCF7_Tegto_H3K27ac_3")

ME3_VEH_COLS <- c("MCF7_Veh_H3K27me3_1", "MCF7_Veh_H3K27me3_2")
ME3_TEG_COLS <- c("MCF7_Tegto_H3K27me3_1", "MCF7_Tegto_H3K27me3_2")

OUT_PDF <- "09_scatter_inputs/MCF7_H3K27acPeaks_H3K27ac_vs_H3K27me3_xyScatter.pdf"
OUT_PNG <- "09_scatter_inputs/MCF7_H3K27acPeaks_H3K27ac_vs_H3K27me3_xyScatter.png"
OUT_TSV <- "09_scatter_inputs/MCF7_H3K27acPeaks_H3K27ac_vs_H3K27me3_xyScatter_table.tsv"

PSEUDOCOUNT <- 0.1

# =============================
# READ TABLE
# =============================
tab <- read.table(
  tab_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  comment.char = "",
  check.names = FALSE,
  sep = ""
)

cn <- colnames(tab)
cn <- sub("^#", "", cn)
cn <- gsub("[`'\"]", "", cn)
cn <- trimws(cn)
colnames(tab) <- cn

cat("Parsed columns:\n")
print(colnames(tab))

need_cols <- c("chr", "start", "end",
               AC_VEH_COLS, AC_TEG_COLS,
               ME3_VEH_COLS, ME3_TEG_COLS)

missing_cols <- setdiff(need_cols, colnames(tab))
if (length(missing_cols) > 0) {
  stop("Missing columns:\n", paste(missing_cols, collapse = "\n"))
}

# =============================
# COMPUTE MEANS AND LOG2FC
# =============================
dat <- tab %>%
  mutate(
    H3K27ac_Veh_mean    = rowMeans(across(all_of(AC_VEH_COLS)), na.rm = TRUE),
    H3K27ac_Tegto_mean  = rowMeans(across(all_of(AC_TEG_COLS)), na.rm = TRUE),
    H3K27me3_Veh_mean   = rowMeans(across(all_of(ME3_VEH_COLS)), na.rm = TRUE),
    H3K27me3_Tegto_mean = rowMeans(across(all_of(ME3_TEG_COLS)), na.rm = TRUE),

    H3K27ac_log2FC  = log2(H3K27ac_Tegto_mean  + PSEUDOCOUNT) - log2(H3K27ac_Veh_mean  + PSEUDOCOUNT),
    H3K27me3_log2FC = log2(H3K27me3_Tegto_mean + PSEUDOCOUNT) - log2(H3K27me3_Veh_mean + PSEUDOCOUNT)
  ) %>%
  mutate(
    quadrant = case_when(
      H3K27ac_log2FC > 0 & H3K27me3_log2FC < 0 ~ "ac_up_me3_down",
      H3K27ac_log2FC < 0 & H3K27me3_log2FC > 0 ~ "ac_down_me3_up",
      TRUE ~ "other"
    )
  )

write.table(dat, OUT_TSV, sep = "\t", quote = FALSE, row.names = FALSE)

# =============================
# CORRELATION
# =============================
pearson_test  <- cor.test(dat$H3K27ac_log2FC, dat$H3K27me3_log2FC, method = "pearson")
spearman_test <- cor.test(dat$H3K27ac_log2FC, dat$H3K27me3_log2FC, method = "spearman")

pearson_r  <- unname(pearson_test$estimate)
spearman_r <- unname(spearman_test$estimate)

cat(sprintf("Pearson r    = %.4f, p = %.3g\n", pearson_r, pearson_test$p.value))
cat(sprintf("Spearman rho = %.4f, p = %.3g\n", spearman_r, spearman_test$p.value))

quad_tab  <- table(dat$quadrant)
quad_prop <- prop.table(quad_tab)

cat("\nQuadrant counts:\n")
print(quad_tab)
cat("\nQuadrant fractions:\n")
print(round(quad_prop, 4))

# =============================
# AXIS LIMITS
# =============================
xmax <- quantile(abs(dat$H3K27ac_log2FC), 0.995, na.rm = TRUE)
ymax <- quantile(abs(dat$H3K27me3_log2FC), 0.995, na.rm = TRUE)

xlim_use <- c(-xmax, xmax)
ylim_use <- c(-ymax, ymax)

# =============================
# PLOT
# =============================
p <- ggplot(dat, aes(x = H3K27ac_log2FC, y = H3K27me3_log2FC)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_point(aes(color = quadrant), size = 0.70, alpha = 0.55) +
  scale_color_manual(
    values = c(
      ac_up_me3_down = "red",
      ac_down_me3_up = "blue",
      other = "grey75"
    )
  ) +
  annotate(
    "text",
    x = xlim_use[2] * 0.97,
    y = ylim_use[2] * 0.97,
    hjust = 1, vjust = 1,
    size = 5,
    label = paste0(
      "Pearson r = ", sprintf("%.3f", pearson_r), "\n",
      "P = ", format(pearson_test$p.value, scientific = TRUE, digits = 2)
    )
  ) +
  coord_cartesian(xlim = xlim_use, ylim = ylim_use) +
  labs(
    x = "H3K27ac log2FC (Tegto vs Veh)",
    y = "H3K27me3 log2FC (Tegto vs Veh)"
  ) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    axis.text  = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black")
  )

ggsave(OUT_PDF, p, width = 5.2, height = 5.2, useDingbats = FALSE)
ggsave(OUT_PNG, p, width = 5.2, height = 5.2, dpi = 600)

cat("\nSaved files:\n")
cat(OUT_TSV, "\n")
cat(OUT_PDF, "\n")
cat(OUT_PNG, "\n")
