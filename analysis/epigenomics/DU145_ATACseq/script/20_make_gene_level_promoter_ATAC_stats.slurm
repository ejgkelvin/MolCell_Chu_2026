#!/bin/bash
#SBATCH -J DU145_ATAC_geneVolc
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=24G
#SBATCH -t 0-06:00
#SBATCH -o 09_logs/DU145_ATAC_geneVolc.%j.out
#SBATCH -e 09_logs/DU145_ATAC_geneVolc.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate rplot_env
set -u

cd "${SLURM_SUBMIT_DIR}"

mkdir -p 15_gene_level_volcano

cat > script/20_make_gene_level_promoter_ATAC_stats.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

infile   <- "11_signal_defined_from_mBW/DU145_ATAC_unionPeaks_signal_defined_stats.tsv"
gtf_file <- "/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
out_tsv  <- "15_gene_level_volcano/DU145_gene_level_promoter_ATAC_stats.tsv"

if (!file.exists(infile))   stop("Missing input: ", infile)
if (!file.exists(gtf_file)) stop("Missing GTF: ", gtf_file)

dt <- fread(infile)

needed <- c("chr","start","end","DMSO1","DMSO2","DMSO3","Tegto1","Tegto2","Tegto3")
miss <- setdiff(needed, colnames(dt))
if (length(miss) > 0) stop("Missing columns: ", paste(miss, collapse = ", "))

peak_dt <- dt[, .(
  chr,
  start = as.integer(start),
  end   = as.integer(end),
  DMSO1 = as.numeric(DMSO1),
  DMSO2 = as.numeric(DMSO2),
  DMSO3 = as.numeric(DMSO3),
  Tegto1 = as.numeric(Tegto1),
  Tegto2 = as.numeric(Tegto2),
  Tegto3 = as.numeric(Tegto3)
)]

gtf <- fread(
  cmd = paste("grep -v '^#' ", shQuote(gtf_file)),
  sep = "\t",
  header = FALSE,
  quote = "",
  fill = TRUE,
  data.table = TRUE,
  col.names = c("chr","source","feature","start1","end1","score","strand","frame","attr")
)

gene_gtf <- gtf[feature == "gene"]

extract_attr <- function(x, key) {
  m <- regexec(paste0(key, ' "([^"]+)"'), x)
  regmatches(x, m) |>
    sapply(function(y) if (length(y) >= 2) y[2] else NA_character_, USE.NAMES = FALSE)
}

gene_gtf[, gene_id := extract_attr(attr, "gene_id")]
gene_gtf[, gene_name := extract_attr(attr, "gene_name")]

gene_gtf[, tss := ifelse(strand == "+", start1, end1)]
gene_gtf[, prom_start := pmax(0L, as.integer(tss - 2000L))]
gene_gtf[, prom_end   := as.integer(tss + 2000L)]

prom_dt <- gene_gtf[, .(
  chr,
  prom_start,
  prom_end,
  gene_id,
  symbol = gene_name
)]

prom_dt <- prom_dt[!is.na(gene_id) & gene_id != ""]
prom_dt[, symbol := ifelse(is.na(symbol) | symbol == "", gene_id, symbol)]

setkey(peak_dt, chr, start, end)
setkey(prom_dt, chr, prom_start, prom_end)

ov <- foverlaps(
  peak_dt,
  prom_dt,
  by.x = c("chr","start","end"),
  by.y = c("chr","prom_start","prom_end"),
  type = "any",
  nomatch = 0L
)

if (nrow(ov) == 0) stop("No promoter-overlapping ATAC peaks found.")

gene_tbl <- ov %>%
  group_by(gene_id, symbol) %>%
  summarise(
    n_promoter_peaks = n(),
    DMSO1  = mean(DMSO1, na.rm = TRUE),
    DMSO2  = mean(DMSO2, na.rm = TRUE),
    DMSO3  = mean(DMSO3, na.rm = TRUE),
    Tegto1 = mean(Tegto1, na.rm = TRUE),
    Tegto2 = mean(Tegto2, na.rm = TRUE),
    Tegto3 = mean(Tegto3, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    Veh_mean   = mean(c(DMSO1, DMSO2, DMSO3), na.rm = TRUE),
    Tegto_mean = mean(c(Tegto1, Tegto2, Tegto3), na.rm = TRUE),
    delta      = Tegto_mean - Veh_mean,
    log2FC     = log2((Tegto_mean + 1e-6) / (Veh_mean + 1e-6)),
    pval       = tryCatch(
      t.test(
        c(DMSO1, DMSO2, DMSO3),
        c(Tegto1, Tegto2, Tegto3),
        var.equal = FALSE
      )$p.value,
      error = function(e) NA_real_
    )
  ) %>%
  ungroup() %>%
  mutate(
    padj   = p.adjust(pval, method = "BH"),
    Log10P = -log10(pval),
    Change = case_when(
      !is.na(pval) & pval < 0.05 & log2FC > 0 ~ "Up",
      !is.na(pval) & pval < 0.05 & log2FC < 0 ~ "Down",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(pval, desc(log2FC))

fwrite(as.data.table(gene_tbl), out_tsv, sep = "\t")

cat("Saved:", out_tsv, "\n")
cat("Genes:", nrow(gene_tbl), "\n")
cat("Up:", sum(gene_tbl$Change == "Up", na.rm = TRUE), "\n")
cat("Down:", sum(gene_tbl$Change == "Down", na.rm = TRUE), "\n")
RSCRIPT

Rscript script/20_make_gene_level_promoter_ATAC_stats.R
