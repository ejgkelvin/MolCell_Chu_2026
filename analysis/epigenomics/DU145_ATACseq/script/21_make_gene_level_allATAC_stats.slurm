#!/bin/bash
#SBATCH -J DU145_ATAC_allGene
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 2
#SBATCH --mem=24G
#SBATCH -t 0-06:00
#SBATCH -o 09_logs/DU145_ATAC_allGene.%j.out
#SBATCH -e 09_logs/DU145_ATAC_allGene.%j.err

set -euo pipefail

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate rplot_env
set -u

cd "${SLURM_SUBMIT_DIR}"

mkdir -p 17_gene_level_allATAC

cat > script/21_make_gene_level_allATAC_stats.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

infile   <- "11_signal_defined_from_mBW/DU145_ATAC_unionPeaks_signal_defined_stats.tsv"
gtf_file <- "/n/data2/dfci/cancerbio/sicinski/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf"
out_tsv  <- "17_gene_level_allATAC/DU145_gene_level_allATAC_assigned_stats.tsv"

if (!file.exists(infile))   stop("Missing input: ", infile)
if (!file.exists(gtf_file)) stop("Missing GTF: ", gtf_file)

# ----------------------------
# read ATAC peak-level table
# ----------------------------
dt <- fread(infile)

needed <- c("chr","start","end","DMSO1","DMSO2","DMSO3","Tegto1","Tegto2","Tegto3")
miss <- setdiff(needed, colnames(dt))
if (length(miss) > 0) stop("Missing columns: ", paste(miss, collapse = ", "))

peak_dt <- dt[, .(
  peak_id = paste0("peak_", seq_len(.N)),
  chr,
  start = as.integer(start),
  end   = as.integer(end),
  center = as.integer(floor((start + end) / 2)),
  DMSO1 = as.numeric(DMSO1),
  DMSO2 = as.numeric(DMSO2),
  DMSO3 = as.numeric(DMSO3),
  Tegto1 = as.numeric(Tegto1),
  Tegto2 = as.numeric(Tegto2),
  Tegto3 = as.numeric(Tegto3)
)]

# ----------------------------
# read GTF gene entries
# ----------------------------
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

genes_dt <- gene_gtf[, .(
  chr,
  gene_start = as.integer(start1 - 1L),
  gene_end   = as.integer(end1),
  prom_start = as.integer(prom_start),
  prom_end   = as.integer(prom_end),
  tss        = as.integer(tss),
  gene_id,
  symbol = fifelse(is.na(gene_name) | gene_name == "", gene_id, gene_name)
)]

genes_dt <- genes_dt[!is.na(gene_id) & gene_id != ""]

# ----------------------------
# 1) promoter assignment
# ----------------------------
peak_prom <- copy(peak_dt)
setkey(peak_prom, chr, start, end)

prom_dt <- genes_dt[, .(chr, prom_start, prom_end, gene_id, symbol, tss)]
setkey(prom_dt, chr, prom_start, prom_end)

ov_prom <- foverlaps(
  peak_prom, prom_dt,
  by.x = c("chr","start","end"),
  by.y = c("chr","prom_start","prom_end"),
  type = "any",
  nomatch = 0L
)[, .(peak_id, gene_id, symbol, assign_class = "Promoter")]

# ----------------------------
# 2) intragenic assignment (host gene), excluding already promoter-assigned peaks
# ----------------------------
prom_peak_ids <- unique(ov_prom$peak_id)
peak_nonprom <- peak_dt[!peak_id %in% prom_peak_ids]

gene_body_dt <- genes_dt[, .(chr, gene_start, gene_end, gene_id, symbol, tss)]
setkey(gene_body_dt, chr, gene_start, gene_end)
setkey(peak_nonprom, chr, start, end)

ov_body <- foverlaps(
  peak_nonprom, gene_body_dt,
  by.x = c("chr","start","end"),
  by.y = c("chr","gene_start","gene_end"),
  type = "any",
  nomatch = 0L
)[, .(peak_id, gene_id, symbol, assign_class = "Intragenic")]

body_peak_ids <- unique(ov_body$peak_id)

# ----------------------------
# 3) distal assignment: nearest TSS for remaining peaks
# ----------------------------
peak_distal <- peak_dt[!peak_id %in% c(prom_peak_ids, body_peak_ids)]

# nearest gene by peak center to gene TSS, same chromosome
dist_list <- vector("list", length = 0)

if (nrow(peak_distal) > 0) {
  genes_split <- split(genes_dt, by = "chr", keep.by = FALSE)
  peaks_split <- split(peak_distal, by = "chr", keep.by = FALSE)

  for (chr_now in intersect(names(peaks_split), names(genes_split))) {
    psub <- peaks_split[[chr_now]]
    gsub <- genes_split[[chr_now]]

    if (nrow(psub) == 0 || nrow(gsub) == 0) next

    # nearest TSS by absolute distance
    idx <- sapply(psub$center, function(cc) {
      which.min(abs(gsub$tss - cc))
    })

    dist_list[[chr_now]] <- data.table(
      peak_id = psub$peak_id,
      gene_id = gsub$gene_id[idx],
      symbol  = gsub$symbol[idx],
      assign_class = "Distal"
    )
  }
}

ov_dist <- if (length(dist_list) > 0) rbindlist(dist_list) else data.table(
  peak_id = character(), gene_id = character(), symbol = character(), assign_class = character()
)

# ----------------------------
# combine assignments
# ----------------------------
assign_dt <- rbindlist(list(ov_prom, ov_body, ov_dist), use.names = TRUE)

if (nrow(assign_dt) == 0) stop("No gene assignments produced.")

# join signals back
assign_sig <- merge(assign_dt, peak_dt, by = "peak_id", all.x = TRUE)

# ----------------------------
# gene-level collapse: average all assigned peaks within each replicate
# ----------------------------
gene_tbl <- assign_sig %>%
  group_by(gene_id, symbol) %>%
  summarise(
    n_assigned_peaks = n(),
    n_promoter_peaks = sum(assign_class == "Promoter"),
    n_intragenic_peaks = sum(assign_class == "Intragenic"),
    n_distal_peaks = sum(assign_class == "Distal"),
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

Rscript script/21_make_gene_level_allATAC_stats.R
