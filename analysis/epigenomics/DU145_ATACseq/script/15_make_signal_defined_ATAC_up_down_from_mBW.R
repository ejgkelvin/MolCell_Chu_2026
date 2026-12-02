suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

infile <- "08_multiBW_peaks/DU145_ATAC_unionPeaks_CPM.mBW.tab"
outdir <- "11_signal_defined_from_mBW"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

dt <- fread(infile)

cat("Original columns:\n")
print(colnames(dt))

# clean weird quoted/header-prefixed names from multiBigwigSummary
clean_names <- colnames(dt)
clean_names <- gsub("'", "", clean_names, fixed = TRUE)  # remove literal single quotes
clean_names <- sub("^#", "", clean_names)                # remove leading #
colnames(dt) <- clean_names

cat("Cleaned columns:\n")
print(colnames(dt))

# expected cleaned coord columns: chr, start, end
coord_cols <- colnames(dt)[1:3]

# map sample columns to user-facing names
sample_map <- c(
  "DU145_DMSO1" = "DMSO1",
  "DU145_DMSO2" = "DMSO2",
  "DU145_DMSO3" = "DMSO3",
  "DU145_PF1"   = "Tegto1",
  "DU145_PF2"   = "Tegto2",
  "DU145_PF3"   = "Tegto3"
)

for (nm in intersect(names(sample_map), colnames(dt))) {
  setnames(dt, nm, sample_map[[nm]])
}

cat("Renamed columns:\n")
print(colnames(dt))

needed <- c("chr", "start", "end", "DMSO1", "DMSO2", "DMSO3", "Tegto1", "Tegto2", "Tegto3")

missing_cols <- setdiff(needed, colnames(dt))
if (length(missing_cols) > 0) {
  stop("Missing expected columns: ", paste(missing_cols, collapse = ", "))
}

pc <- 1e-6

res <- dt %>%
  dplyr::transmute(
    chr    = as.character(chr),
    start  = as.integer(start),
    end    = as.integer(end),
    DMSO1  = as.numeric(DMSO1),
    DMSO2  = as.numeric(DMSO2),
    DMSO3  = as.numeric(DMSO3),
    Tegto1 = as.numeric(Tegto1),
    Tegto2 = as.numeric(Tegto2),
    Tegto3 = as.numeric(Tegto3)
  ) %>%
  rowwise() %>%
  mutate(
    Veh_mean   = mean(c(DMSO1, DMSO2, DMSO3), na.rm = TRUE),
    Tegto_mean = mean(c(Tegto1, Tegto2, Tegto3), na.rm = TRUE),
    delta      = Tegto_mean - Veh_mean,
    log2FC     = log2((Tegto_mean + pc) / (Veh_mean + pc)),
    pval       = tryCatch(
      t.test(
        log2(c(DMSO1, DMSO2, DMSO3) + pc),
        log2(c(Tegto1, Tegto2, Tegto3) + pc),
        var.equal = FALSE
      )$p.value,
      error = function(e) NA_real_
    )
  ) %>%
  ungroup() %>%
  mutate(
    group = case_when(
      !is.na(pval) & pval < 0.05 & delta > 0 ~ "UP",
      !is.na(pval) & pval < 0.05 & delta < 0 ~ "DOWN",
      TRUE ~ "NS"
    )
  )

fwrite(
  res,
  file.path(outdir, "DU145_ATAC_unionPeaks_signal_defined_stats.tsv"),
  sep = "\t"
)

up_bed <- res %>%
  filter(group == "UP") %>%
  transmute(chr, start, end)

down_bed <- res %>%
  filter(group == "DOWN") %>%
  transmute(chr, start, end)

fwrite(
  up_bed,
  file.path(outdir, "DU145_ATAC_Tegto_signal_defined_UP.bed"),
  sep = "\t",
  col.names = FALSE
)

fwrite(
  down_bed,
  file.path(outdir, "DU145_ATAC_Tegto_signal_defined_DOWN.bed"),
  sep = "\t",
  col.names = FALSE
)

cat("UP regions:", nrow(up_bed), "\n")
cat("DOWN regions:", nrow(down_bed), "\n")
