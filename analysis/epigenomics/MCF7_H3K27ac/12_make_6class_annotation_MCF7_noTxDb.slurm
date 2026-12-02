#!/bin/bash
#SBATCH -J MCF7_6class_noTxDb
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -o logs/MCF7_6class_noTxDb.%j.out
#SBATCH -e logs/MCF7_6class_noTxDb.%j.err

set -eo pipefail

mkdir -p logs downstream

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate chipanno_env
set -u

export R_LIBS_USER=""
export R_LIBS=""
export R_PROFILE_USER=""
export R_ENVIRON_USER=""

cat > 12_make_6class_annotation_MCF7_noTxDb.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(dplyr)
  library(readr)
})

cat("R .libPaths():\n")
print(.libPaths())

gain_bed <- "downstream/H3K27ac_GAIN_in_Tegto_padj0.05_lfc1.bed"
loss_bed <- "downstream/H3K27ac_LOSS_in_Tegto_padj0.05_lfc1.bed"
gtf_file <- path.expand("~/sicinskilab/reference_data/gencode.v32.chr_patch_hapl_scaff.annotation.gtf")

out_tsv <- "downstream/MCF7_GAIN_LOSS_peak_annotations_6class.tsv"

PROMOTER_BP <- 2000
PROMOTER_PROX_BP <- 5000

read_bed3 <- function(file, direction_label) {
  df <- read.delim(file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  stopifnot(ncol(df) >= 3)
  colnames(df)[1:3] <- c("chr", "start", "end")
  gr <- GRanges(
    seqnames = df$chr,
    ranges = IRanges(start = df$start + 1, end = df$end)
  )
  mcols(gr)$peak_id <- paste0(direction_label, "_peak_", seq_along(gr))
  mcols(gr)$direction <- direction_label
  gr
}

safe_keep_seqlevels <- function(gr, keep_chr) {
  keep_chr2 <- intersect(as.character(seqlevels(gr)), keep_chr)
  GenomeInfoDb::keepSeqlevels(gr, keep_chr2, pruning.mode = "coarse")
}

reduce_gr_safe <- function(gr) {
  if (length(gr) == 0) return(GRanges())
  reduce(gr, ignore.strand = TRUE)
}

any_overlap <- function(query, subject, ignore.strand = TRUE) {
  if (length(subject) == 0 || length(query) == 0) return(rep(FALSE, length(query)))
  GenomicRanges::countOverlaps(query, subject, ignore.strand = ignore.strand) > 0
}

gain_gr <- read_bed3(gain_bed, "GAIN")
loss_gr <- read_bed3(loss_bed, "LOSS")
peak_gr <- c(gain_gr, loss_gr)

cat("GAIN peaks:", length(gain_gr), "\n")
cat("LOSS peaks:", length(loss_gr), "\n")
cat("TOTAL peaks:", length(peak_gr), "\n")

gtf <- rtracklayer::import(gtf_file)
keep_chr <- unique(as.character(seqnames(peak_gr)))
gtf <- safe_keep_seqlevels(gtf, keep_chr)
peak_gr <- safe_keep_seqlevels(peak_gr, keep_chr)

cat("Imported GTF ranges:", length(gtf), "\n")

gtf_type <- if ("type" %in% names(mcols(gtf))) "type" else "feature"
tx <- gtf[mcols(gtf)[[gtf_type]] %in% c("transcript", "mRNA")]
ex <- gtf[mcols(gtf)[[gtf_type]] == "exon"]

if (length(tx) == 0) stop("No transcript features found in GTF.")
if (length(ex) == 0) stop("No exon features found in GTF.")

tx_id_col <- intersect(c("transcript_id", "tx_id", "ID"), names(mcols(tx)))[1]
ex_tx_id_col <- intersect(c("transcript_id", "tx_id", "Parent"), names(mcols(ex)))[1]

if (is.na(tx_id_col) || is.na(ex_tx_id_col)) {
  stop("Could not find transcript_id columns in GTF metadata.")
}

tx_ids <- as.character(mcols(tx)[[tx_id_col]])
ex_tx_ids <- as.character(mcols(ex)[[ex_tx_id_col]])

# TSS and promoters
tss_start <- ifelse(as.character(strand(tx)) == "-",
                    end(tx),
                    start(tx))

prom_start <- pmax(1, tss_start - PROMOTER_BP)
prom_end   <- tss_start + PROMOTER_BP

prom_gr <- GRanges(
  seqnames = seqnames(tx),
  ranges = IRanges(prom_start, prom_end),
  strand = strand(tx)
)
prom_gr <- reduce_gr_safe(prom_gr)

# Gene body approximated by transcript spans
gene_body_gr <- reduce_gr_safe(tx)

# All exons
all_exons_gr <- reduce_gr_safe(ex)

# Introns and first introns from exon structure
split_ex_idx <- split(seq_along(ex), ex_tx_ids)
tx_idx_by_id <- split(seq_along(tx), tx_ids)

first_introns <- GRanges()
all_introns <- GRanges()

for (tid in intersect(names(split_ex_idx), names(tx_idx_by_id))) {
  ex_sub <- ex[split_ex_idx[[tid]]]
  tx_sub <- tx[tx_idx_by_id[[tid]][1]]

  if (length(ex_sub) < 2) next

  if (as.character(strand(tx_sub)) == "-") {
    ex_sub <- ex_sub[order(start(ex_sub), decreasing = TRUE)]
  } else {
    ex_sub <- ex_sub[order(start(ex_sub))]
  }

  intr_starts <- end(ex_sub[-length(ex_sub)]) + 1
  intr_ends   <- start(ex_sub[-1]) - 1
  keep <- intr_starts <= intr_ends
  if (!any(keep)) next

  intr <- GRanges(
    seqnames = seqnames(tx_sub),
    ranges = IRanges(intr_starts[keep], intr_ends[keep]),
    strand = strand(tx_sub)
  )

  all_introns <- c(all_introns, intr)
  first_introns <- c(first_introns, intr[1])
}

all_introns <- reduce_gr_safe(all_introns)
first_introns <- reduce_gr_safe(first_introns)

# nearest transcript TSS distance
tss_gr <- GRanges(
  seqnames = seqnames(tx),
  ranges = IRanges(tss_start, tss_start),
  strand = strand(tx)
)

nearest_hits <- distanceToNearest(peak_gr, tss_gr, ignore.strand = FALSE)
dist_to_tss <- rep(NA_real_, length(peak_gr))
dist_to_tss[S4Vectors::queryHits(nearest_hits)] <- S4Vectors::mcols(nearest_hits)$distance

# Overlap flags
ov_prom   <- any_overlap(peak_gr, prom_gr, ignore.strand = TRUE)
ov_gene   <- any_overlap(peak_gr, gene_body_gr, ignore.strand = TRUE)
ov_exon   <- any_overlap(peak_gr, all_exons_gr, ignore.strand = TRUE)
ov_firsti <- any_overlap(peak_gr, first_introns, ignore.strand = TRUE)
ov_intron <- any_overlap(peak_gr, all_introns, ignore.strand = TRUE)

# Deep intron = intron but not first intron
ov_deepi <- ov_intron & !ov_firsti

annot_class <- rep("Distal", length(peak_gr))

# priority: Distal < Deep_intron < Other_exon < First_intron < Promoter_proximal_intragenic < Promoter
annot_class[ov_deepi] <- "Deep_intron"
annot_class[ov_exon] <- "Other_exon"
annot_class[ov_firsti] <- "First_intron"

promprox_flag <- ov_gene & !ov_prom & !is.na(dist_to_tss) &
  dist_to_tss > PROMOTER_BP & dist_to_tss <= PROMOTER_PROX_BP
annot_class[promprox_flag] <- "Promoter_proximal_intragenic"
annot_class[ov_prom] <- "Promoter"

annot_class <- factor(
  annot_class,
  levels = c(
    "Distal",
    "First_intron",
    "Deep_intron",
    "Other_exon",
    "Promoter_proximal_intragenic",
    "Promoter"
  )
)

out_df <- tibble::tibble(
  peak_id = mcols(peak_gr)$peak_id,
  direction = factor(mcols(peak_gr)$direction, levels = c("GAIN","LOSS")),
  chr = as.character(seqnames(peak_gr)),
  start = start(peak_gr) - 1,
  end = end(peak_gr),
  dist_to_nearest_tx_tss = dist_to_tss,
  annot_class = annot_class
)

readr::write_tsv(out_df, out_tsv)
cat("Wrote:", out_tsv, "\n")
print(dplyr::count(out_df, direction, annot_class))
RSCRIPT

Rscript 12_make_6class_annotation_MCF7_noTxDb.R
