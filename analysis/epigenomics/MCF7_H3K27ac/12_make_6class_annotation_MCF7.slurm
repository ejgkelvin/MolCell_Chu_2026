#!/bin/bash
#SBATCH -J MCF7_6class_annot
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=24G
#SBATCH -t 08:00:00
#SBATCH -o logs/MCF7_6class_annot.%j.out
#SBATCH -e logs/MCF7_6class_annot.%j.err

set -eo pipefail

mkdir -p logs downstream

source /n/app/conda/miniforge3/24.11.3-0/etc/profile.d/conda.sh
set +u
conda activate chipanno_env
set -u

# prevent user R library from masking conda packages
export R_LIBS_USER=""
export R_LIBS=""
export R_PROFILE_USER=""
export R_ENVIRON_USER=""

cat > 12_make_6class_annotation_MCF7.R <<'RSCRIPT'
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicFeatures)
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

reduce_unlisted <- function(grl) {
  reduce(unlist(grl, use.names = FALSE), ignore.strand = TRUE)
}

safe_keep_seqlevels <- function(gr, keep_chr) {
  keep_chr2 <- intersect(as.character(seqlevels(gr)), keep_chr)
  keepSeqlevels(gr, keep_chr2, pruning.mode = "coarse")
}

gain_gr <- read_bed3(gain_bed, "GAIN")
loss_gr <- read_bed3(loss_bed, "LOSS")
peak_gr <- c(gain_gr, loss_gr)

cat("GAIN peaks:", length(gain_gr), "\n")
cat("LOSS peaks:", length(loss_gr), "\n")
cat("TOTAL peaks:", length(peak_gr), "\n")

# ---------------------------------------------------------
# Import GTF first, then build TxDb from GRanges
# This avoids makeTxDbFromGFF() -> txdbmaker dependency
# ---------------------------------------------------------
gtf_gr <- rtracklayer::import(gtf_file)

keep_chr <- unique(as.character(seqnames(peak_gr)))
gtf_gr <- safe_keep_seqlevels(gtf_gr, keep_chr)
peak_gr <- safe_keep_seqlevels(peak_gr, keep_chr)

cat("Imported GTF ranges:", length(gtf_gr), "\n")
cat("Peak chromosomes kept:\n")
print(sort(unique(as.character(seqnames(peak_gr)))))

txdb <- GenomicFeatures::makeTxDbFromGRanges(gtf_gr)

tx_gr <- transcripts(txdb)
gene_gr <- genes(txdb)

prom_gr <- promoters(tx_gr, upstream = PROMOTER_BP, downstream = PROMOTER_BP)
prom_gr <- reduce(prom_gr, ignore.strand = TRUE)

gene_gr <- reduce(gene_gr, ignore.strand = TRUE)

ex_by_tx <- exonsBy(txdb, by = "tx")
all_exons_gr <- reduce_unlisted(ex_by_tx)

intr_by_tx <- intronsByTranscript(txdb)

first_introns_list <- lapply(intr_by_tx, function(gr) {
  if (length(gr) == 0) return(NULL)
  gr[1]
})
first_introns_list <- first_introns_list[!vapply(first_introns_list, is.null, logical(1))]

if (length(first_introns_list) > 0) {
  first_introns_gr <- reduce(do.call(c, first_introns_list), ignore.strand = TRUE)
} else {
  first_introns_gr <- GRanges()
}

all_introns_gr <- reduce_unlisted(intr_by_tx)

if (length(first_introns_gr) > 0) {
  deep_introns_gr <- setdiff(all_introns_gr, first_introns_gr, ignore.strand = TRUE)
} else {
  deep_introns_gr <- all_introns_gr
}

nearest_tx_hits <- distanceToNearest(peak_gr, tx_gr, ignore.strand = FALSE)
dist_to_tx_tss <- rep(NA_real_, length(peak_gr))
dist_to_tx_tss[queryHits(nearest_tx_hits)] <- mcols(nearest_tx_hits)$distance

ov_prom   <- overlapsAny(peak_gr, prom_gr, ignore.strand = TRUE)
ov_gene   <- overlapsAny(peak_gr, gene_gr, ignore.strand = TRUE)
ov_exon   <- overlapsAny(peak_gr, all_exons_gr, ignore.strand = TRUE)
ov_firsti <- overlapsAny(peak_gr, first_introns_gr, ignore.strand = TRUE)
ov_deepi  <- overlapsAny(peak_gr, deep_introns_gr, ignore.strand = TRUE)

annot_class <- rep("Distal", length(peak_gr))

# priority: Distal < Deep_intron < Other_exon < First_intron < Promoter_proximal_intragenic < Promoter
annot_class[ov_deepi] <- "Deep_intron"
annot_class[ov_exon]  <- "Other_exon"
annot_class[ov_firsti] <- "First_intron"

promprox_flag <- ov_gene & !ov_prom &
  !is.na(dist_to_tx_tss) &
  dist_to_tx_tss > PROMOTER_BP &
  dist_to_tx_tss <= PROMOTER_PROX_BP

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

out_df <- tibble(
  peak_id = mcols(peak_gr)$peak_id,
  direction = factor(mcols(peak_gr)$direction, levels = c("GAIN", "LOSS")),
  chr = as.character(seqnames(peak_gr)),
  start = start(peak_gr) - 1,
  end = end(peak_gr),
  dist_to_nearest_tx_tss = dist_to_tx_tss,
  annot_class = annot_class
)

write_tsv(out_df, out_tsv)

cat("Wrote:", out_tsv, "\n")
print(count(out_df, direction, annot_class))
RSCRIPT

Rscript 12_make_6class_annotation_MCF7.R
