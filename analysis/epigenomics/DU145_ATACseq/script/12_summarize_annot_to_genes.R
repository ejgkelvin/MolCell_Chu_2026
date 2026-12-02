suppressPackageStartupMessages({
  library(data.table)
})

summ_one <- function(in_tsv, prefix){
  x <- fread(in_tsv, header=FALSE)
  setnames(x, c("chr","start","end","peak_id","log2FC","padj","gene_name","gene_id","strand","dist_to_tss","promoter"))

  # basic stats
  n_peaks <- nrow(x)
  n_prom  <- sum(x$promoter=="TRUE")
  n_dist  <- n_peaks - n_prom

  # gene-level counts (all peaks)
  g_all <- x[, .(
    n_peaks = .N,
    n_promoter = sum(promoter=="TRUE"),
    n_distal = sum(promoter=="FALSE"),
    min_padj = min(padj, na.rm=TRUE),
    max_absLFC = max(abs(log2FC), na.rm=TRUE)
  ), by=.(gene_name, gene_id)]
  setorder(g_all, -n_peaks, min_padj)

  # gene-level counts (promoter peaks only)
  x_prom <- x[promoter=="TRUE"]
  g_prom <- x_prom[, .(
    n_promoter_peaks = .N,
    min_padj = min(padj, na.rm=TRUE),
    max_absLFC = max(abs(log2FC), na.rm=TRUE)
  ), by=.(gene_name, gene_id)]
  setorder(g_prom, -n_promoter_peaks, min_padj)

  # write
  dir.create("10_anno/gene_tables", showWarnings=FALSE, recursive=TRUE)
  fwrite(g_all,  file.path("10_anno/gene_tables", paste0(prefix, ".genes_all.tsv")), sep="\t")
  fwrite(g_prom, file.path("10_anno/gene_tables", paste0(prefix, ".genes_promoter.tsv")), sep="\t")

  return(list(n_peaks=n_peaks, n_prom=n_prom, n_dist=n_dist,
              n_genes_all=nrow(g_all), n_genes_prom=nrow(g_prom)))
}

up_stats <- summ_one("10_anno/out/DU145_ATAC_PF_up.padj0.05_lfc0.5.annot.tsv",
                     "DU145_ATAC_PF_up.padj0.05_lfc0.5")
dn_stats <- summ_one("10_anno/out/DU145_ATAC_PF_down.padj0.05_lfc0.5.annot.tsv",
                     "DU145_ATAC_PF_down.padj0.05_lfc0.5")

out <- c(
  sprintf("UP peaks: %d (promoter %d, distal %d); genes(all) %d; genes(promoter) %d",
          up_stats$n_peaks, up_stats$n_prom, up_stats$n_dist, up_stats$n_genes_all, up_stats$n_genes_prom),
  sprintf("DOWN peaks: %d (promoter %d, distal %d); genes(all) %d; genes(promoter) %d",
          dn_stats$n_peaks, dn_stats$n_prom, dn_stats$n_dist, dn_stats$n_genes_all, dn_stats$n_genes_prom)
)
writeLines(out, "10_anno/gene_tables/summary.txt")
cat(paste(out, collapse="\n"), "\n")
