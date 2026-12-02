#!/bin/bash
#SBATCH -J HCC1806_Rpkgs
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=16G
#SBATCH -t 0-04:00
#SBATCH -o 09_logs/HCC1806_Rpkgs.%j.out
#SBATCH -e 09_logs/HCC1806_Rpkgs.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

set +u
source ~/.bashrc
conda activate deseq2_env
set -u

Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org"));
            if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager");
            cran_pkgs <- c("msigdbr");
            for (p in cran_pkgs) {
              if (!requireNamespace(p, quietly = TRUE)) install.packages(p);
            }
            bioc_pkgs <- c("clusterProfiler","fgsea","enrichplot","DOSE");
            for (p in bioc_pkgs) {
              if (!requireNamespace(p, quietly = TRUE)) {
                BiocManager::install(p, ask = FALSE, update = FALSE);
              }
            }
            ip <- installed.packages()[,c("Package","Version")];
            ip <- as.data.frame(ip, stringsAsFactors=FALSE);
            pk <- c("msigdbr","clusterProfiler","fgsea","enrichplot","DOSE");
            cat("Package\tInstalled\tVersion\n");
            for (p in pk) {
              hit <- ip[ip$Package == p, , drop=FALSE];
              if (nrow(hit) == 0) {
                cat(p, "\tNO\tNA\n", sep="");
              } else {
                cat(p, "\tYES\t", hit$Version[1], "\n", sep="");
              }
            }'
