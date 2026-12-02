#!/bin/bash
#SBATCH -J HCC1806_pkgchk
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --mem=4G
#SBATCH -t 0-00:30
#SBATCH -o 09_logs/HCC1806_pkgchk.%j.out
#SBATCH -e 09_logs/HCC1806_pkgchk.%j.err

set -eo pipefail

cd /home/cc452/sicinskilab/cc452/HCC1806_ATACseq

set +u
source ~/.bashrc
conda activate deseq2_env
set -u

which R
R --version

Rscript -e 'ip <- installed.packages()[,c("Package","Version")];
            ip <- as.data.frame(ip, stringsAsFactors=FALSE);
            write.table(ip, file="09_logs/HCC1806_deseq2_env_installed_packages.tsv",
                        sep="\t", quote=FALSE, row.names=FALSE);
            pk <- c("msigdbr","clusterProfiler","fgsea","enrichplot","DOSE","dplyr","readr","tibble","ggplot2");
            cat("Package\tInstalled\tVersion\n");
            for (p in pk) {
              hit <- ip[ip$Package == p, , drop=FALSE];
              if (nrow(hit) == 0) {
                cat(p, "\tNO\tNA\n", sep="");
              } else {
                cat(p, "\tYES\t", hit$Version[1], "\n", sep="");
              }
            }'

echo "Done:"
echo "  09_logs/HCC1806_deseq2_env_installed_packages.tsv"
