#!/bin/bash
#SBATCH -p short		# Partition to submit to
#SBATCH -t 0-12:00		# Time in minutes
#SBATCH -c 6                    # Number of cores requested
#SBATCH -N 1                    # Ensure that all cores are on one machine (span[hosts=1])
#SBATCH --mem=12G               # Memory total in GB (see also --mem-per-cpu)
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu



macs2 callpeak -t /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage/CD8T_PF_2_BRD4_aln.bam \
-f BAMPE -g mm \
-n PF_2_broad0.1 --broad --broad-cutoff 0.1 \
--outdir . 2> ./PF_2_broad0.1.log

