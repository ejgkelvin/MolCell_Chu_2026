#!/bin/bash
#SBATCH -p short		# Partition to submit to
#SBATCH -t 0-12:00		# Time in minutes
#SBATCH -c 6                    # Number of cores requested
#SBATCH -N 1                    # Ensure that all cores are on one machine (span[hosts=1])
#SBATCH --mem=12G               # Memory total in GB (see also --mem-per-cpu)
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu


# Load modules
module load gcc/6.2.0
module load python/2.7.12
module load macs2/2.1.1.20160309 

macs2 callpeak -t /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage/AcuteMyeloidLeukemia_Brd4_GSM1922354.fastq._aln.bam \
-c /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/ToBeDoneBamCoverage/AcuteMyeloidLeukemia_Input_GSM1922360.fastq._aln.bam \
-f BAM -g mm \
-n Brd4_mAML_q0.01 -q 0.01 \
--outdir . 2> ~/sicinskilab/results/macs2-2.1.1.20160309/Chen/Brd4_mAML_q0.01.log

