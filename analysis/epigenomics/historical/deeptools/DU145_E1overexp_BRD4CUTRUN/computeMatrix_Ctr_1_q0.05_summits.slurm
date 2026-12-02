#!/bin/bash
#SBATCH -p short                # partition name
#SBATCH -t 0-8:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 12           # number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --mem 20G
#SBATCH --job-name computeMatrix                # Job name
#SBATCH -o %j.out                       # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

# this manuscript will do computeMatrix on the .bw files in the directory


# run computeMatrix
computeMatrix reference-point --referencePoint center \
 -b 2000 -a 2000 \
 -R Ctr_1_q0.05_summits.bed \
 -S ./*Ctr*.bw \
    ./*E1*.bw \
 --skipZeros \
 --missingDataAsZero \
 -o ./DU145_BRD4ChIP_Ctr_1_q0.05_summits_2k_matrix.gz \
 --outFileSortedRegions ./DU145_BRD4ChIP_Ctr_1_q0.05_summits_2k_matrix.bed

