#!/bin/bash
#SBATCH -p short		# Partition to submit to
#SBATCH -t 0-12:00		# Time in minutes
#SBATCH -c 6                    # Number of cores requested
#SBATCH -N 1                    # Ensure that all cores are on one machine (span[hosts=1])
#SBATCH --mem=8G               # Memory total in GB (see also --mem-per-cpu)
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu


# set up the software environment
module load gcc/6.2.0
module load python/2.7.12
module load deeptools/2.5.3

# Run computeMatrix
computeMatrix reference-point \
--referencePoint TSS \
-b 2000 -a 2000 \
 
-o /home/cc452/sicinskilab/results/deeptools2.5.3/$base.bw \
--binSize 20 \
--normalizeTo1x 2913022398 \
--smoothLength 250 \
--extendReads 150 \
--centerReads \
-p 6 2> /home/cc452/sicinskilab/results/deeptools2.5.3/$base_bamCoverage.log

# --smoothLength can be as long as 1000, to smooth the peaks! Default: 60
#End





