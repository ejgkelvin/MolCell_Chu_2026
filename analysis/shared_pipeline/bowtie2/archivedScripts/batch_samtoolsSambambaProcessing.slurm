#!/bin/bash
#SBATCH -p short		# Partition to submit to
#SBATCH -t 0-12:00		# Time in minutes
#SBATCH -c 4                    # Number of cores requested
#SBATCH -N 1                    # Ensure that all cores are on one machine (span[hosts=1])
#SBATCH --mem=4G               # Memory total in GB (see also --mem-per-cpu)
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu


for base in /n/data2/dfci/cancerbio/sicinski/results/bowtie2-2.2.9/*notSorted.sam
do
  echo "running analysis on $base"
sbatch -p short -t 0-8:00 -n 8 --mem=10G --job-name batch_samtoolsSambambaProcessing --wrap="sh batch_samtoolsSambambaProcessing.sh $base"
sleep 1 #wait 1 second between each job submission
done

