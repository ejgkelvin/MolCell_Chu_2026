#!/bin/bash

#SBATCH -p short 		# partition name
#SBATCH -t 0-12:00 		# hours:minutes runlimit after which job will be killed
#SBATCH -n 8 		# number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --mem 20G
#SBATCH --job-name salmonIndex		# Job name
#SBATCH -o %j.out			# File to which standard out will be written
#SBATCH -e %j.err 		# File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu


#load modules needed for this script
module load salmon/1.4.0


#run the script
 salmon quant -i ~/sicinskilab/results/salmon1.4.0/Mm.GRCm38.cdna_index/ \
-l A \
-1 <(gunzip -c 20250211_MC38_sgCtrl_DMSO_2_CC12791_S133_L007_R1_001.fastq.gz) -2 <(gunzip -c 20250211_MC38_sgCtrl_DMSO_2_CC12791_S133_L007_R2_001.fastq.gz) \
-o sgCtrl_DMSO_2 \
--seqBias \
--validateMappings \
--useVBOpt \
--numBootstraps 30


