#!/bin/bash
#SBATCH -p short                # partition name
#SBATCH -t 0-8:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 4           # number of cores requested -- this needs to be greater than or equal to the number of cores you plan to use to run your job
#SBATCH --mem 10G
#SBATCH --job-name plotHeatmap                # Job name
#SBATCH -o %j.out                       # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@dfci.harvard.edu

# this manuscript will do plotHeatmap

# load modules
module load gcc/6.2.0
module load python/2.7.12
module load deeptools/2.5.3

# run plotHeatmap
plotHeatmap -m DU145_BRD4ChIP_Inputs_PF1_q0.01_summits_2k_matrix.gz \
      -out DU145_BRD4ChIP_Inputs_PF1_q0.01_summits_2k.png \
      --colorMap OrRd \
      --refPointLabel center


