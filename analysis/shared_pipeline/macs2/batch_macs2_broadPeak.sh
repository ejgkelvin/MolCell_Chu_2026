#!/bin/bash

# set up the software environment
module load gcc/6.2.0
module load python/2.7.12
module load macs2/2.1.1.20160309

#give a intuitive name to $1
Protein=$1

#grab base of file name for naming outputs
base=`basename $Protein .bam`
echo "Sample name is $base"

#Run macs2 peakcalling
macs2 callpeak -t /n/data2/dfci/cancerbio/sicinski/results/bowtie2/ToBeDoneMacs2/$1 \
-c /n/data2/dfci/cancerbio/sicinski/results/bowtie2/ToBeDoneMacs2/$2 \
-f BAM -g mm \
-n $base --broad --broad-cutoff 0.1 \
--outdir macs2 2> ~/sicinskilab/results/macs2/$base-macs2.log

#End
