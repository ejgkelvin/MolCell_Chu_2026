#!/bin/bash
#SBATCH -p short                # partition name
#SBATCH -t 0-8:00               # hours:minutes runlimit after which job will be killed
#SBATCH -n 6                    # number of cores requested
#SBATCH --job-name samtoolsSambamba
#SBATCH -o %j.out               # File to which standard out will be written
#SBATCH -e %j.err               # File to which standard error will be written
#SBATCH --mail-type=END
#SBATCH --mail-user=chen_chu@hms.harvard.edu


# Process each .notSorted.sam file in the current directory
for samfile in *.notSorted.sam; do
    # Extract base name (without extension)
    base=${samfile%.notSorted.sam}

    # Step 1: Convert SAM to BAM
    samtools view -h -S -b -@ 6 -o "${base}.notSorted.bam" "$samfile"

    # Step 2: Sort BAM file
    sambamba sort -t 6 -o "${base}.sorted.bam" "${base}.notSorted.bam"

    # Step 3: Filter out duplicates and unmapped reads
    sambamba view -h -t 6 -f bam -F "[XS] == null and not unmapped" "${base}.sorted.bam" > "${base}_aln.bam"

    # Step 4: Index the final BAM file
    samtools index "${base}_aln.bam" "${base}_aln.bam.bai"
done
