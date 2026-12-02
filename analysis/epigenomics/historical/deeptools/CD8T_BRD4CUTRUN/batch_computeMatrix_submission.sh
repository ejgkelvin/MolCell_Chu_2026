N=$(find . -maxdepth 1 -type f -regextype posix-extended -iregex '.*/[^/]+\.(bed|narrowPeak|broadPeak|gappedPeak)(\.gz)?$' | wc -l)
echo "Region files: $N"
sbatch --array=0-$((N-1))%8 cm_allBeds.slurm

