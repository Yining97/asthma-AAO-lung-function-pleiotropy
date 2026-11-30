#!/bin/bash

#SBATCH --job-name=GCTA_asthma_AAO_genotyping_GRM
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=140G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
UKB_DIR="${UKB_DIR:-/path/to/ukb}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

for chr in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22
do
"${PROGRAMS}/gcta-1.94.1/gcta64" \
  --bfile ${UKB_DIR}/genotype/UKB_WB_genotypes \
  --chr "${chr}" \
  --maf 0.01 \
  --make-grm \
  --thread-num 10 \
  --out "UKB_WB_genotyping_${chr}"
done
