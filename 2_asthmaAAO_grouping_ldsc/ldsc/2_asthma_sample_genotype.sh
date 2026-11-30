#!/bin/bash

#SBATCH --job-name=asthma_sample_genotype
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=20G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
UKB_DIR="${UKB_DIR:-/path/to/ukb}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

"${PROGRAMS}/plink2" --bfile "${UKB_DIR}/genotype/UKB_WB_genotypes" \
                                    --keep asthma_sample_ID \
                                    --make-bed \
                                    --out UKB_WB_asthma_controls_sample
