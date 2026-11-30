#!/bin/bash

#SBATCH --job-name=asthma_sample_genotype_byCHR
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=20G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
DATA_DIR="${DATA_DIR:-/path/to/data}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

for chr in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22
do
"${PROGRAMS}/plink2" --bfile "${DATA_DIR}/UKB_WB_asthma_controls_sample" \
                                    --chr "${chr}" \
                                    --make-bed \
                                    --out "UKB_WB_asthma_controls_sample_CHR${chr}"
done
