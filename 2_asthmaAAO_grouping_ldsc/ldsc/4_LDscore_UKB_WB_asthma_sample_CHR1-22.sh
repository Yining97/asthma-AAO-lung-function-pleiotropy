#!/bin/bash

#SBATCH --job-name=LDscore_UKB_WB_asthma_sample_CHR1-22
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=40G
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
PROGRAMS="${PROGRAMS:-/path/to/programs}"

module load miniconda
source activate ldsc

for chr in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22
do
"${PROGRAMS}/ldsc/ldsc.py" --bfile "UKB_WB_asthma_controls_sample_CHR${chr}" \
                                          --l2 \
                                          --ld-wind-cm 1 \
                                          --yes-really \
                                          --out "UKB_WB_asthma_sample_CHR${chr}"
done

conda deactivate
