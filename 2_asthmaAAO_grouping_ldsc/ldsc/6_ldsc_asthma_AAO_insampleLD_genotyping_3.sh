#!/bin/bash

#SBATCH --job-name=ldsc_asthma_AAO_insampleLD_genotyping_3
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --mem-per-cpu=20G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
DATA_DIR="${DATA_DIR:-/path/to/data}"
RESULTS_DIR="${RESULTS_DIR:-/path/to/results}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

module load miniconda
source activate ldsc

"${PROGRAMS}/ldsc/ldsc.py" --rg asthma_20to40_WB_genotyping.sumstats.gz,asthma_WB_genotyping.sumstats.gz,asthma_LT10_WB_genotyping.sumstats.gz,asthma_10to20_WB_genotyping.sumstats.gz,asthma_GT40_WB_genotyping.sumstats.gz \
                                          --ref-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --w-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --out ${RESULTS_DIR}/asthma_20to40_merge_others_ldsc

conda deactivate
