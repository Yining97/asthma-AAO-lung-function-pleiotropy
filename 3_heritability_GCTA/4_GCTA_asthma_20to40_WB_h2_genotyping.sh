#!/bin/bash

#SBATCH --job-name=GCTA_asthma_20to40_WB_h2_genotyping
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=30
#SBATCH --mem-per-cpu=130G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
DATA_DIR="${DATA_DIR:-/path/to/data}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

"${PROGRAMS}/gcta-1.94.1/gcta64" \
  --grm "${DATA_DIR}/UKB_WB_genotyping_all" \
  --reml \
  --pheno asthma_20to40_WB.phen \
  --prevalence 0.03431906 \
  --covar asthma_20to40_WB_sex.covar \
  --qcovar asthma_20to40_WB_age.qcovar \
  --thread-num 30 \
  --out asthma_20to40_WB_genotyping_h2
