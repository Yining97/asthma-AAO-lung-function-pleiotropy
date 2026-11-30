#!/bin/bash

#SBATCH --job-name=extractsnp_chr5
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=20
#SBATCH --mem-per-cpu=40G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
UKB_DIR="${UKB_DIR:-/path/to/ukb}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

"${PROGRAMS}/plink2" \
  --bgen "${UKB_DIR}/genotype/imputed/ukb_imp_chr5_v3.bgen" ref-first \
  --sample "${UKB_DIR}/genotype/imputed/UKB_imputedindiv.sample" \
  --snps rs7713065 \
  --export ped \
  --threads 20 \
  --out rs7713065
