#!/bin/bash

#SBATCH --job-name=LungFunc_WB_pruning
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
                                    --keep LungFunc_WB_ind \
                                    --make-bed \
                                    --out LungFunc_WB_forpruning

"${PROGRAMS}/plink2" --bfile LungFunc_WB_forpruning \
                                    --pheno UKB_whitebritish_LungFunc_agesex_smoking_clean \
                                    --pheno-name FEV1_FVC_RATIO \
                                    --indep-pairwise 50 5 0.2

"${PROGRAMS}/plink2" --bfile LungFunc_WB_forpruning \
                                    --pheno UKB_whitebritish_LungFunc_agesex_smoking_clean \
                                    --pheno-name FEV1_FVC_RATIO \
                                    --extract plink2.prune.in \
                                    --make-bed \
                                    --out pruned_LungFunc_WB
