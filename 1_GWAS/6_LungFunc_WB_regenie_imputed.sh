#!/bin/bash

#SBATCH --job-name=LungFunc_WB_regenie_imputed
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=20
#SBATCH --mem-per-cpu=40G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
UKB_DIR="${UKB_DIR:-/path/to/ukb}"
DATA_DIR="${DATA_DIR:-/path/to/data}"
RESULTS_DIR="${RESULTS_DIR:-/path/to/results}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

module load GCCcore/10.2.0

bgendir="${UKB_DIR}/genotype/imputed/"
bgenFile=(`echo ukb_imp_chr{1..22}_v3.bgen`)

"${PROGRAMS}/regenie-3.2.6/regenie" \
  --step 1 \
  --bed "${UKB_DIR}/genotype/UKB_WB_genotypes" \
  --phenoFile "${DATA_DIR}/UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean" \
  --phenoCol FEV1_FVC_RATIO \
  --qt \
  --covarFile "${DATA_DIR}/UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean" \
  --covarColList AGE,Lung_PC{1:10} \
  --catCovarList SEX,SMOK_DUM1,SMOK_DUM2 \
  --bsize 1000 \
  --lowmem \
  --lowmem-prefix "${RESULTS_DIR}/LungFunc_WB_step1.regenie_pred" \
  --threads 20 \
  --verbose \
  --out "${RESULTS_DIR}/LungFunc_WB_step1.regenie"

for chr in "${bgenFile[@]}"
do
"${PROGRAMS}/regenie-3.2.6/regenie" \
  --step 2 \
  --bgen "${bgendir}${chr}" \
  --sample "${UKB_DIR}/genotype/imputed/UKB_imputedindiv.sample" \
  --phenoFile "${DATA_DIR}/UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean" \
  --phenoCol FEV1_FVC_RATIO \
  --qt \
  --covarFile "${DATA_DIR}/UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean" \
  --covarColList AGE,Lung_PC{1:10} \
  --catCovarList SEX,SMOK_DUM1,SMOK_DUM2 \
  --firth \
  --approx \
  --pThresh 0.01 \
  --minMAC 554 \
  --minINFO 0.8 \
  --pred LungFunc_WB_step1.regenie_pred.list \
  --bsize 1000 \
  --threads 20 \
  --verbose \
  --out "${RESULTS_DIR}/LungFunc_WB_step2_${chr}.regenie"
done
