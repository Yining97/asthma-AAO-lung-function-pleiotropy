#!/bin/bash

#SBATCH --job-name=ldsc_asthma_AAO_insampleLD_genotyping_2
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

"${PROGRAMS}/ldsc/munge_sumstats.py" --sumstats asthma_LT20_WB_genotyping_regenie_forldsc.txt \
                                                    --N-col n \
                                                    --snp snpid \
                                                    --a1 a1 \
                                                    --a2 a2 \
                                                    --p pval \
                                                    --out asthma_LT20_WB_genotyping
                                                    
"${PROGRAMS}/ldsc/munge_sumstats.py" --sumstats asthma_20to40_WB_genotyping_regenie_forldsc.txt \
                                                    --N-col n \
                                                    --snp snpid \
                                                    --a1 a1 \
                                                    --a2 a2 \
                                                    --p pval \
                                                    --out asthma_20to40_WB_genotyping

"${PROGRAMS}/ldsc/munge_sumstats.py" --sumstats COPD_WB_genotyping_regenie_forldsc.txt \
                                                    --N-col n \
                                                    --snp snpid \
                                                    --a1 a1 \
                                                    --a2 a2 \
                                                    --p pval \
                                                    --out COPD_WB_genotyping
                                                    
"${PROGRAMS}/ldsc/munge_sumstats.py" --sumstats LungFunc_WB_genotyping_regenie_forldsc.txt \
                                                    --N-col n \
                                                    --snp snpid \
                                                    --a1 a1 \
                                                    --a2 a2 \
                                                    --p pval \
                                                    --out LungFunc_WB_genotyping
                                                    
"${PROGRAMS}/ldsc/ldsc.py" --rg asthma_LT20_WB_genotyping.sumstats.gz,asthma_20to40_WB_genotyping.sumstats.gz,asthma_GT40_WB_genotyping.sumstats.gz,COPD_WB_genotyping.sumstats.gz,LungFunc_WB_genotyping.sumstats.gz \
                                          --ref-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --w-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --out ${RESULTS_DIR}/asthma_LT20_others_ldsc

"${PROGRAMS}/ldsc/ldsc.py" --rg asthma_20to40_WB_genotyping.sumstats.gz,asthma_GT40_WB_genotyping.sumstats.gz,COPD_WB_genotyping.sumstats.gz,LungFunc_WB_genotyping.sumstats.gz \
                                          --ref-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --w-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --out ${RESULTS_DIR}/asthma_20to40_others_ldsc

"${PROGRAMS}/ldsc/ldsc.py" --rg asthma_GT40_WB_genotyping.sumstats.gz,COPD_WB_genotyping.sumstats.gz,LungFunc_WB_genotyping.sumstats.gz \
                                          --ref-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --w-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --out ${RESULTS_DIR}/asthma_GT40_others_ldsc

"${PROGRAMS}/ldsc/ldsc.py" --rg COPD_WB_genotyping.sumstats.gz,LungFunc_WB_genotyping.sumstats.gz \
                                          --ref-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --w-ld-chr ${DATA_DIR}/UKB_WB_asthma_sample_CHR@ \
                                          --out ${RESULTS_DIR}/COPD_others_ldsc
                                          
conda deactivate
