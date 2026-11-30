#!/bin/bash
#SBATCH --job-name=gen_for_LDmatrix_CHR5_local
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=15G
#SBATCH --time=2-00:00:00
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit these paths or set them as environment variables before running
UKB_DIR="${UKB_DIR:-/path/to/ukb}"
DATA_DIR="${DATA_DIR:-/path/to/data}"
PROGRAMS="${PROGRAMS:-/path/to/programs}"

bgendir="${UKB_DIR}/genotype/imputed/"

"${PROGRAMS}/plink2" --bgen "${bgendir}ukb_imp_chr5_v3.bgen" ref-first \
                                    --sample "${bgendir}UKB_imputedindiv.sample" \
                                    --keep "${DATA_DIR}/shared_ind_for_LDmatrix.txt" \
                                    --from rs168681 \
                                    --to rs736801 \
                                    --make-bed \
                                    --threads 10 \
                                    --out shared_CHR5_local
