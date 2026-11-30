#!/bin/bash
#SBATCH --job-name=LDmatrix_calc_CHR5_local
#SBATCH --mem-per-cpu=150G
#SBATCH --time=2-00:00:00
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

module load PLINK/1.9b_6.21-x86_64

plink --bfile shared_CHR5_local_newID \
      --r \
      --ld-window 40000 \
      --ld-window-kb 10000000 \
      --ld-window-r2 0 \
      --keep-allele-order \
      --out CHR5_local_LDmatrix_r_newID
