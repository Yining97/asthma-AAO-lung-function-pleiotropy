#!/bin/bash

#SBATCH --job-name=merge_LungFunc_WB
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --mem-per-cpu=10G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

module load R/4.2.0-foss-2020b

Rscript merge_LungFunc_WB.R
