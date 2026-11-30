#!/bin/bash

#SBATCH --job-name=genplot_LungFunc_WB
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --mem-per-cpu=20G
#SBATCH --time=10:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

module load R/4.2.0-foss-2020b

Rscript QQplot_lambda_LungFunc_WB.R
Rscript makeManhattanplot_LungFunc_WB.R
