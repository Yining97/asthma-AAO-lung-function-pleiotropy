#!/bin/bash

#SBATCH --job-name=PCA_LungFunc_WB
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=10G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

module load EIGENSOFT/7.2.1-foss-2020b
smartpca -p parfile_LungFunc_WB > parfile_LungFunc_WB.log
