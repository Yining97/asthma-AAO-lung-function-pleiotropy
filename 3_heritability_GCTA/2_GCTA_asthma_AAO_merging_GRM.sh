#!/bin/bash

#SBATCH --job-name=GCTA_asthma_AAO_merging_GRM
#SBATCH --partition=<YOUR_PARTITION>
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=140G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=<YOUR_EMAIL>

# Edit this path or set it as an environment variable before running
PROGRAMS="${PROGRAMS:-/path/to/programs}"

"${PROGRAMS}/gcta-1.94.1/gcta64" \
  --mgrm multi_grm.txt \
  --make-grm \
  --thread-num 10 \
  --out UKB_WB_genotyping_all
