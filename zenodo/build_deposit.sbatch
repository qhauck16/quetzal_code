#!/bin/bash
#SBATCH --job-name=zenodo_deposit
#SBATCH --partition=amd
#SBATCH --account=pi-yangili1
#SBATCH --mem=40G
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00
#SBATCH --output=zenodo_deposit_%j.log
# Run from quetzal_code/zenodo/:  sbatch build_deposit.sbatch
# Set R_LIBS_USER (or use an env with data.table + flashier) before submitting.
/scratch/midway2/qhauck/conda_env/rstudio-server/bin/Rscript --vanilla build_deposit.R
