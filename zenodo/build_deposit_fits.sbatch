#!/bin/bash
#SBATCH --job-name=zenodo_fits
#SBATCH --partition=amd
#SBATCH --account=pi-yangili1
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --time=03:00:00
#SBATCH --output=zenodo_fits_%j.log
# Run from quetzal_code/zenodo/:  sbatch build_deposit_fits.sbatch
# Set R_LIBS_USER (or use an env with data.table + fastTopics) before submitting.
/scratch/midway2/qhauck/conda_env/rstudio-server/bin/Rscript --vanilla build_deposit_fits.R
