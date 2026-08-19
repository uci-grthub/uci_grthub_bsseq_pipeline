#!/bin/bash
#SBATCH --job-name=install_methylkit
#SBATCH -A SBSANDME_LAB
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --error=install_methylkit-%j.err
#SBATCH --output=install_methylkit-%j.out

# One-time install of methylKit (and its Bioconductor dependencies) into the
# user R library used by the dmr_methylkit rule. Compiling the C++ deps takes
# well over the interactive-shell budget, so this runs as its own job.

set -euo pipefail

module load R/4.5.2

Rscript -e '
  Sys.setenv(MAKEFLAGS = paste0("-j", Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("methylKit", ask = FALSE, update = FALSE)
  stopifnot(requireNamespace("methylKit", quietly = TRUE))
  cat("methylKit", as.character(packageVersion("methylKit")), "installed\n")
'
