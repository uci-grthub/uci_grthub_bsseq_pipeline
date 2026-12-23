#!/bin/bash
#SBATCH --job-name=snakemake_bsseq
#SBATCH -A SBSANDME_LAB
#SBATCH -p standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=3-00:00:00
#SBATCH --error=snakemake-%j.err
#SBATCH --output=snakemake-%j.out

# This job only runs the Snakemake controller; each rule is submitted as its
# own Slurm job. Run `pixi install --all` once before the first submission.
#
# The rules' `partition`/`account` resources are not read by the Slurm plugin,
# so both are set here. `runtime` applies to every rule and needs a unit.
# Extra arguments go to snakemake, e.g. `sbatch submit_snakemake.sh -n`.
pixi run --frozen snakemake \
    --executor slurm \
    --jobs 10 \
    --default-resources slurm_account=sbsandme_lab slurm_partition=standard runtime=24h \
    --latency-wait 60 \
    --rerun-incomplete \
    --printshellcmds \
    "$@"
