#!/bin/bash
# Generic runner:  sbatch run_r.sbatch 01_install_packages.R
#SBATCH --job-name=qtl_mr
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/pradhan.din/qtl_mr/logs/%x_%j.out
#SBATCH --error=/scratch/pradhan.din/qtl_mr/logs/%x_%j.err

module purge
module load R    # use the exact R module line from your run_day1to3.sbatch

cd /scratch/pradhan.din/qtl_mr/scripts
Rscript "$1"
