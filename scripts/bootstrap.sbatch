#!/bin/bash
# Build the software stack on a compute node (so that -march=native matches the CPUs the jobs will run on).
#   sbatch scripts/bootstrap.sbatch          (set the partition below; submit from the project directory)
#SBATCH --job-name=qmc_bootstrap
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --time=03:00:00
#SBATCH --output=bootstrap-%j.out
##SBATCH --partition=normal
cd "$SLURM_SUBMIT_DIR"
JOBS="${SLURM_CPUS_PER_TASK:-8}" bash scripts/bootstrap.sh
