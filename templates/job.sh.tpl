#!/bin/bash
#SBATCH --job-name=@@JOBNAME@@
#SBATCH --nodes=@@NODES@@
#SBATCH --ntasks-per-node=@@RANKS@@
#SBATCH --cpus-per-task=@@THREADS@@
#SBATCH --time=@@WALLTIME@@
#SBATCH --output=slurm-%j.out
@@SBATCH_EXTRA@@
set -eo pipefail
# If anything fails, say where and hold the slot briefly: otherwise a broken node frees its slot at once and the scheduler
# feeds it the whole queue within seconds (every job dies instantly).  Override the pause with QMC_FAIL_SLEEP.
trap '_rc=$?; if [ $_rc -ne 0 ]; then echo "[qmcflow] job failed (exit $_rc) on $(hostname) at $(date)" >&2; sleep ${QMC_FAIL_SLEEP:-180}; fi' EXIT
@@MODULES@@
@@SETUP@@
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-@@THREADS@@}
export OMP_PLACES=cores
export OMP_PROC_BIND=close
cd "@@RUNDIR@@"
@@BODY@@
