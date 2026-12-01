#!/bin/bash
#SBATCH --job-name=ebbb3
#SBATCH --output=logs/sim_%A_%a.out
#SBATCH --mail-type=ALL
##SBATCH --mail-user=your.name@institute.nl
##SBATCH --partition=your-partition
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=1-2

# Submit from the repository folder (where simulate.R is):
#   mkdir -p logs
#   sbatch Additional_files/slurm/sim.slurm
# Every task runs one line of parameters.txt: horizon, R, start seed, use_cluster.
set -eo pipefail

module purge
module load ALICE/default
module load R/4.4.2-gfbf-2024a
# Unset variables are errors from here on (not earlier: module scripts may use them).
set -u

# One BLAS thread per R process, set before R starts. The workers (one per core) already
# use all cores. The BLAS of this R module (OpenBLAS) uses OpenMP threads, which also
# make forked workers hang once the main process has used them.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"
PARAMS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" Additional_files/slurm/parameters.txt)

echo "========================================="
echo "Job array ID:  $SLURM_ARRAY_JOB_ID"
echo "Task index:    $SLURM_ARRAY_TASK_ID"
echo "Parameters:    $PARAMS"
echo "BLAS threads:  OMP_NUM_THREADS=$OMP_NUM_THREADS"
echo "========================================="

run_id="slurm-${SLURM_ARRAY_JOB_ID}-${SLURM_ARRAY_TASK_ID}"
Rscript simulate.R $PARAMS "$run_id"

# Select this task's completed run explicitly, even if another run has finished.
horizon="${PARAMS%% *}"
Rscript create_plots.R "$horizon" "$run_id"
