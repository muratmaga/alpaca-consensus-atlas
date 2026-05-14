#!/bin/bash
#SBATCH --job-name=mouse-loo-atlas
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/tmp/loo_%j.out
#SBATCH --error=/tmp/loo_%j.err

# Required env vars: MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA

EXPERIMENT_ID=$(printf "%03d" "${SLURM_ARRAY_TASK_ID}")
export EXPERIMENT_ID MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE

mkdir -p "${EXP_ROOT}/exp_${EXPERIMENT_ID}"

# Snapshot the runner with the result for traceability.
cp -f "${ALPACA_DIR}/apes/mouse_run_loo_atlas.py" \
   "${EXP_ROOT}/exp_${EXPERIMENT_ID}/run_loo_atlas.py.snapshot"

echo "=========================================="
echo "Mouse LOO Atlas  exp_${EXPERIMENT_ID}"
echo "MODELS_DIR : ${MODELS_DIR}"
echo "EXP_ROOT   : ${EXP_ROOT}"
echo "Node       : $(hostname)"
echo "Job        : ${SLURM_JOB_ID}  Task: ${SLURM_ARRAY_TASK_ID}"
echo "Date       : $(date)"
echo "=========================================="

bash "${ALPACA_DIR}/SlicerPython" "${ALPACA_DIR}/apes/mouse_run_loo_atlas.py"

echo "Finished: $(date)  Exit: $?"
