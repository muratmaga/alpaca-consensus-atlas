#!/bin/bash
#SBATCH --job-name=apes-analyze
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=/tmp/apes_%j.out
#SBATCH --error=/tmp/apes_%j.err

# Required env vars: EXP_ROOT LOG_DIR

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
export EXP_ROOT

echo "Task: ${SLURM_ARRAY_TASK_ID}  Node: $(hostname)  Date: $(date)"
echo "EXP_ROOT: ${EXP_ROOT}"

mkdir -p "${LOG_DIR}"

set +e
bash "${ALPACA_DIR}/SlicerPython" "${ALPACA_DIR}/apes/apes_analyze.py"
EXIT_CODE=$?
set -e

echo "Exit: ${EXIT_CODE}  Date: $(date)"
exit "${EXIT_CODE}"
