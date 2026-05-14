#!/bin/bash
#SBATCH --job-name=apes-pcd
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/tmp/apes_%j.out
#SBATCH --error=/tmp/apes_%j.err

# Required env vars: MODELS_DIR EXP_ROOT FLAGS_DIR LOG_DIR

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
export MODELS_DIR EXP_ROOT FLAGS_DIR

mkdir -p "${LOG_DIR}"
mkdir -p "${FLAGS_DIR}"

echo "=========================================="
echo "PCD Extraction  Task: ${SLURM_ARRAY_TASK_ID}"
echo "MODELS_DIR : ${MODELS_DIR}"
echo "EXP_ROOT   : ${EXP_ROOT}"
echo "Node       : $(hostname)"
echo "Date       : $(date)"
echo "=========================================="

bash "${ALPACA_DIR}/SlicerPython" "${ALPACA_DIR}/apes/apes_run_pcd.py"

echo "Finished: $(date)"
