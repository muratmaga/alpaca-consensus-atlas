#!/bin/bash
#SBATCH --job-name=apes-compare-ds
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=/tmp/apes_%j.out
#SBATCH --error=/tmp/apes_%j.err

# Required env vars: EXP_ROOT FLAGS_DIR LOG_DIR

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
export EXP_ROOT FLAGS_DIR

mkdir -p "${LOG_DIR}"
mkdir -p "${FLAGS_DIR}"

echo "Node: $(hostname)  Job: ${SLURM_JOB_ID}  Date: $(date)"
echo "EXP_ROOT: ${EXP_ROOT}"

set +e
bash "${ALPACA_DIR}/SlicerPython" \
     "${ALPACA_DIR}/apes/apes_compare_atlases_downsampled.py"
EXIT_CODE=$?
set -e

echo "Exit: ${EXIT_CODE}  Date: $(date)"
exit "${EXIT_CODE}"
