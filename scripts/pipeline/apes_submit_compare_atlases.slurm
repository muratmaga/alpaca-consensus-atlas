#!/bin/bash
#SBATCH --job-name=apes-compare-atlases
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes/gpa_results/slurm_logs/compare_atlases_%j.out
#SBATCH --error=/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes/gpa_results/slurm_logs/compare_atlases_%j.err

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
EXP_ROOT="${ALPACA_DIR}/apes/gpa_results"

echo "Node: $(hostname)  Job: ${SLURM_JOB_ID}  Date: $(date)"

mkdir -p "${EXP_ROOT}/slurm_logs"

set +e
bash "${ALPACA_DIR}/SlicerPython" "${ALPACA_DIR}/apes/apes_compare_atlases.py"
EXIT_CODE=$?
set -e

echo "Exit: ${EXIT_CODE}  Date: $(date)"
exit "${EXIT_CODE}"
