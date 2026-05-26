#!/bin/bash
#SBATCH --job-name=mouse-loo-rr-atlas
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/tmp/loo_rr_%j.out
#SBATCH --error=/tmp/loo_rr_%j.err

# One SLURM array task per (held-out, bootstrap) pair.
# Required env vars (forwarded via --export=ALL from the launcher):
#   MODELS_DIR     full 62-PLY mouse Models directory
#   EXP_ROOT       output root (mouse-LOO-RR)
#   REFS_FILE      mouse_references.json
#   FLAGS_DIR      per-task done flag directory
#   PAIR_MANIFEST  3782-row TSV produced by mouse_generate_loo_rr_pairs.py

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
export MODELS_DIR EXP_ROOT REFS_FILE FLAGS_DIR PAIR_MANIFEST

echo "=========================================="
echo "Round-robin LOO  Task: ${SLURM_ARRAY_TASK_ID}"
echo "EXP_ROOT  : ${EXP_ROOT}"
echo "Node      : $(hostname)"
echo "Date      : $(date)"
echo "=========================================="

bash "${ALPACA_DIR}/SlicerPython" "${ALPACA_DIR}/apes/mouse_run_loo_rr_atlas.py"

echo "Finished: $(date)  Exit: $?"
