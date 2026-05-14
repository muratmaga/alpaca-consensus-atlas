#!/bin/bash
#SBATCH --job-name=apes-gpa-atlas
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=36:00:00
#SBATCH --output=/tmp/apes_%j.out
#SBATCH --error=/tmp/apes_%j.err

# ── Required env vars (set by launch_apes_pipeline.sh) ────────────────────────
# MODELS_DIR   – directory containing all 81 PLY files + apes_references.json
# EXP_ROOT     – output root (e.g. gpa_results or gpa_results_test)
# FLAGS_DIR    – where .done flag files are written
# REFS_FILE    – path to apes_references.json
# LOG_DIR      – where SLURM logs go

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA

# Zero-pad task ID → exp_001 .. exp_081
EXPERIMENT_ID=$(printf "%03d" "${SLURM_ARRAY_TASK_ID}")
export EXPERIMENT_ID MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE

mkdir -p "${EXP_ROOT}/exp_${EXPERIMENT_ID}"
mkdir -p "${FLAGS_DIR}"
mkdir -p "${LOG_DIR}"

# Snapshot the launcher for reproducibility
cp "${ALPACA_DIR}/apes/apes_run_gpa_atlas.py" \
   "${EXP_ROOT}/exp_${EXPERIMENT_ID}/run_gpa_atlas.py.snapshot"

echo "=========================================="
echo "GPA-Atlas  exp_${EXPERIMENT_ID}  (Great Apes)"
echo "MODELS_DIR : ${MODELS_DIR}"
echo "EXP_ROOT   : ${EXP_ROOT}"
echo "Node       : $(hostname)"
echo "Job        : ${SLURM_JOB_ID}  Task: ${SLURM_ARRAY_TASK_ID}"
echo "Date       : $(date)"
echo "=========================================="

set +e
bash "${ALPACA_DIR}/SlicerPython" "${ALPACA_DIR}/apes/apes_run_gpa_atlas.py"
EXIT_CODE=$?
set -e

echo "Finished: $(date)  Exit: ${EXIT_CODE}"
exit "${EXIT_CODE}"
