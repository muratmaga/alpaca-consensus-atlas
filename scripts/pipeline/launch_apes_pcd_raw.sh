#!/bin/bash
# Run PCD extraction using reference_smoothed.ply as the matchingPCD template
# (baseline: single-specimen reference, no consensus iterations). Writes to
# gpa_results/exp_NNN/pcd_raw/ alongside the existing gpa_results/exp_NNN/pcd/.
#
# Reuses the existing reference_smoothed.ply already in each experiment dir.

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

N_REFS=81
MODELS_DIR="${APES_DIR}/Models_ds"
EXP_ROOT="${APES_DIR}/gpa_results"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"
ARRAY_SPEC="1-${N_REFS}"

# Baseline-mode toggles (read by apes_run_pcd.py)
TEMPLATE_FILE="reference_smoothed.ply"
PCD_SUBDIR="pcd_raw"
FLAG_SUFFIX="pcd_raw_done"

mkdir -p "${FLAGS_DIR}" "${LOG_DIR}"

echo "========================================"
echo "PCD baseline run (template = reference_smoothed.ply)"
echo "MODELS_DIR    : ${MODELS_DIR}"
echo "EXP_ROOT      : ${EXP_ROOT}"
echo "TEMPLATE_FILE : ${TEMPLATE_FILE}"
echo "PCD_SUBDIR    : ${PCD_SUBDIR}"
echo "========================================"

export N_REFS MODELS_DIR EXP_ROOT FLAGS_DIR LOG_DIR APES_DIR
export TEMPLATE_FILE PCD_SUBDIR FLAG_SUFFIX

cd "${APES_DIR}"

PCD_ID=$(sbatch --parsable \
    --export=ALL \
    --array="${ARRAY_SPEC}" \
    --job-name=apes-pcd-raw \
    --output="${LOG_DIR}/pcd_raw_%A_%a.out" \
    --error="${LOG_DIR}/pcd_raw_%A_%a.err" \
    apes_submit_pcd.slurm)
echo "Submitted PCD-raw array: ${PCD_ID}"

echo
echo "When all ${N_REFS} flags ${FLAGS_DIR}/*.${FLAG_SUFFIX} are present, run the"
echo "comparison locally: apes_compare_consensus_vs_raw.py"
