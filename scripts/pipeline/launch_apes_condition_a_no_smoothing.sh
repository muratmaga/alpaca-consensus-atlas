#!/bin/bash
# Apes Condition A baseline: re-run PCD extraction against
# reference_smoothed.ply (instead of consensus_atlas.ply) for the
# existing apes-redo-no-smoothing/exp_*/ atlas dirs.
# Writes into exp_*/pcd_raw/ alongside the existing exp_*/pcd/, so
# apes_compare_consensus_vs_raw.py can read both sets from the same EXP_ROOT.
# Partition: cpu-core (main queue).
set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

N_REFS=81
MODELS_DIR="${APES_DIR}/Models_ds"
EXP_ROOT="${ALPACA_DIR}/apes-redo-no-smoothing"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs_condA"

# Condition-A toggles consumed by apes_run_pcd.py
TEMPLATE_FILE="reference_smoothed.ply"
PCD_SUBDIR="pcd_raw"
FLAG_SUFFIX="pcd_raw_done"

mkdir -p "${LOG_DIR}" "${FLAGS_DIR}"

echo "Apes Condition A — PCD vs reference_smoothed (cpu-core)"
echo "EXP_ROOT  : ${EXP_ROOT}"
echo "PCD_SUBDIR: ${PCD_SUBDIR}  TEMPLATE: ${TEMPLATE_FILE}"

export MODELS_DIR EXP_ROOT FLAGS_DIR LOG_DIR
export TEMPLATE_FILE PCD_SUBDIR FLAG_SUFFIX

cd "${APES_DIR}"

PCD_ID=$(sbatch --parsable \
    --export=ALL \
    --array="1-${N_REFS}" \
    --partition=cpu-core \
    --job-name=apes-condA-pcd \
    --output="${LOG_DIR}/pcd_%A_%a.out" \
    --error="${LOG_DIR}/pcd_%A_%a.err" \
    apes_submit_pcd.slurm)
echo "Submitted Condition A PCD array: ${PCD_ID}"
