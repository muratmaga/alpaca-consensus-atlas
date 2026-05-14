#!/bin/bash
# Mouse leave-one-out consensus atlas study.
#
# For each i in 1..62, builds a consensus from the 61 specimens excluding
# specimen i (bootstrap = next specimen in the rotation), then extracts
# PCDs for all 62 specimens against both consensus_atlas.ply and
# reference_smoothed.ply of that LOO experiment.
#
# Partition: cpu-core (general pool) per user direction.
# Output:    mouse-LOO/ (on HPC; mirror to Final_Set/results/mouse-LOO/).
set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

N_REFS=62
MODELS_DIR="${ALPACA_DIR}/Mouse_Models/Models"
EXP_ROOT="${ALPACA_DIR}/mouse-LOO"
REFS_FILE="${MODELS_DIR}/mouse_references.json"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"
ARRAY_SPEC="1-${N_REFS}"
SMOOTHING_ITERATIONS=0
REPORT_PREFIX=mouse

mkdir -p "${EXP_ROOT}" "${FLAGS_DIR}" "${LOG_DIR}"

echo "========================================"
echo "Mouse LOO consensus atlas (cpu-core)"
echo "N_REFS              : ${N_REFS}"
echo "MODELS_DIR          : ${MODELS_DIR}"
echo "EXP_ROOT            : ${EXP_ROOT}"
echo "SMOOTHING_ITERATIONS: ${SMOOTHING_ITERATIONS}"
echo "========================================"

export N_REFS MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR APES_DIR
export SMOOTHING_ITERATIONS REPORT_PREFIX

cd "${APES_DIR}"

ATLAS_ID=$(sbatch --parsable \
    --export=ALL \
    --array="${ARRAY_SPEC}" \
    --job-name=mouse-loo-atlas \
    --output="${LOG_DIR}/loo_atlas_%A_%a.out" \
    --error="${LOG_DIR}/loo_atlas_%A_%a.err" \
    mouse_submit_loo_atlas.slurm)
echo "Submitted LOO atlas array : ${ATLAS_ID}"

W_ID=$(sbatch --parsable \
    --export=ALL \
    --job-name=mouse-loo-watcher \
    --output="${LOG_DIR}/loo_watcher_%j.out" \
    --error="${LOG_DIR}/loo_watcher_%j.err" \
    mouse_submit_loo_watcher.slurm)
echo "Submitted LOO watcher     : ${W_ID}"

echo
echo "Monitor : tail -f ${LOG_DIR}/loo_watcher_*.out"
echo "Results : ${EXP_ROOT}/exp_*/"
