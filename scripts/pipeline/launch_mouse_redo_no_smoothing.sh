#!/bin/bash
# Mouse-redo with FINAL smoothing disabled (smoothingIterations=0).
# Initial reference smoothing (smoothReferenceIterations=20 default) remains on.
# Output: /data/hps/.../ALPACA/mouse-consensus-pipeline/

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"   # shared scripts live here

N_REFS=62
MODELS_DIR="${ALPACA_DIR}/Mouse_Models/Models"
EXP_ROOT="${ALPACA_DIR}/mouse-consensus-pipeline"
REFS_FILE="${MODELS_DIR}/mouse_references.json"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"
SPECIES_CSV="${MODELS_DIR}/strain_map.csv"
ARRAY_SPEC="1-${N_REFS}"

# Consensus-atlas mode (not the smoothed-reference baseline)
TEMPLATE_FILE="consensus_atlas.ply"
PCD_SUBDIR="pcd"
FLAG_SUFFIX="pcd_done"

# Disable FINAL Taubin smoothing
SMOOTHING_ITERATIONS=0

mkdir -p "${EXP_ROOT}" "${FLAGS_DIR}" "${LOG_DIR}"

echo "========================================"
echo "Mouse-Redo Pipeline (NO final smoothing)"
echo "N_REFS              : ${N_REFS}"
echo "MODELS_DIR          : ${MODELS_DIR}"
echo "EXP_ROOT            : ${EXP_ROOT}"
echo "SMOOTHING_ITERATIONS: ${SMOOTHING_ITERATIONS}"
echo "========================================"

REPORT_PREFIX=mouse

export N_REFS MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR APES_DIR
export SPECIES_CSV TEMPLATE_FILE PCD_SUBDIR FLAG_SUFFIX
export SMOOTHING_ITERATIONS REPORT_PREFIX

cd "${APES_DIR}"

ATLAS_ID=$(sbatch --parsable \
    --export=ALL \
    --array="${ARRAY_SPEC}" \
    --job-name=mouse-nosm-atlas \
    --output="${LOG_DIR}/slurm_%A_%a.out" \
    --error="${LOG_DIR}/slurm_%A_%a.err" \
    apes_submit_gpa_atlas.slurm)
echo "Submitted atlas array: ${ATLAS_ID}"

W1_ID=$(sbatch --parsable \
    --export=ALL \
    --job-name=mouse-nosm-watch1 \
    --output="${LOG_DIR}/watcher1_%j.out" \
    --error="${LOG_DIR}/watcher1_%j.err" \
    apes_submit_watcher1.slurm)
echo "Submitted Watcher1   : ${W1_ID}"

echo
echo "Monitor: tail -f ${LOG_DIR}/watcher1_*.out"
echo "Results: ${EXP_ROOT}/report/"
