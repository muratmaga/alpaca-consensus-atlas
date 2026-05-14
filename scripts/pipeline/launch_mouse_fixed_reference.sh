#!/bin/bash
# Mouse fixed-reference baseline — same pipeline as mouse-redo but uses
# reference_smoothed.ply (the smoothed but un-iterated reference) instead of
# the consensus_atlas.ply for matchingPCD and pairwise comparison.
#
# Output: /data/hps/.../ALPACA/mouse-fixed-reference/

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

N_REFS=62
MODELS_DIR="${ALPACA_DIR}/Mouse_Models/Models"
EXP_ROOT="${ALPACA_DIR}/mouse-fixed-reference"
REFS_FILE="${MODELS_DIR}/mouse_references.json"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"
SPECIES_CSV="${MODELS_DIR}/strain_map.csv"
ARRAY_SPEC="1-${N_REFS}"

# Baseline-mode toggles: use the smoothed-but-uniterated reference as the
# template for both PCD extraction and pairwise atlas comparison.
TEMPLATE_FILE="reference_smoothed.ply"
PCD_SUBDIR="pcd"
FLAG_SUFFIX="pcd_done"

mkdir -p "${EXP_ROOT}" "${FLAGS_DIR}" "${LOG_DIR}"

echo "========================================"
echo "Mouse Fixed-Reference Baseline (reference_smoothed)"
echo "N_REFS     : ${N_REFS}"
echo "MODELS_DIR : ${MODELS_DIR}"
echo "EXP_ROOT   : ${EXP_ROOT}"
echo "TEMPLATE   : ${TEMPLATE_FILE}"
echo "========================================"

REPORT_PREFIX=mouse

export N_REFS MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR APES_DIR
export SPECIES_CSV TEMPLATE_FILE PCD_SUBDIR FLAG_SUFFIX REPORT_PREFIX

cd "${APES_DIR}"

ATLAS_ID=$(sbatch --parsable \
    --export=ALL \
    --array="${ARRAY_SPEC}" \
    --job-name=mouse-fix-atlas \
    --output="${LOG_DIR}/slurm_%A_%a.out" \
    --error="${LOG_DIR}/slurm_%A_%a.err" \
    apes_submit_gpa_atlas.slurm)
echo "Submitted atlas array: ${ATLAS_ID}"

W1_ID=$(sbatch --parsable \
    --export=ALL \
    --job-name=mouse-fix-watch1 \
    --output="${LOG_DIR}/watcher1_%j.out" \
    --error="${LOG_DIR}/watcher1_%j.err" \
    apes_submit_watcher1.slurm)
echo "Submitted Watcher1   : ${W1_ID}"

echo
echo "Monitor: tail -f ${LOG_DIR}/watcher1_*.out"
echo "Results: ${EXP_ROOT}/report/"
