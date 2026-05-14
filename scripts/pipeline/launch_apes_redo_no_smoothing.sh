#!/bin/bash
# Apes full pipeline (81 specimens) with FINAL Taubin smoothing disabled.
# Mirrors launch_mouse_redo_no_smoothing.sh. Output: apes-redo-no-smoothing/.
# Atlas SBATCH uses cpu-core (main HPC allocation) — see apes_submit_gpa_atlas.slurm.

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

N_REFS=81
MODELS_DIR="${APES_DIR}/Models_ds"
EXP_ROOT="${ALPACA_DIR}/apes-redo-no-smoothing"
REFS_FILE="${MODELS_DIR}/apes_references.json"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"
ARRAY_SPEC="1-${N_REFS}"

# Disable FINAL Taubin smoothing (initial reference smoothing remains)
SMOOTHING_ITERATIONS=0

mkdir -p "${EXP_ROOT}" "${FLAGS_DIR}" "${LOG_DIR}"

echo "========================================"
echo "Apes Pipeline (FULL, NO final smoothing)"
echo "N_REFS              : ${N_REFS}"
echo "MODELS_DIR          : ${MODELS_DIR}"
echo "EXP_ROOT            : ${EXP_ROOT}"
echo "SMOOTHING_ITERATIONS: ${SMOOTHING_ITERATIONS}"
echo "Partition           : cpu-core (per apes_submit_gpa_atlas.slurm)"
echo "========================================"

export N_REFS MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR APES_DIR
export SMOOTHING_ITERATIONS

cd "${APES_DIR}"

ATLAS_ID=$(sbatch --parsable \
    --export=ALL \
    --array="${ARRAY_SPEC}" \
    --job-name=apes-nosm-atlas \
    --output="${LOG_DIR}/slurm_%A_%a.out" \
    --error="${LOG_DIR}/slurm_%A_%a.err" \
    apes_submit_gpa_atlas.slurm)
echo "Submitted atlas array: ${ATLAS_ID}"

W1_ID=$(sbatch --parsable \
    --export=ALL \
    --job-name=apes-nosm-watch1 \
    --output="${LOG_DIR}/watcher1_%j.out" \
    --error="${LOG_DIR}/watcher1_%j.err" \
    apes_submit_watcher1.slurm)
echo "Submitted Watcher1   : ${W1_ID}"

echo
echo "Monitor: tail -f ${LOG_DIR}/watcher1_*.out"
echo "Results: ${EXP_ROOT}/report/"
