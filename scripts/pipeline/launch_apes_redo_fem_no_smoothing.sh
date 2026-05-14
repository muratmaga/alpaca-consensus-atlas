#!/bin/bash
# Apes FEM subset (21 specimens, 7F per species) no-smoothing.
# Partition: cpu-cdbrm (lab private — small array, fast queue).
set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

N_REFS=21
MODELS_DIR="${APES_DIR}/Models_ds_fem"
EXP_ROOT="${ALPACA_DIR}/apes-redo-fem-no-smoothing"
REFS_FILE="${MODELS_DIR}/apes_references.json"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"
ARRAY_SPEC="1-${N_REFS}"
SMOOTHING_ITERATIONS=0

mkdir -p "${EXP_ROOT}" "${FLAGS_DIR}" "${LOG_DIR}"
echo "Apes FEM no-smoothing (N=${N_REFS}, cpu-cdbrm)"
export N_REFS MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR APES_DIR SMOOTHING_ITERATIONS
cd "${APES_DIR}"

ATLAS_ID=$(sbatch --parsable --export=ALL --array="${ARRAY_SPEC}" \
    --partition=cpu-cdbrm --job-name=apes-fem-nosm-atlas \
    --output="${LOG_DIR}/slurm_%A_%a.out" --error="${LOG_DIR}/slurm_%A_%a.err" \
    apes_submit_gpa_atlas.slurm)
echo "atlas array: ${ATLAS_ID}"
W1_ID=$(sbatch --parsable --export=ALL --partition=cpu-cdbrm \
    --job-name=apes-fem-nosm-watch1 \
    --output="${LOG_DIR}/watcher1_%j.out" --error="${LOG_DIR}/watcher1_%j.err" \
    apes_submit_watcher1.slurm)
echo "watcher1:    ${W1_ID}"
