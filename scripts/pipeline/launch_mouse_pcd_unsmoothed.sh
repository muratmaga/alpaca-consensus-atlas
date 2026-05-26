#!/bin/bash
# Mouse: extract PCDs against the RAW unsmoothed specimen PLY as the
# matchingPCD template (the actual geomorphTab Templates behaviour).
#
# Writes to mouse-consensus-pipeline/exp_NNN/pcd_unsmoothed/, leaving the
# existing exp_NNN/pcd/ (consensus_atlas template) and exp_NNN/pcd_raw/
# (= mouse-fixed-reference/pcd, = reference_smoothed template) untouched.
#
# Partition: cpu-core (general pool) — all 62 tasks submitted as a single
# array so they run concurrently.
set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

N_REFS=62
MODELS_DIR="${ALPACA_DIR}/Mouse_Models/Models"
EXP_ROOT="${ALPACA_DIR}/mouse-consensus-pipeline"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs_unsmoothed"

TEMPLATE_FILE="raw_reference.ply"
PCD_SUBDIR="pcd_unsmoothed"
FLAG_SUFFIX="pcd_unsmoothed_done"

mkdir -p "${LOG_DIR}" "${FLAGS_DIR}"

echo "=========================================="
echo "Mouse PCD vs raw unsmoothed reference (cpu-core, concurrent ${N_REFS}-task array)"
echo "EXP_ROOT  : ${EXP_ROOT}"
echo "PCD_SUBDIR: ${PCD_SUBDIR}"
echo "TEMPLATE  : ${TEMPLATE_FILE}  (created per-exp as a symlink to MODELS_DIR/<bootstrap>.ply)"
echo "=========================================="

# Stage 1: per-exp symlink to the raw PLY of that exp's bootstrap reference.
# Each exp_NNN/reference.txt names that exp's bootstrap-reference filename.
for d in "${EXP_ROOT}"/exp_*; do
    [ -d "$d" ] || continue
    ref_fname=$(cat "${d}/reference.txt")
    target="${MODELS_DIR}/${ref_fname}"
    link="${d}/${TEMPLATE_FILE}"
    [ -f "${target}" ] || { echo "ERROR: missing ${target}"; exit 1; }
    [ -L "${link}" ] && rm "${link}"
    ln -s "${target}" "${link}"
done
echo "  staged ${N_REFS} raw_reference.ply symlinks"

export MODELS_DIR EXP_ROOT FLAGS_DIR LOG_DIR
export TEMPLATE_FILE PCD_SUBDIR FLAG_SUFFIX

cd "${APES_DIR}"

PCD_ID=$(sbatch --parsable \
    --export=ALL,TEMPLATE_FILE=raw_reference.ply,PCD_SUBDIR=pcd_unsmoothed,FLAG_SUFFIX=pcd_unsmoothed_done \
    --array="1-${N_REFS}" \
    --partition=cpu-core \
    --job-name=mouse-pcd-unsmoothed \
    --output="${LOG_DIR}/pcd_unsm_%A_%a.out" \
    --error="${LOG_DIR}/pcd_unsm_%A_%a.err" \
    apes_submit_pcd.slurm)
echo "Submitted PCD array: ${PCD_ID}"
echo "Pull when done: rsync -av amaga@hpc:${EXP_ROOT}/ \\"
echo "    /home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline/"
