#!/bin/bash
# Launch the full apes GPA pipeline on the HPC.
#
# Usage:
#   ./launch_apes_pipeline.sh --test     # 5 random refs, downsampled models
#   ./launch_apes_pipeline.sh --full     # all 81 refs, downsampled models
#
# Run this FROM the HPC (ssh amaga@login-1.hpc) after scp-ing the scripts.
# The script submits: atlas array → watcher1 → pcd array + compare → watcher2 → analyze + report

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

# ── Parse argument ─────────────────────────────────────────────────────────────
MODE="${1:-}"
if [[ "${MODE}" != "--test" && "${MODE}" != "--full" ]]; then
    echo "Usage: $0 --test | --full"
    exit 1
fi

# ── Configuration ──────────────────────────────────────────────────────────────
if [[ "${MODE}" == "--test" ]]; then
    # 5 random refs from the 81 (fixed seed for reproducibility: IDs 10,25,42,60,75)
    N_REFS=5
    MODELS_DIR="${APES_DIR}/Models_ds_test"   # 5-specimen subset
    EXP_ROOT="${APES_DIR}/gpa_results_test"
    REFS_FILE="${APES_DIR}/Models_ds_test/apes_references.json"
    ARRAY_SPEC="1-5"

else
    N_REFS=81
    MODELS_DIR="${APES_DIR}/Models_ds"      # downsampled models
    EXP_ROOT="${APES_DIR}/gpa_results"
    REFS_FILE="${APES_DIR}/Models_ds/apes_references.json"
    ARRAY_SPEC="1-81"
fi

FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"

mkdir -p "${EXP_ROOT}" "${FLAGS_DIR}" "${LOG_DIR}"

echo "========================================"
echo "Apes GPA Pipeline — ${MODE}"
echo "N_REFS     : ${N_REFS}"
echo "MODELS_DIR : ${MODELS_DIR}"
echo "EXP_ROOT   : ${EXP_ROOT}"
echo "REFS_FILE  : ${REFS_FILE}"
echo "========================================"

# Export all env vars so child sbatch calls inherit them
export N_REFS MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR APES_DIR

cd "${APES_DIR}"

# ── Submit atlas array ────────────────────────────────────────────────────────
ATLAS_ID=$(sbatch --parsable \
    --export=ALL \
    --array="${ARRAY_SPEC}" \
    --output="${LOG_DIR}/slurm_%A_%a.out" \
    --error="${LOG_DIR}/slurm_%A_%a.err" \
    apes_submit_gpa_atlas.slurm)
echo "Submitted atlas array: ${ATLAS_ID}"

# ── Submit Watcher 1 (depends on atlas finishing, watches via flags not SLURM) ─
W1_ID=$(sbatch --parsable \
    --export=ALL \
    --output="${LOG_DIR}/watcher1_%j.out" \
    --error="${LOG_DIR}/watcher1_%j.err" \
    apes_submit_watcher1.slurm)
echo "Submitted Watcher1   : ${W1_ID}"

echo ""
echo "Pipeline launched. Monitor with:"
echo "  squeue -u \${USER}"
echo "  tail -f ${LOG_DIR}/watcher1_*.out"
echo ""
echo "Full chain: atlas → watcher1 → pcd+compare → watcher2 → analyze → report"
echo "Results in: ${EXP_ROOT}/report/"
