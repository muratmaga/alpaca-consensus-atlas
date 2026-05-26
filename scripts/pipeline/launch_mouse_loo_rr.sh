#!/bin/bash
# Mouse round-robin leave-one-out: every (held-out, bootstrap) combination.
#
# Each SLURM task builds a 61-specimen LOO consensus atlas with the chosen
# bootstrap, then extracts 62 PCDs against it. Total: 62 * 61 = 3782 tasks.
#
# Idempotent: tasks whose done-flag already exists short-circuit immediately,
# so failed-and-resubmitted runs only redo the missing tasks.
#
# Partition: cpu-core (general pool).
set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
APES_DIR="${ALPACA_DIR}/apes"

MODELS_DIR="${ALPACA_DIR}/Mouse_Models/Models"
EXP_ROOT="${ALPACA_DIR}/mouse-LOO-RR"
REFS_FILE="${MODELS_DIR}/mouse_references.json"
FLAGS_DIR="${EXP_ROOT}/flags"
LOG_DIR="${EXP_ROOT}/slurm_logs"
PAIR_MANIFEST="${EXP_ROOT}/pair_manifest.tsv"
N_TASKS=3782   # 62 * 61

mkdir -p "${EXP_ROOT}" "${FLAGS_DIR}" "${LOG_DIR}"

echo "========================================"
echo "Mouse round-robin LOO (cpu-core)"
echo "EXP_ROOT      : ${EXP_ROOT}"
echo "PAIR_MANIFEST : ${PAIR_MANIFEST}"
echo "N_TASKS       : ${N_TASKS}"
echo "========================================"

# Generate the pair manifest if missing.
if [ ! -f "${PAIR_MANIFEST}" ]; then
    echo "Generating pair manifest..."
    EXP_ROOT="${EXP_ROOT}" REFS_FILE="${REFS_FILE}" \
        python3 "${APES_DIR}/mouse_generate_loo_rr_pairs.py"
fi
[ -f "${PAIR_MANIFEST}" ] || { echo "ERROR: ${PAIR_MANIFEST} missing"; exit 1; }
n_rows=$(($(wc -l < "${PAIR_MANIFEST}") - 1))
[ "${n_rows}" -eq "${N_TASKS}" ] || { echo "ERROR: manifest has ${n_rows} rows, expected ${N_TASKS}"; exit 1; }
echo "Manifest OK: ${n_rows} pairs"

# Already-done count (idempotent resubmit support)
done_so_far=$(ls "${FLAGS_DIR}" 2>/dev/null | wc -l)
echo "Already-done flags: ${done_so_far}/${N_TASKS}"

export MODELS_DIR EXP_ROOT REFS_FILE FLAGS_DIR PAIR_MANIFEST APES_DIR LOG_DIR

cd "${APES_DIR}"

ARRAY_ID=$(sbatch --parsable \
    --export=ALL \
    --array="1-${N_TASKS}" \
    --output="${LOG_DIR}/loo_rr_%A_%a.out" \
    --error="${LOG_DIR}/loo_rr_%A_%a.err" \
    mouse_submit_loo_rr_atlas.slurm)
echo "Submitted round-robin LOO array: ${ARRAY_ID}"
echo
echo "Monitor progress:"
echo "  ssh amaga@hpc 'ls ${FLAGS_DIR} | wc -l'   # done count"
echo "  squeue -u amaga -o '%.10i %.10P %.22j %.2t %.10M %R' | head"
echo "Pull when done:"
echo "  rsync -av --exclude='models_loo' --exclude='consensus_atlas_iter*.ply' \\"
echo "      amaga@hpc:${EXP_ROOT}/  \\"
echo "      /home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-LOO-RR/"
