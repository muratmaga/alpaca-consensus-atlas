#!/bin/bash
#SBATCH --job-name=apes-watcher1
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=48:00:00
#SBATCH --output=/tmp/apes_%j.out
#SBATCH --error=/tmp/apes_%j.err

# Watcher 1: polls for all N_REFS atlas *.done flags.
# When complete, submits PCD array + atlas comparison + Watcher 2.
#
# Required env vars:
#   N_REFS       – number of references in this run (5 for test, 81 for full)
#   EXP_ROOT     – output root
#   FLAGS_DIR    – where flag files live
#   MODELS_DIR   – model directory for PCD
#   REFS_FILE    – apes_references.json path
#   LOG_DIR      – SLURM log directory
#   APES_DIR     – directory containing apes_submit_*.slurm scripts

set -euo pipefail

echo "[$(date)] Watcher1 started — waiting for ${N_REFS} atlas jobs"
echo "EXP_ROOT  : ${EXP_ROOT}"
echo "FLAGS_DIR : ${FLAGS_DIR}"

while true; do
    n=$(find "${FLAGS_DIR}" -maxdepth 1 -name "*.done" 2>/dev/null | wc -l)
    echo "[$(date)] ${n}/${N_REFS} atlas jobs done"

    if [ "${n}" -ge "${N_REFS}" ]; then
        echo "[$(date)] All ${N_REFS} atlas jobs complete — launching next stages"

        cd "${APES_DIR}"

        # Export all env vars needed by child jobs
        export MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR

        # PCD extraction array (one task per ref)
        PCD_ID=$(sbatch --parsable \
            --export=ALL \
            --array="1-${N_REFS}" \
            --output="${LOG_DIR}/pcd_%A_%a.out" \
            --error="${LOG_DIR}/pcd_%A_%a.err" \
            apes_submit_pcd.slurm)
        echo "[$(date)] Submitted PCD array: ${PCD_ID}"

        # Atlas pairwise comparison (single job)
        CMP_ID=$(sbatch --parsable \
            --export=ALL \
            --output="${LOG_DIR}/compare_ds_%j.out" \
            --error="${LOG_DIR}/compare_ds_%j.err" \
            apes_submit_compare_atlases_downsampled.slurm)
        echo "[$(date)] Submitted comparison: ${CMP_ID}"

        # Watcher 2 — waits for PCD + compare, then submits analysis
        sbatch \
            --export=ALL \
            --output="${LOG_DIR}/watcher2_%j.out" \
            --error="${LOG_DIR}/watcher2_%j.err" \
            apes_submit_watcher2.slurm
        echo "[$(date)] Submitted Watcher2"

        exit 0
    fi

    sleep 300
done
