#!/bin/bash
#SBATCH --job-name=mouse-loo-watcher
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=24:00:00
#SBATCH --output=/tmp/loo_watcher_%j.out
#SBATCH --error=/tmp/loo_watcher_%j.err

# LOO watcher: polls for all N_REFS LOO-atlas *.done flags. When the atlas
# stage is complete, submits TWO PCD arrays so every exp_NNN/ gets both
#     pcd/      — PCDs vs that LOO experiment's consensus_atlas.ply
#     pcd_raw/  — PCDs vs that LOO experiment's reference_smoothed.ply
# Each PCD array runs all N_REFS = 62 specimens against the chosen template
# (the held-out specimen is intentionally included so it ends up in the
# downstream LOO fit-quality analysis).
#
# Required env vars:
#   N_REFS       — number of LOO experiments (62 for mouse)
#   EXP_ROOT     — output root (e.g. mouse-LOO)
#   FLAGS_DIR    — where atlas .done flags land
#   MODELS_DIR   — full mouse Models dir (62 specimens; not the symlink farm)
#   REFS_FILE    — mouse_references.json
#   LOG_DIR      — slurm logs
#   APES_DIR     — directory with apes_submit_pcd.slurm (shared template)

set -euo pipefail

echo "[$(date)] LOO Watcher started — waiting for ${N_REFS} atlas jobs"
echo "EXP_ROOT  : ${EXP_ROOT}"
echo "FLAGS_DIR : ${FLAGS_DIR}"

while true; do
    n=$(find "${FLAGS_DIR}" -maxdepth 1 -name "*.done" 2>/dev/null | wc -l)
    echo "[$(date)] ${n}/${N_REFS} LOO atlas jobs done"

    if [ "${n}" -ge "${N_REFS}" ]; then
        echo "[$(date)] All ${N_REFS} LOO atlases complete — submitting PCD arrays"

        cd "${APES_DIR}"
        export MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR

        # --- PCD vs consensus_atlas.ply → pcd/
        PCD_B_ID=$(sbatch --parsable \
            --export=ALL,TEMPLATE_FILE=consensus_atlas.ply,PCD_SUBDIR=pcd,FLAG_SUFFIX=pcd_done \
            --array="1-${N_REFS}" \
            --partition=cpu-core \
            --job-name=mouse-loo-pcd-consensus \
            --output="${LOG_DIR}/pcd_consensus_%A_%a.out" \
            --error="${LOG_DIR}/pcd_consensus_%A_%a.err" \
            apes_submit_pcd.slurm)
        echo "[$(date)] Submitted PCD-consensus array: ${PCD_B_ID}"

        # --- PCD vs reference_smoothed.ply → pcd_raw/
        PCD_A_ID=$(sbatch --parsable \
            --export=ALL,TEMPLATE_FILE=reference_smoothed.ply,PCD_SUBDIR=pcd_raw,FLAG_SUFFIX=pcd_raw_done \
            --array="1-${N_REFS}" \
            --partition=cpu-core \
            --job-name=mouse-loo-pcd-raw \
            --output="${LOG_DIR}/pcd_raw_%A_%a.out" \
            --error="${LOG_DIR}/pcd_raw_%A_%a.err" \
            apes_submit_pcd.slurm)
        echo "[$(date)] Submitted PCD-raw array      : ${PCD_A_ID}"

        echo "[$(date)] Watcher done."
        exit 0
    fi

    sleep 300
done
