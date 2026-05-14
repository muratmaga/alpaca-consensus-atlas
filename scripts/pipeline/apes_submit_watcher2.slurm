#!/bin/bash
#SBATCH --job-name=apes-watcher2
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=48:00:00
#SBATCH --output=/tmp/apes_%j.out
#SBATCH --error=/tmp/apes_%j.err

# Watcher 2: polls for all N_REFS *.pcd_done flags + compare.done.
# When complete, submits analysis array + report.
#
# Same env vars as Watcher 1.

set -euo pipefail

echo "[$(date)] Watcher2 started — waiting for ${N_REFS} PCD jobs + comparison"
echo "EXP_ROOT  : ${EXP_ROOT}"
echo "FLAGS_DIR : ${FLAGS_DIR}"

while true; do
    n_pcd=$(find "${FLAGS_DIR}" -maxdepth 1 -name "*.pcd_done" 2>/dev/null | wc -l)
    n_cmp=$(find "${FLAGS_DIR}" -maxdepth 1 -name "compare.done" 2>/dev/null | wc -l)
    echo "[$(date)] PCD: ${n_pcd}/${N_REFS}  Compare: ${n_cmp}/1"

    if [ "${n_pcd}" -ge "${N_REFS}" ] && [ "${n_cmp}" -ge 1 ]; then
        echo "[$(date)] All jobs complete — launching analysis and report"

        cd "${APES_DIR}"
        export MODELS_DIR EXP_ROOT FLAGS_DIR REFS_FILE LOG_DIR

        # Analysis array (convergence + specimen fit per ref)
        ANA_ID=$(sbatch --parsable \
            --export=ALL \
            --array="1-${N_REFS}" \
            --output="${LOG_DIR}/analyze_%A_%a.out" \
            --error="${LOG_DIR}/analyze_%A_%a.err" \
            apes_submit_analyze.slurm)
        echo "[$(date)] Submitted analysis array: ${ANA_ID}"

        # Report (runs after analysis — use SLURM dependency)
        sbatch \
            --export=ALL \
            --dependency="afterok:${ANA_ID}" \
            --output="${LOG_DIR}/report_%j.out" \
            --error="${LOG_DIR}/report_%j.err" \
            apes_submit_report.slurm
        echo "[$(date)] Submitted report (after ${ANA_ID})"

        exit 0
    fi

    sleep 300
done
