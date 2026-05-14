#!/bin/bash
#SBATCH --job-name=report
#SBATCH --partition=cpu-core
#SBATCH --account=cdbrm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/tmp/report_%j.out
#SBATCH --error=/tmp/report_%j.err

# Required env vars:
#   EXP_ROOT             — result tree to report on
#   LOG_DIR              — slurm logs
# Optional:
#   REPORT_PREFIX        — "apes" (default) or "mouse"; selects which
#                          {prefix}_report.py / _cs_pd_analysis.py /
#                          _rv_analysis.py scripts run.
#   SPECIES_CSV          — filename → species/strain map. Defaults to
#                          apes Models_ds/species_map.csv if unset.

set -euo pipefail

ALPACA_DIR=/data/hps/home/amaga/magalab/user/amaga/ALPACA
REPORT_PREFIX="${REPORT_PREFIX:-apes}"
SPECIES_CSV="${SPECIES_CSV:-${ALPACA_DIR}/apes/Models_ds/species_map.csv}"
export EXP_ROOT SPECIES_CSV

REPORT="${EXP_ROOT}/report"
mkdir -p "${REPORT}"

echo "Node: $(hostname)  Date: $(date)"
echo "EXP_ROOT      : ${EXP_ROOT}"
echo "REPORT_PREFIX : ${REPORT_PREFIX}"
echo "SPECIES_CSV   : ${SPECIES_CSV}"

PYTHON="${ALPACA_DIR}/SlicerPython"

for script in "${REPORT_PREFIX}_report.py" \
              "${REPORT_PREFIX}_cs_pd_analysis.py" \
              "${REPORT_PREFIX}_rv_analysis.py"; do
    echo "--- Running ${script} ---"
    bash "${PYTHON}" "${ALPACA_DIR}/apes/${script}"
done

echo "All reports done: $(date)"
echo "Output in ${REPORT}/"
