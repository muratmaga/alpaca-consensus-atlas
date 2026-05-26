#!/bin/bash
# Fetch both mouse and ape model PLYs from their public sources.
# Wraps:  fetch_mouse_models.sh + fetch_apes_models.sh
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bash "${SCRIPT_DIR}/fetch_mouse_models.sh"
echo
bash "${SCRIPT_DIR}/fetch_apes_models.sh"
