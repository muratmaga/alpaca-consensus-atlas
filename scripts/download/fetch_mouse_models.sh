#!/bin/bash
# Fetch the 62 mouse strain PLY meshes from SlicerMorph/Mouse_Models on GitHub.
#
# Source : https://github.com/SlicerMorph/Mouse_Models  (public, no LFS)
# Layout : Models/*.ply  — 62 files, plain blob storage
# Target : Final_Set/models/mouse/Models/
#
# Idempotent: if every filename listed in mouse_references.json already
# exists in the target, the script exits without re-cloning.
set -euo pipefail

REPO_URL="https://github.com/SlicerMorph/Mouse_Models.git"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FINAL_SET_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
TARGET_DIR="${FINAL_SET_DIR}/models/mouse/Models"
REFS_FILE="${FINAL_SET_DIR}/models/mouse/mouse_references.json"

mkdir -p "${TARGET_DIR}"

if [ ! -f "${REFS_FILE}" ]; then
    echo "ERROR: missing ${REFS_FILE}" >&2
    exit 1
fi

# Already-present check
missing=$(python3 - "${REFS_FILE}" "${TARGET_DIR}" <<'PY'
import json, os, sys
refs = json.load(open(sys.argv[1]))
expected = set(refs.values())
present = {f for f in os.listdir(sys.argv[2]) if f.endswith(".ply")}
print(len(expected - present))
PY
)
if [ "${missing}" = "0" ]; then
    echo "Mouse models already complete (62/62 PLYs present at ${TARGET_DIR}). Skipping."
    exit 0
fi
echo "Mouse models: ${missing} PLYs missing — fetching from ${REPO_URL}"

TMP=$(mktemp -d -t mouse_models_XXXXXX)
trap 'rm -rf "${TMP}"' EXIT

echo "  shallow-cloning into ${TMP}/Mouse_Models ..."
git clone --depth 1 --quiet "${REPO_URL}" "${TMP}/Mouse_Models"

src="${TMP}/Mouse_Models/Models"
if [ ! -d "${src}" ]; then
    echo "ERROR: ${src} not found in clone" >&2
    exit 1
fi

echo "  copying ${TARGET_DIR}/"
cp -n "${src}"/*.ply "${TARGET_DIR}/"

# Verify
python3 - "${REFS_FILE}" "${TARGET_DIR}" <<'PY'
import json, os, sys
refs = json.load(open(sys.argv[1]))
expected = set(refs.values())
present = {f for f in os.listdir(sys.argv[2]) if f.endswith(".ply")}
missing = sorted(expected - present)
extra   = sorted(present - expected)
print(f"  PLYs in target: {len(present)}  expected: {len(expected)}")
if missing:
    print(f"  MISSING ({len(missing)}): {missing[:5]}{'...' if len(missing)>5 else ''}")
    sys.exit(2)
if extra:
    print(f"  unexpected ({len(extra)}): {extra[:5]}{'...' if len(extra)>5 else ''}  (kept in place)")
print("  OK — all 62 mouse PLYs present and accounted for.")
PY
