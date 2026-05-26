#!/bin/bash
# Fetch the 81 downsampled ape skull PLY meshes from the public Box share.
#
# Source : Box public share, single archive Models_ds.zip (~1.08 GB)
#          https://app.box.com/s/uwfohnl5ia5lxdoaicmzx1ez146q6tzw
# Target : Final_Set/models/apes/Models_ds/  — 81 PLYs at root
#
# Idempotent: if every filename listed in apes_references.json already
# exists in the target, the script exits without re-downloading.
set -euo pipefail

SHARED_NAME="uwfohnl5ia5lxdoaicmzx1ez146q6tzw"
FILE_ID="f_2234638549843"
DOWNLOAD_URL="https://app.box.com/index.php?rm=box_download_shared_file&shared_name=${SHARED_NAME}&file_id=${FILE_ID}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FINAL_SET_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
TARGET_DIR="${FINAL_SET_DIR}/models/apes/Models_ds"
REFS_FILE="${TARGET_DIR}/apes_references.json"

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
    echo "Apes Models_ds already complete (81/81 PLYs present at ${TARGET_DIR}). Skipping."
    exit 0
fi
echo "Apes models: ${missing} PLYs missing — fetching Models_ds.zip (~1.08 GB) from Box"

TMP=$(mktemp -d -t apes_models_XXXXXX)
trap 'rm -rf "${TMP}"' EXIT

zipfile="${TMP}/Models_ds.zip"
echo "  downloading to ${zipfile} ..."
curl -L --fail --progress-bar -o "${zipfile}" "${DOWNLOAD_URL}"

# Sanity-check size (~1090 MB)
size=$(stat -c%s "${zipfile}" 2>/dev/null || stat -f%z "${zipfile}")
echo "  downloaded ${size} bytes"
if [ "${size}" -lt 1000000000 ]; then
    echo "ERROR: archive smaller than expected (1.08 GB). Aborting." >&2
    exit 1
fi

echo "  unzipping into ${TARGET_DIR}/"
# Box zip might wrap content in a Models_ds/ subdir; we unzip to a staging
# tempdir and then move PLYs flat into the target.
stage="${TMP}/unpacked"
mkdir -p "${stage}"
unzip -q "${zipfile}" -d "${stage}"

# Find all .ply files at any depth and move them flat into TARGET_DIR.
# cp -n preserves any local files already in place.
find "${stage}" -name "*.ply" -exec cp -n {} "${TARGET_DIR}/" \;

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
print("  OK — all 81 ape PLYs present and accounted for.")
PY
