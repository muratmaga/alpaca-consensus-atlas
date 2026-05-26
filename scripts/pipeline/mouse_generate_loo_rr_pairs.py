#!/usr/bin/env python3
"""Generate the (held-out, bootstrap) pair manifest for the mouse round-robin LOO.

For every ordered pair (i, j) with i != j, emit one row:
    TASK_ID  H_ID  B_ID  HELDOUT_FILE  BOOTSTRAP_FILE

Total rows = N * (N - 1) where N = number of reference specimens (62 for mouse).
TASK_ID is sequential 1..N*(N-1) and is what the SLURM array task uses to find
its assigned pair.

Output: ${EXP_ROOT:-mouse-LOO-RR}/pair_manifest.tsv
"""
import json
import os
import sys

REFS_FILE = os.environ.get(
    "REFS_FILE",
    "/home/maga/Desktop/gpa-experiments/Final_Set/models/mouse/mouse_references.json",
)
EXP_ROOT = os.environ.get(
    "EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-LOO-RR",
)

os.makedirs(EXP_ROOT, exist_ok=True)
manifest_path = os.path.join(EXP_ROOT, "pair_manifest.tsv")

with open(REFS_FILE) as f:
    refs = json.load(f)
ids = sorted(refs.keys())  # zero-padded "001" .. "0NN"
N = len(ids)
print(f"N = {N} specimens")

rows = []
task_id = 0
for h_id in ids:
    heldout_file = refs[h_id]
    for b_id in ids:
        if b_id == h_id:
            continue
        bootstrap_file = refs[b_id]
        task_id += 1
        rows.append((task_id, h_id, b_id, heldout_file, bootstrap_file))

assert task_id == N * (N - 1), f"expected {N*(N-1)} pairs, got {task_id}"
print(f"Generated {task_id} (held-out, bootstrap) pairs")

with open(manifest_path, "w") as f:
    f.write("TASK_ID\tH_ID\tB_ID\tHELDOUT_FILE\tBOOTSTRAP_FILE\n")
    for r in rows:
        f.write("\t".join(str(x) for x in r) + "\n")

print(f"Wrote {manifest_path}")
print(f"First 3 rows:")
for r in rows[:3]:
    print("  " + "\t".join(str(x) for x in r))
print(f"Last 3 rows:")
for r in rows[-3:]:
    print("  " + "\t".join(str(x) for x in r))
