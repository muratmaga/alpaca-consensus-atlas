#!/usr/bin/env python3
"""Pick 10 distinct reference specimens for the GPA-atlas array job.

Excludes SF.ply and PWD.ply (per user instruction). Pure-random per-job
sampling per user choice — but all 10 picks are guaranteed distinct.

Run on the login node before sbatch:
    python3 pick_references.py

Writes gpa-atlas-experiment/references.json mapping "001".."010" to basenames.
"""
import json
import os
import random
import sys

ALPACA_DIR  = "/data/hps/home/amaga/magalab/user/amaga/ALPACA"
MODELS_DIR  = os.path.join(ALPACA_DIR, "Mouse_Models", "Models")
OUT_PATH    = os.path.join(ALPACA_DIR, "gpa-atlas-experiment", "references.json")
# SF, PWD: per user instruction.
# B6FVBF1, MRL_MPJ: proved bad as REFERENCES on 2026-05-06 (job 6943555_2 and _7
#   both died with "Iteration 1: only 0 specimens aligned" after every source
#   triggered ITK FPFH errors against these two reference meshes).
EXCLUDE     = {"SF.ply", "PWD.ply", "B6FVBF1.ply", "MRL_MPJ.ply"}
N_RUNS      = 10

candidates = sorted(
    f for f in os.listdir(MODELS_DIR)
    if f.endswith(".ply") and f not in EXCLUDE
)
print(f"Eligible candidates ({len(candidates)}): excludes {sorted(EXCLUDE)}")

if len(candidates) < N_RUNS:
    print(f"Need {N_RUNS} candidates, found {len(candidates)}", file=sys.stderr)
    sys.exit(1)

# os.urandom-seeded PRNG for non-reproducible sampling, no replacement
rng = random.Random(os.urandom(16))
chosen = rng.sample(candidates, N_RUNS)

mapping = {f"{i+1:03d}": name for i, name in enumerate(chosen)}

os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
with open(OUT_PATH, "w") as f:
    json.dump(mapping, f, indent=2)

print(f"\nWrote {OUT_PATH}:")
for k, v in mapping.items():
    print(f"  exp_{k} → {v}")
