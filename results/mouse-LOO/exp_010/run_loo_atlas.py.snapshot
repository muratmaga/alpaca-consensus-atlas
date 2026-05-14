#!/usr/bin/env python3
"""Leave-one-out consensus atlas builder for the mouse 62-strain dataset.

Per-task contract:
  EXPERIMENT_ID env var (1..62, zero-padded by the SLURM submit script)
  selects which specimen is HELD OUT.

  Bootstrap reference for the iteration = the next specimen in the rotation
  (cyclic): if held-out is i, bootstrap is ((i mod 62) + 1).

  The consensus is built from the 61 remaining specimens via a temp dir of
  symlinks; the held-out specimen never enters buildConsensusAtlas, so it
  is a genuine out-of-sample case.

Outputs (under EXP_ROOT/exp_<ID>/):
  consensus_atlas.ply        — LOO consensus
  consensus_atlas_iter*.ply  — per-iteration snapshots
  reference_smoothed.ply     — bootstrap reference after pre-smoothing
  reference.txt              — bootstrap filename
  heldout.txt                — held-out specimen filename
  gpa_atlas.log              — per-task log

Run via SLURM array job (see mouse_submit_loo_atlas.slurm).
"""
import json
import os
import subprocess
import sys
import time
import traceback
import types

ALPACA_DIR   = "/data/hps/home/amaga/magalab/user/amaga/ALPACA"
_MOUSE_DIR   = os.path.join(ALPACA_DIR, "Mouse_Models")

MODELS_DIR   = os.environ.get("MODELS_DIR",   os.path.join(_MOUSE_DIR, "Models"))
EXP_ROOT     = os.environ.get("EXP_ROOT",     os.path.join(ALPACA_DIR, "mouse-LOO"))
REFS_FILE    = os.environ.get("REFS_FILE",    os.path.join(MODELS_DIR, "mouse_references.json"))
FLAGS_DIR    = os.environ.get("FLAGS_DIR",    os.path.join(EXP_ROOT, "flags"))
ALPACA_PY    = os.path.join(ALPACA_DIR, "SlicerMorph", "ALPACA", "ALPACA.py")
ALPACA_PKG   = os.path.join(ALPACA_DIR, "SlicerMorph", "ALPACA")
SWEEP_DIR    = os.path.join(ALPACA_DIR, "sweep")
MOCK_EXT_DIR = os.path.join(ALPACA_DIR, "gpa-atlas-experiment")

EXPERIMENT_ID = os.environ.get("EXPERIMENT_ID")
if not EXPERIMENT_ID:
    print("EXPERIMENT_ID env var is required", file=sys.stderr)
    sys.exit(2)

EXP_DIR = os.path.join(EXP_ROOT, f"exp_{EXPERIMENT_ID}")
os.makedirs(EXP_DIR, exist_ok=True)
os.makedirs(FLAGS_DIR, exist_ok=True)

# Per-experiment symlink farm with 61 specimens (excluding held-out).
LOO_MODELS_DIR = os.path.join(EXP_DIR, "models_loo")
os.makedirs(LOO_MODELS_DIR, exist_ok=True)

# ── Stub out macOS-only `xattr` calls inside ALPACA.py (no-op on Linux) ──────
_real_run = subprocess.run
def _safe_run(args, *a, **kw):
    if isinstance(args, (list, tuple)) and args and args[0] == "xattr":
        return subprocess.CompletedProcess(args=list(args), returncode=0, stdout=b"", stderr=b"")
    return _real_run(args, *a, **kw)
subprocess.run = _safe_run

# ── Per-task log ─────────────────────────────────────────────────────────────
LOG_PATH = os.path.join(EXP_DIR, "gpa_atlas.log")
_fh = open(LOG_PATH, "w", buffering=1)

def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    _fh.write(line + "\n")
    _fh.flush()

def main():
    log("=" * 60)
    log(f"LOO consensus atlas — exp_{EXPERIMENT_ID} (mouse strains)")
    log(f"host        : {os.uname().nodename}")
    log(f"slurm job   : {os.environ.get('SLURM_JOB_ID', '<none>')}")
    log(f"slurm task  : {os.environ.get('SLURM_ARRAY_TASK_ID', '<none>')}")
    log(f"python      : {sys.version.split()[0]}")
    log("=" * 60)

    # ── Resolve held-out + bootstrap from references.json ─────────────────
    with open(REFS_FILE) as f:
        refs = json.load(f)
    N = len(refs)
    held_id = f"{int(EXPERIMENT_ID):03d}"
    boot_id = f"{(int(EXPERIMENT_ID) % N) + 1:03d}"
    if held_id not in refs:
        log(f"ERROR: held-out id {held_id} not found in REFS_FILE")
        sys.exit(2)
    heldout_basename   = refs[held_id]
    bootstrap_basename = refs[boot_id]
    bootstrap_path     = os.path.join(MODELS_DIR, bootstrap_basename)
    log(f"held-out    : {heldout_basename} (refs[{held_id}])")
    log(f"bootstrap   : {bootstrap_basename} (refs[{boot_id}])")

    # Persist for downstream inspection
    with open(os.path.join(EXP_DIR, "heldout.txt"), "w") as f:
        f.write(heldout_basename + "\n")
    with open(os.path.join(EXP_DIR, "reference.txt"), "w") as f:
        f.write(bootstrap_basename + "\n")

    # ── Build a per-task symlink farm of 61 specimens (excluding held-out) ─
    # Clear any stale links from a previous attempt.
    for fn in os.listdir(LOO_MODELS_DIR):
        p = os.path.join(LOO_MODELS_DIR, fn)
        if os.path.islink(p) or os.path.isfile(p):
            os.unlink(p)
    n_linked = 0
    for ref_id, fname in refs.items():
        if fname == heldout_basename:
            continue
        src = os.path.join(MODELS_DIR, fname)
        if not os.path.isfile(src):
            log(f"ERROR: source mesh missing: {src}")
            sys.exit(2)
        os.symlink(src, os.path.join(LOO_MODELS_DIR, fname))
        n_linked += 1
    log(f"symlinked   : {n_linked} specimens into {LOO_MODELS_DIR}")
    if n_linked != N - 1:
        log(f"ERROR: expected {N-1} symlinks, got {n_linked}")
        sys.exit(2)

    # ── Mock `qt` before importing ALPACA ─────────────────────────────────
    if "qt" not in sys.modules:
        sys.modules["qt"] = types.ModuleType("qt")

    if ALPACA_PKG not in sys.path:
        sys.path.insert(0, ALPACA_PKG)

    # Install Slicer mock so ALPACA.py imports headlessly.
    sys.path.insert(0, SWEEP_DIR)
    sys.path.insert(0, MOCK_EXT_DIR)
    from slicer_mock import install
    log(f"loading ALPACALogic from {ALPACA_PY}")
    ALPACALogic = install(ALPACA_PY)

    import atlas_mock_extension
    atlas_mock_extension.patch()
    log("hardenTransform extension patched in")

    logic = ALPACALogic()

    params = {
        "projectionFactor":     0.02,
        "pointDensity":         1.0,
        "normalSearchRadius":   2,
        "FPFHNeighbors":        100,
        "FPFHSearchRadius":     5,
        "distanceThreshold":    3.0,
        "maxRANSAC":            100000,
        "ICPDistanceThreshold": 1.5,
        "alpha":                2.0,
        "beta":                 2.0,
        "CPDIterations":        100,
        "CPDTolerance":         0.001,
        "Acceleration":         False,
        "BCPDFolder":           "",
    }

    SMOOTHING_ITERATIONS = int(os.environ.get("SMOOTHING_ITERATIONS", "0"))

    log(f"models dir  : {LOO_MODELS_DIR}  ({n_linked} specimens, held-out excluded)")
    log(f"output dir  : {EXP_DIR}")
    log(f"iterations  : 5")
    log(f"spacingFactor: 0.02")
    log(f"final smoothing : {SMOOTHING_ITERATIONS} Taubin iters")

    t0 = time.time()
    result = logic.buildConsensusAtlas(
        modelsDir=LOO_MODELS_DIR,
        outputDir=EXP_DIR,
        spacingFactor=0.02,
        parameterDictionary=params,
        iterations=5,
        useScaling=True,
        userReferencePath=bootstrap_path,
        smoothingIterations=SMOOTHING_ITERATIONS,
        outlierRejectFactor=3.0,
        progressCallback=log,
    )
    elapsed = time.time() - t0
    log(f"buildConsensusAtlas done in {elapsed/60:.1f} min → {result}")

    flag_path = os.path.join(FLAGS_DIR, f"{EXPERIMENT_ID}.done")
    open(flag_path, "w").close()
    log(f"Flag written: {flag_path}")
    log(f"SUCCESS in {elapsed/60:.1f} min → {result}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        log(f"ERROR: {exc}")
        _fh.write(traceback.format_exc())
        _fh.flush()
        _fh.close()
        sys.exit(1)
    finally:
        if not _fh.closed:
            _fh.close()
