#!/usr/bin/env python3
"""GPA-style unbiased consensus atlas — random reference + TPS warp iterations.

For great ape skulls (81 specimens). Adapted from mouse pipeline.

Run via SLURM array job (see apes_submit_gpa_atlas.slurm).
Per-task contract:
  EXPERIMENT_ID env var picks the row from apes_references.json (1-indexed).
  Outputs land in /data/hps/home/amaga/magalab/user/amaga/ALPACA/apes/gpa_results/exp_<ID>/.
"""
import json
import os
import subprocess
import sys
import time
import traceback
import types

ALPACA_DIR   = "/data/hps/home/amaga/magalab/user/amaga/ALPACA"
_APES_DIR    = os.path.join(ALPACA_DIR, "apes")
_DS_DIR      = os.path.join(_APES_DIR, "Models_ds")   # downsampled models — default for all runs

MODELS_DIR   = os.environ.get("MODELS_DIR",   _DS_DIR)
EXP_ROOT     = os.environ.get("EXP_ROOT",     os.path.join(_APES_DIR, "gpa_results"))
REFS_FILE    = os.environ.get("REFS_FILE",    os.path.join(_DS_DIR, "apes_references.json"))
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
    log(f"GPA consensus atlas — exp_{EXPERIMENT_ID} (great apes)")
    log(f"host        : {os.uname().nodename}")
    log(f"slurm job   : {os.environ.get('SLURM_JOB_ID', '<none>')}")
    log(f"slurm task  : {os.environ.get('SLURM_ARRAY_TASK_ID', '<none>')}")
    log(f"python      : {sys.version.split()[0]}")
    log("=" * 60)

    # ── Load chosen reference for this task ──
    with open(REFS_FILE) as f:
        refs = json.load(f)
    reference_basename = refs[EXPERIMENT_ID]
    reference_path     = os.path.join(MODELS_DIR, reference_basename)
    log(f"reference   : {reference_basename}")

    # Persist the reference name for downstream inspection
    with open(os.path.join(EXP_DIR, "reference.txt"), "w") as f:
        f.write(reference_basename + "\n")

    # ── Mock `qt` before importing ALPACA ────────────────────────────────
    # widget_mixin.py imports `qt` at module level; we only use ALPACALogic
    # so a no-op module is sufficient.
    if "qt" not in sys.modules:
        sys.modules["qt"] = types.ModuleType("qt")

    # ── ALPACA package directory must be on sys.path so that
    #    `from Templates.X import Y` inside ALPACA.py resolves correctly.
    if ALPACA_PKG not in sys.path:
        sys.path.insert(0, ALPACA_PKG)

    # ── Install Slicer mock so ALPACA.py imports headlessly ──
    sys.path.insert(0, SWEEP_DIR)         # slicer_mock lives here
    sys.path.insert(0, MOCK_EXT_DIR)      # atlas_mock_extension lives here
    from slicer_mock import install
    log(f"loading ALPACALogic from {ALPACA_PY}")
    ALPACALogic = install(ALPACA_PY)

    # Patch in a working hardenTransform so buildConsensusAtlas's
    # mid-iteration alignment actually mutates each specimen's polydata.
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

    # Number of Taubin smoothing iterations applied to the FINAL consensus
    # atlas only (the initial reference smoothing is separate). Default 100.
    # Set SMOOTHING_ITERATIONS=0 to disable final smoothing (e.g. when
    # diagnosing whether smoothing is erasing the warp's per-vertex work).
    SMOOTHING_ITERATIONS = int(os.environ.get("SMOOTHING_ITERATIONS", "100"))

    log(f"models dir  : {MODELS_DIR}")
    log(f"output dir  : {EXP_DIR}")
    log(f"iterations  : 5")
    log(f"spacingFactor: 0.02")
    log(f"final smoothing : {SMOOTHING_ITERATIONS} Taubin iters")
    log(f"BCPD        : disabled (Acceleration=False)")

    t0 = time.time()
    result = logic.buildConsensusAtlas(
        modelsDir=MODELS_DIR,
        outputDir=EXP_DIR,
        spacingFactor=0.02,
        parameterDictionary=params,
        iterations=5,
        useScaling=True,
        userReferencePath=reference_path,
        smoothingIterations=SMOOTHING_ITERATIONS,
        outlierRejectFactor=3.0,
        progressCallback=log,
    )
    elapsed = time.time() - t0
    log(f"buildConsensusAtlas done in {elapsed/60:.1f} min → {result}")

    # ALPACA's vtkPLYWriter in Slicer Python already writes output PLYs in LPS
    # with the SPACE=LPS header. No post-processing flip is needed — adding one
    # corrupts the coordinates.

    # Write watcher flag so the pipeline watcher knows this exp is done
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
