#!/usr/bin/env python3
"""Round-robin LOO per-task runner: build one LOO consensus atlas + extract PCDs.

Per-task contract:
  SLURM_ARRAY_TASK_ID picks one row from pair_manifest.tsv. That row defines
  HELDOUT (the specimen left out of the atlas build) and BOOTSTRAP (the
  specimen used as the iteration's starting reference). All other parameters
  match the consensus pipeline used elsewhere (5 iters, spacingFactor=0.02,
  smoothingIterations=0, smoothReferenceIterations=20 default).

Per-task outputs:
  ${EXP_ROOT}/exp_h${H_ID}_b${B_ID}/
    consensus_atlas.ply          final atlas
    reference_smoothed.ply       Taubin-smoothed bootstrap reference
    pcd/                         62 .mrk.json files (all specimens against atlas)
    heldout.txt                  held-out specimen filename
    reference.txt                bootstrap specimen filename
    gpa_atlas.log                per-task log
  ${EXP_ROOT}/flags/h${H_ID}_b${B_ID}.done   on success

Idempotent: re-running an already-completed task is a no-op (skipped on flag).

For storage economy, per-iteration atlas snapshots (consensus_atlas_iter*.ply)
are deleted after PCD extraction succeeds. consensus_atlas.ply and
reference_smoothed.ply are retained.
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
EXP_ROOT     = os.environ.get("EXP_ROOT",     os.path.join(ALPACA_DIR, "mouse-LOO-RR"))
REFS_FILE    = os.environ.get("REFS_FILE",    os.path.join(MODELS_DIR, "mouse_references.json"))
FLAGS_DIR    = os.environ.get("FLAGS_DIR",    os.path.join(EXP_ROOT, "flags"))
PAIR_MANIFEST = os.environ.get("PAIR_MANIFEST", os.path.join(EXP_ROOT, "pair_manifest.tsv"))
ALPACA_PY    = os.path.join(ALPACA_DIR, "SlicerMorph", "ALPACA", "ALPACA.py")
ALPACA_PKG   = os.path.join(ALPACA_DIR, "SlicerMorph", "ALPACA")
SWEEP_DIR    = os.path.join(ALPACA_DIR, "sweep")
MOCK_EXT_DIR = os.path.join(ALPACA_DIR, "gpa-atlas-experiment")

SMOOTHING_ITERATIONS = int(os.environ.get("SMOOTHING_ITERATIONS", "0"))
PCD_SPACING_FACTOR   = 0.04   # for matchingPCD output (same as production)

# matchingPCD parameters (same as apes_run_pcd.py — keep in sync if those change)
PARAMS_PCD = {
    "projectionFactor":     0.02,
    "pointDensity":         1.0,
    "normalSearchRadius":   2.0,
    "FPFHNeighbors":        100,
    "FPFHSearchRadius":     5.0,
    "distanceThreshold":    3.0,
    "maxRANSAC":            1_000_000,
    "ICPDistanceThreshold": 1.5,
    "alpha":                2.0,
    "beta":                 2.0,
    "CPDIterations":        100,
    "CPDTolerance":         0.001,
    "Acceleration":         False,
    "BCPDFolder":           "",
}
# Atlas-build parameters (same as apes_run_gpa_atlas.py)
PARAMS_ATLAS = {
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

TASK_ID = int(os.environ.get("SLURM_ARRAY_TASK_ID", "1"))


# ── pair lookup ──────────────────────────────────────────────────────────────
def _lookup_pair(task_id):
    with open(PAIR_MANIFEST) as f:
        header = f.readline()  # discard
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if int(parts[0]) == task_id:
                return parts[1], parts[2], parts[3], parts[4]  # H_ID, B_ID, HELDOUT_FILE, BOOTSTRAP_FILE
    raise RuntimeError(f"TASK_ID {task_id} not found in {PAIR_MANIFEST}")


H_ID, B_ID, HELDOUT_FILE, BOOTSTRAP_FILE = _lookup_pair(TASK_ID)
EXP_DIR = os.path.join(EXP_ROOT, f"exp_h{H_ID}_b{B_ID}")
DONE_FLAG = os.path.join(FLAGS_DIR, f"h{H_ID}_b{B_ID}.done")
os.makedirs(EXP_DIR, exist_ok=True)
os.makedirs(FLAGS_DIR, exist_ok=True)

# Idempotent skip
if os.path.isfile(DONE_FLAG):
    print(f"[skip] {DONE_FLAG} already exists — task {TASK_ID} already complete")
    sys.exit(0)


LOG_PATH = os.path.join(EXP_DIR, "gpa_atlas.log")
_fh = open(LOG_PATH, "w", buffering=1)

def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    _fh.write(line + "\n")
    _fh.flush()


# ── Stub xattr (macOS leftover; harmless no-op on linux) ────────────────────
_real_run = subprocess.run
def _safe_run(args, *a, **kw):
    if isinstance(args, (list, tuple)) and args and args[0] == "xattr":
        return subprocess.CompletedProcess(list(args), 0, b"", b"")
    return _real_run(args, *a, **kw)
subprocess.run = _safe_run


def main():
    log("=" * 60)
    log(f"Round-robin LOO atlas + PCD  —  task {TASK_ID}")
    log(f"  H_ID    : {H_ID}  ({HELDOUT_FILE})")
    log(f"  B_ID    : {B_ID}  ({BOOTSTRAP_FILE})")
    log(f"  EXP_DIR : {EXP_DIR}")
    log(f"  host    : {os.uname().nodename}")
    log(f"  slurm   : {os.environ.get('SLURM_JOB_ID','-')} / {TASK_ID}")
    log("=" * 60)

    # Persist pair metadata
    with open(os.path.join(EXP_DIR, "heldout.txt"), "w") as f:
        f.write(HELDOUT_FILE + "\n")
    with open(os.path.join(EXP_DIR, "reference.txt"), "w") as f:
        f.write(BOOTSTRAP_FILE + "\n")

    # ── Build the 61-PLY symlink farm (excluding held-out) ───────────────────
    LOO_MODELS_DIR = os.path.join(EXP_DIR, "models_loo")
    os.makedirs(LOO_MODELS_DIR, exist_ok=True)
    for fn in os.listdir(LOO_MODELS_DIR):
        p = os.path.join(LOO_MODELS_DIR, fn)
        if os.path.islink(p) or os.path.isfile(p):
            os.unlink(p)
    with open(REFS_FILE) as f:
        refs = json.load(f)
    n_linked = 0
    for ref_id, fname in refs.items():
        if fname == HELDOUT_FILE:
            continue
        src = os.path.join(MODELS_DIR, fname)
        if not os.path.isfile(src):
            log(f"ERROR: source mesh missing: {src}")
            sys.exit(2)
        os.symlink(src, os.path.join(LOO_MODELS_DIR, fname))
        n_linked += 1
    log(f"symlinked   : {n_linked} specimens into {LOO_MODELS_DIR}")
    if n_linked != len(refs) - 1:
        log(f"ERROR: expected {len(refs)-1} symlinks, got {n_linked}")
        sys.exit(2)

    bootstrap_path = os.path.join(MODELS_DIR, BOOTSTRAP_FILE)
    if not os.path.isfile(bootstrap_path):
        log(f"ERROR: missing bootstrap PLY: {bootstrap_path}")
        sys.exit(2)

    # ── Import ALPACA headlessly ─────────────────────────────────────────────
    if "qt" not in sys.modules:
        sys.modules["qt"] = types.ModuleType("qt")
    if ALPACA_PKG not in sys.path:
        sys.path.insert(0, ALPACA_PKG)
    sys.path.insert(0, SWEEP_DIR)
    sys.path.insert(0, MOCK_EXT_DIR)
    from slicer_mock import install
    log(f"loading ALPACALogic from {ALPACA_PY}")
    ALPACALogic = install(ALPACA_PY)
    import atlas_mock_extension
    atlas_mock_extension.patch()
    log("hardenTransform extension patched")

    import slicer
    logic = ALPACALogic()

    # ── Atlas build ──────────────────────────────────────────────────────────
    log(f"models dir   : {LOO_MODELS_DIR}  (61 specimens; held-out excluded)")
    log(f"bootstrap    : {bootstrap_path}")
    log(f"iterations   : 5")
    log(f"spacingFactor: 0.02 (atlas)")
    log(f"final smooth : {SMOOTHING_ITERATIONS} Taubin iters")

    t0 = time.time()
    result = logic.buildConsensusAtlas(
        modelsDir=LOO_MODELS_DIR,
        outputDir=EXP_DIR,
        spacingFactor=0.02,
        parameterDictionary=PARAMS_ATLAS,
        iterations=5,
        useScaling=True,
        userReferencePath=bootstrap_path,
        smoothingIterations=SMOOTHING_ITERATIONS,
        outlierRejectFactor=3.0,
        progressCallback=log,
    )
    atlas_elapsed = time.time() - t0
    log(f"buildConsensusAtlas done in {atlas_elapsed/60:.1f} min → {result}")

    atlas_path = os.path.join(EXP_DIR, "consensus_atlas.ply")
    if not os.path.isfile(atlas_path):
        log(f"ERROR: consensus_atlas.ply not found at {atlas_path}")
        sys.exit(2)

    # ── matchingPCD against the final consensus atlas, for all 62 specimens ──
    pcd_dir = os.path.join(EXP_DIR, "pcd")
    os.makedirs(pcd_dir, exist_ok=True)

    log("loading atlas and downsampling sparse template ...")
    atlasNode      = slicer.util.loadModel(atlas_path)
    sparseTemplate = logic.DownsampleTemplate(atlasNode.GetPolyData(), PCD_SPACING_FACTOR)
    n_pts          = sparseTemplate.GetNumberOfPoints()
    log(f"sparse template: {n_pts} control points")

    log(f"running matchingPCD against {MODELS_DIR} ({62} target specimens) ...")
    t1 = time.time()
    logic.matchingPCD(
        modelsDir          = MODELS_DIR,
        sparseTemplate     = sparseTemplate,
        targetModelNode    = atlasNode,
        pcdOutputDir       = pcd_dir,
        spacingFactor      = PCD_SPACING_FACTOR,
        useJSONFormat      = True,
        parameterDictionary= PARAMS_PCD,
        usePoisson         = False,
    )
    pcd_elapsed = time.time() - t1
    n_out = len([f for f in os.listdir(pcd_dir) if f.endswith(".mrk.json")])
    log(f"matchingPCD done in {pcd_elapsed/60:.1f} min — {n_out} PCDs written")

    # ── Cleanup: delete iter PLY snapshots; keep consensus + smoothed reference ──
    for fn in os.listdir(EXP_DIR):
        if fn.startswith("consensus_atlas_iter") and fn.endswith(".ply"):
            try:
                os.unlink(os.path.join(EXP_DIR, fn))
            except OSError:
                pass
    # Also drop the symlink farm now — nothing else needs it
    try:
        import shutil
        shutil.rmtree(LOO_MODELS_DIR)
    except OSError:
        pass
    log("cleanup: removed iter PLYs and models_loo/")

    total = time.time() - t0
    open(DONE_FLAG, "w").close()
    log(f"Flag written: {DONE_FLAG}")
    log(f"SUCCESS — total {total/60:.1f} min (atlas {atlas_elapsed/60:.1f} + PCD {pcd_elapsed/60:.1f})")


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
