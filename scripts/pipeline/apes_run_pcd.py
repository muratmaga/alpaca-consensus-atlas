#!/usr/bin/env python3
"""Point-cloud extraction from all 81 ape specimens using one consensus atlas.

SLURM_ARRAY_TASK_ID (1-81) selects which consensus atlas to use as template.
Outputs per-specimen .mrk.json files to:
    /data/hps/home/amaga/magalab/user/amaga/ALPACA/apes/gpa_results/exp_<ID>/pcd/<specimen>.mrk.json

Run via:
    bash <ALPACA_DIR>/SlicerPython <ALPACA_DIR>/apes/apes_run_pcd.py
"""
import os, sys, time, types, subprocess, traceback

ALPACA_DIR   = "/data/hps/home/amaga/magalab/user/amaga/ALPACA"
_APES_DIR    = os.path.join(ALPACA_DIR, "apes")
_DS_DIR      = os.path.join(_APES_DIR, "Models_ds")

MODELS_DIR   = os.environ.get("MODELS_DIR",   _DS_DIR)
EXP_ROOT     = os.environ.get("EXP_ROOT",     os.path.join(_APES_DIR, "gpa_results"))
FLAGS_DIR    = os.environ.get("FLAGS_DIR",    os.path.join(EXP_ROOT, "flags"))
ALPACA_PKG   = os.path.join(ALPACA_DIR, "SlicerMorph", "ALPACA")
SWEEP_DIR    = os.path.join(ALPACA_DIR, "sweep")
MOCK_EXT_DIR = os.path.join(ALPACA_DIR, "gpa-atlas-experiment")

SPACING_FACTOR = 0.04
PARAMS = {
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

# ── Configurable template / output subdir ─────────────────────────────────────
# Default behaviour: use consensus_atlas.ply, write into pcd/.
# Baseline mode: TEMPLATE_FILE=reference_smoothed.ply, PCD_SUBDIR=pcd_raw.
TEMPLATE_FILE = os.environ.get("TEMPLATE_FILE", "consensus_atlas.ply")
PCD_SUBDIR    = os.environ.get("PCD_SUBDIR",    "pcd")
FLAG_SUFFIX   = os.environ.get("FLAG_SUFFIX",   "pcd_done")

# ── Select reference by task ID ───────────────────────────────────────────────
TASK_ID = int(os.environ.get("SLURM_ARRAY_TASK_ID", "1"))
exp_dirs = sorted(
    d for d in os.listdir(EXP_ROOT)
    if os.path.isdir(os.path.join(EXP_ROOT, d))
    and os.path.isfile(os.path.join(EXP_ROOT, d, TEMPLATE_FILE))
)
if TASK_ID < 1 or TASK_ID > len(exp_dirs):
    print(f"ERROR: TASK_ID={TASK_ID} out of range 1-{len(exp_dirs)}", file=sys.stderr)
    sys.exit(2)

ref_name   = exp_dirs[TASK_ID - 1]
atlas_path = os.path.join(EXP_ROOT, ref_name, TEMPLATE_FILE)
pcd_dir    = os.path.join(EXP_ROOT, ref_name, PCD_SUBDIR)
os.makedirs(pcd_dir, exist_ok=True)

# ── Logging ───────────────────────────────────────────────────────────────────
LOG_PATH = os.path.join(pcd_dir, "run.log")
_fh = open(LOG_PATH, "w", buffering=1)

def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    _fh.write(line + "\n")
    _fh.flush()

def main():
    log("=" * 60)
    log(f"PCD extraction  —  atlas: {ref_name} (great apes)")
    log(f"host            : {os.uname().nodename}")
    log(f"task            : {TASK_ID}")
    log(f"atlas           : {atlas_path}")
    log(f"output          : {pcd_dir}")
    log("=" * 60)

    # Stub xattr
    _real_run = subprocess.run
    def _safe_run(args, *a, **kw):
        if isinstance(args, (list, tuple)) and args and args[0] == "xattr":
            return subprocess.CompletedProcess(list(args), 0, b"", b"")
        return _real_run(args, *a, **kw)
    subprocess.run = _safe_run

    if "qt" not in sys.modules:
        sys.modules["qt"] = types.ModuleType("qt")
    if ALPACA_PKG not in sys.path:
        sys.path.insert(0, ALPACA_PKG)

    sys.path.insert(0, SWEEP_DIR)         # slicer_mock lives here
    sys.path.insert(0, MOCK_EXT_DIR)      # atlas_mock_extension lives here

    ALPACA_PY = os.path.join(ALPACA_PKG, "ALPACA.py")
    from slicer_mock import install
    log(f"loading ALPACALogic from {ALPACA_PY}")
    ALPACALogic = install(ALPACA_PY)

    import atlas_mock_extension
    atlas_mock_extension.patch()
    log("atlas_mock_extension patched")

    import slicer
    logic = ALPACALogic()

    # Load atlas and downsample to sparse template
    log("loading atlas and downsampling template ...")
    atlasNode      = slicer.util.loadModel(atlas_path)
    sparseTemplate = logic.DownsampleTemplate(atlasNode.GetPolyData(), SPACING_FACTOR)
    n_pts          = sparseTemplate.GetNumberOfPoints()
    log(f"sparse template: {n_pts} control points")

    # Extract point clouds for all 81 ape specimens
    t0 = time.time()
    log("running matchingPCD ...")
    logic.matchingPCD(
        modelsDir        = MODELS_DIR,
        sparseTemplate   = sparseTemplate,
        targetModelNode  = atlasNode,
        pcdOutputDir     = pcd_dir,
        spacingFactor    = SPACING_FACTOR,
        useJSONFormat    = True,
        parameterDictionary = PARAMS,
        usePoisson       = False,
    )
    elapsed = time.time() - t0

    n_out = len([f for f in os.listdir(pcd_dir) if f.endswith(".mrk.json")])
    log(f"done in {elapsed/60:.1f} min — {n_out} point clouds written")

    flag_path = os.path.join(FLAGS_DIR, f"{ref_name}.{FLAG_SUFFIX}")
    open(flag_path, "w").close()
    log(f"Flag written: {flag_path}")
    log("SUCCESS")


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
