#!/usr/bin/env python3
"""Pairwise mean-NN distance between all final mouse atlas models (62 references).

For each ordered pair of references (i, j), compute the symmetric mean
nearest-neighbour distance after a FPFH+RANSAC+ICP rigid alignment. The
FPFH features are computed on a subsample of each model (~3,500–5,500
points); the resulting transform is then applied to the FULL vertex set of
the source model, and NN distances are queried in both directions against
the full target model vertices. This gives one symmetric mean-NN distance
per ordered pair, written as an N × N symmetric matrix.

Supports two run modes via the TEMPLATE_FILE env var:
  - TEMPLATE_FILE=consensus_atlas.ply  (default)  — pairwise between the 62
    consensus atlas models in mouse-consensus-pipeline/exp_*.
  - TEMPLATE_FILE=raw_reference.ply              — pairwise between the 62
    raw bootstrap PLY models referenced by symlink in
    mouse-fixed-reference-clean/exp_*/raw_reference.ply (the "atlas
    equivalent" for the fixed-reference pipeline, which builds no atlas).

For 62 references this produces 62 × 61 / 2 = 1891 unique pairs.

Output: <OUT_FILE> (default: <EXP_ROOT>/atlas_pairwise_downsampled.json)
  {
    "labels": ["exp_001", ..., "exp_062"],
    "alignment": "FPFH+RANSAC+ICP on subsample → transform applied to FULL model; symmetric mean NN on full vertices",
    "matrix": [[0.0, ...], ...]   # 62×62 symmetric, mm
  }

Must be run via SlicerPython — ITK FPFH/RANSAC live in the Slicer env.
Supports an array mode (N_CHUNKS + SLURM_ARRAY_TASK_ID) that splits the
1891 pairs across array tasks; partial results land in _compare_chunks/.
"""
import os, sys, json, time, types, subprocess
import numpy as np

ALPACA_DIR   = "/data/hps/home/amaga/magalab/user/amaga/ALPACA"
EXP_ROOT     = os.environ.get("EXP_ROOT",  os.path.join(ALPACA_DIR, "mouse-consensus-pipeline"))
FLAGS_DIR    = os.environ.get("FLAGS_DIR", os.path.join(EXP_ROOT, "flags"))

ALPACA_PKG   = os.path.join(ALPACA_DIR, "SlicerMorph", "ALPACA")
ALPACA_PY    = os.path.join(ALPACA_PKG, "ALPACA.py")
SWEEP_DIR    = os.path.join(ALPACA_DIR, "sweep")
MOCK_EXT_DIR = os.path.join(ALPACA_DIR, "gpa-atlas-experiment")

# ALPACA-style alignment parameters — same dictionary the atlas job uses
PARAMS = {
    "projectionFactor":     0.02,
    "pointDensity":         1.0,
    "normalSearchRadius":   2.0,
    "FPFHNeighbors":        100,
    "FPFHSearchRadius":     5.0,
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


def _log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ── Slicer-mock + ALPACA bootstrap (same pattern as apes_run_gpa_atlas.py) ────
_real_run = subprocess.run
def _safe_run(args, *a, **kw):
    if isinstance(args, (list, tuple)) and args and args[0] == "xattr":
        return subprocess.CompletedProcess(args=list(args), returncode=0, stdout=b"", stderr=b"")
    return _real_run(args, *a, **kw)
subprocess.run = _safe_run

if "qt" not in sys.modules:
    sys.modules["qt"] = types.ModuleType("qt")
if ALPACA_PKG not in sys.path:
    sys.path.insert(0, ALPACA_PKG)
sys.path.insert(0, SWEEP_DIR)
sys.path.insert(0, MOCK_EXT_DIR)

from slicer_mock import install
ALPACALogic = install(ALPACA_PY)
import slicer

logic = ALPACALogic()
_log("ALPACALogic loaded")


# ── Collect atlas paths ───────────────────────────────────────────────────────
TEMPLATE_FILE = os.environ.get("TEMPLATE_FILE", "consensus_atlas.ply")
exp_dirs = sorted(
    d for d in os.listdir(EXP_ROOT)
    if os.path.isdir(os.path.join(EXP_ROOT, d)) and d.startswith("exp_")
)
labels, atlas_paths = [], []
for d in exp_dirs:
    p = os.path.join(EXP_ROOT, d, TEMPLATE_FILE)
    if os.path.exists(p):
        labels.append(d)
        atlas_paths.append(p)

N = len(labels)
_log(f"Found {N} final atlases")

# Load all atlases as model nodes once (mock loadModel applies LPS→RAS on read)
nodes = []
for p in atlas_paths:
    nodes.append(slicer.util.loadModel(p))
_log(f"Loaded {N} model nodes")


# ── Full-mesh vertex extraction (vtk → numpy) ─────────────────────────────────
def full_vertices(model_node):
    """Return all vertices of a model node as an (N, 3) float64 numpy array."""
    from vtk.util.numpy_support import vtk_to_numpy
    pd = model_node.GetPolyData()
    return vtk_to_numpy(pd.GetPoints().GetData()).astype("float64", copy=True)


# ── Pairwise alignment ────────────────────────────────────────────────────────
def aligned_mean_nn(src_node, tgt_node):
    """Run ALPACA's FPFH+RANSAC+ICP between two atlases and return symmetric mean
    NN distance computed on the FULL meshes (subsamples are used only for FPFH
    feature alignment; the resulting transform is then applied to all vertices)."""
    # Subsample both meshes and compute FPFH features (scalingOption=False — atlases are unit-correct).
    src_pts, tgt_pts, src_fpfh, tgt_fpfh, voxel_size, _ = logic.runSubsample(
        sourceModel=src_node,
        targetModel=tgt_node,
        scalingOption=False,
        parameters=PARAMS,
        usePoissonSubsample=False,
    )
    # estimateTransform = mutual-NN correspondences + RANSAC + ICP refinement.
    transform, _ = logic.estimateTransform(
        sourcePoints=src_pts,
        targetPoints=tgt_pts,
        sourceFeatures=src_fpfh,
        targetFeatures=tgt_fpfh,
        voxelSize=voxel_size,
        scalingOption=False,
        parameters=PARAMS,
    )
    # Apply the transform to the FULL source mesh (not the subsample) and compute
    # symmetric mean NN distance between the full transformed source and the full target.
    src_full = full_vertices(src_node)
    tgt_full = full_vertices(tgt_node)
    aligned_full = logic.transform_numpy_points(src_full, transform)
    from scipy.spatial import cKDTree
    d_st = float(cKDTree(tgt_full).query(aligned_full)[0].mean())
    d_ts = float(cKDTree(aligned_full).query(tgt_full)[0].mean())
    return round((d_st + d_ts) / 2, 6)


all_pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
total_pairs = len(all_pairs)

# Array-mode chunking: if SLURM_ARRAY_TASK_ID is set, compute only this chunk's pairs
# and write a partial JSON. A separate merge step assembles the full N×N matrix.
TASK_ID   = os.environ.get("SLURM_ARRAY_TASK_ID")
N_CHUNKS  = int(os.environ.get("N_CHUNKS", "1"))
if TASK_ID is not None and N_CHUNKS > 1:
    tid = int(TASK_ID)
    # Even chunking: pairs assigned to chunk k are those at indices [k-1::N_CHUNKS]
    my_pairs = all_pairs[tid - 1 :: N_CHUNKS]
    _log(f"chunk mode: task {tid}/{N_CHUNKS}, {len(my_pairs)} pairs")
    chunk_out = []
    t_start = time.time()
    for k, (i, j) in enumerate(my_pairs):
        try:
            d = aligned_mean_nn(nodes[j], nodes[i])
        except Exception as exc:
            _log(f"  WARN: pair {labels[i]}/{labels[j]} failed ({exc}) — using NaN")
            d = float("nan")
        chunk_out.append([i, j, d])
        if (k + 1) % 5 == 0:
            rate = (k + 1) / (time.time() - t_start)
            _log(f"  {k+1}/{len(my_pairs)} pairs  ({rate:.2f}/s)")
    chunks_dir = os.path.join(EXP_ROOT, "_compare_chunks")
    os.makedirs(chunks_dir, exist_ok=True)
    chunk_path = os.path.join(chunks_dir, f"chunk_{tid:04d}.json")
    with open(chunk_path, "w") as f:
        json.dump({"labels": labels, "pairs": chunk_out}, f)
    _log(f"Saved chunk → {chunk_path}")
    os.makedirs(FLAGS_DIR, exist_ok=True)
    open(os.path.join(FLAGS_DIR, f"compare_chunk_{tid:04d}.done"), "w").close()
    _log("DONE (chunk)")
    sys.exit(0)

# Serial mode (default): compute all pairs in one job
matrix = [[0.0] * N for _ in range(N)]
done = 0
t_start = time.time()
for i, j in all_pairs:
    try:
        d = aligned_mean_nn(nodes[j], nodes[i])
    except Exception as exc:
        _log(f"  WARN: pair {labels[i]}/{labels[j]} failed ({exc}) — using NaN")
        d = float("nan")
    matrix[i][j] = d
    matrix[j][i] = d
    done += 1
    if done % 25 == 0:
        elapsed = time.time() - t_start
        rate    = done / elapsed
        eta     = (total_pairs - done) / rate
        _log(f"  {done}/{total_pairs} pairs  ({rate:.2f}/s)  eta {eta/60:.1f} min")

# ── Write output ──────────────────────────────────────────────────────────────
result = {
    "labels": labels,
    "alignment": "FPFH+RANSAC+ICP (ALPACA.estimateTransform)",
    "params":   PARAMS,
    "matrix":   matrix,
}
out_path = os.environ.get("OUT_FILE",
                          os.path.join(EXP_ROOT, "atlas_pairwise_downsampled.json"))
with open(out_path, "w") as f:
    json.dump(result, f, indent=2)
_log(f"Saved → {out_path}")

os.makedirs(FLAGS_DIR, exist_ok=True)
open(os.path.join(FLAGS_DIR, "compare.done"), "w").close()
_log("DONE")
