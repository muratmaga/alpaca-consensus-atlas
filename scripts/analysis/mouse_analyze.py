#!/usr/bin/env python3
"""Atlas convergence + pairwise analysis for one mouse experiment.

SLURM_ARRAY_TASK_ID (1-62) selects the experiment folder from
mouse-consensus-pipeline/exp_*.
Output: <EXP_ROOT>/<exp_dir>/analysis.json

Task 1 — Convergence: sequential Kabsch–Umeyama RMS along the atlas chain
         original → reference_smoothed → iter00 → ... → iter04 → consensus_atlas
         Computed on the full vertex set with known vertex correspondence
         (consecutive atlases share topology); see Methods §Step-to-step
         convergence.

Task 2 — Pairwise:   ICP-aligned mean NN distance,
         all 7 atlas stages × 62 specimens
"""
import os
import sys
import json
import glob
import time
import numpy as np
from scipy.spatial import cKDTree

_ALPACA_DIR = "/data/hps/home/amaga/magalab/user/amaga/ALPACA"
EXP_ROOT    = os.environ.get("EXP_ROOT",    os.path.join(_ALPACA_DIR, "mouse-consensus-pipeline"))
MODELS_DIR  = os.environ.get("MODELS_DIR",  os.path.join(_ALPACA_DIR, "Mouse_Models", "Models"))

# ── Experiment selection ──────────────────────────────────────────────────────
TASK_ID = int(os.environ.get("SLURM_ARRAY_TASK_ID", "1"))
exp_dirs = sorted(
    d for d in os.listdir(EXP_ROOT)
    if os.path.isdir(os.path.join(EXP_ROOT, d)) and d.startswith("exp_")
)
if TASK_ID < 1 or TASK_ID > len(exp_dirs):
    print(f"ERROR: TASK_ID={TASK_ID} out of range 1-{len(exp_dirs)}", file=sys.stderr)
    sys.exit(2)

ref_stem = exp_dirs[TASK_ID - 1]
exp_dir  = os.path.join(EXP_ROOT, ref_stem)


# ── PLY loading ───────────────────────────────────────────────────────────────
def load_vertices(path):
    """Return (N,3) float64 vertex array from binary or ascii PLY."""
    with open(path, "rb") as f:
        raw = f.read()
    header_end = raw.find(b"end_header")
    header     = raw[:header_end].decode("ascii", errors="ignore")
    data_start = header_end + len("end_header") + 1

    n_verts = 0
    for line in header.splitlines():
        parts = line.split()
        if len(parts) == 3 and parts[0] == "element" and parts[1] == "vertex":
            n_verts = int(parts[2])

    is_bin_le = "binary_little_endian" in header
    is_bin_be = "binary_big_endian"    in header

    if is_bin_le or is_bin_be:
        props, in_vertex = [], False
        for line in header.splitlines():
            t = line.strip()
            if t.startswith("element vertex"):
                in_vertex = True
            elif t.startswith("element") and "vertex" not in t:
                in_vertex = False
            elif in_vertex and t.startswith("property"):
                props.append(t.split()[1])
        type_sz = {
            "float": 4, "float32": 4, "double": 8, "float64": 8,
            "uchar": 1, "uint8": 1,  "char": 1,   "int8": 1,
            "short": 2, "int16": 2,  "ushort": 2, "uint16": 2,
            "int":   4, "int32": 4,  "uint":   4, "uint32": 4,
        }
        stride   = sum(type_sz.get(p, 4) for p in props)
        xyz_size = 8 if props[0] in ("double", "float64") else 4
        endian   = "<" if is_bin_le else ">"
        fmt      = endian + ("f4" if xyz_size == 4 else "f8")
        data = raw[data_start:]
        verts = np.zeros((n_verts, 3), dtype=np.float64)
        off = 0
        for i in range(n_verts):
            verts[i] = np.frombuffer(data[off:off + 3 * xyz_size], dtype=fmt)
            off += stride
        return verts
    else:
        lines = raw[data_start:].decode("ascii", errors="ignore").splitlines()
        return np.array(
            [[float(x) for x in ln.split()[:3]]
             for ln in lines[:n_verts] if len(ln.split()) >= 3],
            dtype=np.float64,
        )


# ── Alignment helpers ─────────────────────────────────────────────────────────
ICP_MAX_PTS = 5000


def _kabsch_step(source, target):
    sc, tc = source.mean(0), target.mean(0)
    H = (source - sc).T @ (target - tc)
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1
        R = Vt.T @ U.T
    return R, tc - R @ sc


def kabsch_align(source, target):
    R, t = _kabsch_step(source, target)
    return (R @ source.T).T + t


def icp_rigid_transform(source, target, max_iter=100, tol=1e-7):
    rng = np.random.default_rng(42)
    src = source[rng.choice(len(source), min(len(source), ICP_MAX_PTS), replace=False)]
    tgt = target[rng.choice(len(target), min(len(target), ICP_MAX_PTS), replace=False)]

    pts      = src.copy()
    tree     = cKDTree(tgt)
    R_acc    = np.eye(3)
    t_acc    = np.zeros(3)
    prev_err = np.inf

    for _ in range(max_iter):
        _, idx   = tree.query(pts)
        R, t     = _kabsch_step(pts, tgt[idx])
        pts      = (R @ pts.T).T + t
        R_acc    = R @ R_acc
        t_acc    = R @ t_acc + t
        err      = float(np.sqrt(((pts - tgt[idx]) ** 2).sum(1).mean()))
        if abs(prev_err - err) < tol:
            break
        prev_err = err

    return R_acc, t_acc


def rms_kabsch(a, b):
    return float(np.sqrt(((kabsch_align(b, a) - a) ** 2).sum(1).mean()))


def mean_nn_dist(atlas_verts, spec_verts):
    R, t    = icp_rigid_transform(spec_verts, atlas_verts)
    aligned = (R @ spec_verts.T).T + t
    dists, _ = cKDTree(aligned).query(atlas_verts)
    return float(dists.mean())


# ── Build atlas chain ─────────────────────────────────────────────────────────
def _log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


_log(f"=== mouse_analyze  ref={ref_stem}  task={TASK_ID} ===")

with open(os.path.join(exp_dir, "reference.txt")) as f:
    ref_filename = f.read().strip()

chain = [
    ("original",           os.path.join(MODELS_DIR, ref_filename)),
    ("reference_smoothed", os.path.join(exp_dir, "reference_smoothed.ply")),
]
for fp in sorted(glob.glob(os.path.join(exp_dir, "consensus_atlas_iter??.ply"))):
    label = os.path.splitext(os.path.basename(fp))[0].replace("consensus_atlas_", "")
    chain.append((label, fp))
chain.append(("consensus_atlas", os.path.join(exp_dir, "consensus_atlas.ply")))

atlas_stages = chain[1:]  # smoothed + iters + final (7 total)

# ── Task 1: convergence gradient ──────────────────────────────────────────────
_log("Task 1: convergence gradient")
convergence = []
prev_label, prev_path = chain[0]
prev_verts = load_vertices(prev_path)
for cur_label, cur_path in chain[1:]:
    cur_verts = load_vertices(cur_path)
    rms = rms_kabsch(prev_verts, cur_verts)
    convergence.append({"from": prev_label, "to": cur_label, "rms_mm": round(rms, 6)})
    _log(f"  {prev_label} → {cur_label}: {rms:.4f} mm")
    prev_label, prev_verts = cur_label, cur_verts

# ── Task 2: pairwise atlas stages × 62 specimens ─────────────────────────────
_log("Task 2: pairwise ICP distances")
specimen_files = sorted(f for f in os.listdir(MODELS_DIR) if f.endswith(".ply"))
pairwise = {}

for stage_label, stage_path in atlas_stages:
    t0 = time.time()
    _log(f"  stage: {stage_label}")
    atlas_verts = load_vertices(stage_path)
    stage_dict  = {}
    for fname in specimen_files:
        stem = os.path.splitext(fname)[0]
        spec_verts = load_vertices(os.path.join(MODELS_DIR, fname))
        stage_dict[stem] = round(mean_nn_dist(atlas_verts, spec_verts), 6)
    pairwise[stage_label] = stage_dict
    _log(f"    {len(stage_dict)} specimens in {time.time()-t0:.1f}s")

# ── Write output ──────────────────────────────────────────────────────────────
result = {
    "reference": ref_stem,
    "convergence": convergence,
    "pairwise": pairwise,
}
out_path = os.path.join(exp_dir, "analysis.json")
with open(out_path, "w") as f:
    json.dump(result, f, indent=2)
_log(f"Saved → {out_path}")
_log("DONE")
