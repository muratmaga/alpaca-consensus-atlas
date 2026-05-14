#!/usr/bin/env python3
"""Compute pairwise ICP-aligned mean NN distances between all 81 final ape atlases.

Output: <EXP_ROOT>/atlas_pairwise.json
  {
    "labels": ["exp_001", "exp_002", ...],
    "matrix": [[0.0, 1.23, ...], ...]     # 81×81 symmetric
  }

Run as a single SLURM job (apes_submit_compare_atlases.slurm) or locally.
"""
import os
import json
import time
import numpy as np
from scipy.spatial import cKDTree

EXP_ROOT = "/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes/gpa_results"


def _log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ── PLY loading ───────────────────────────────────────────────────────────────
def load_vertices(path):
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


def mean_nn_dist(atlas_a, atlas_b):
    R, t      = icp_rigid_transform(atlas_b, atlas_a)
    aligned_b = (R @ atlas_b.T).T + t
    d_ab = float(cKDTree(aligned_b).query(atlas_a)[0].mean())
    d_ba = float(cKDTree(atlas_a).query(aligned_b)[0].mean())
    return round((d_ab + d_ba) / 2, 6)


# ── Collect atlas paths ───────────────────────────────────────────────────────
exp_dirs = sorted(
    d for d in os.listdir(EXP_ROOT)
    if os.path.isdir(os.path.join(EXP_ROOT, d)) and d.startswith("exp_")
)
labels      = []
atlas_paths = []
for d in exp_dirs:
    p = os.path.join(EXP_ROOT, d, "consensus_atlas.ply")
    if os.path.exists(p):
        labels.append(d)
        atlas_paths.append(p)

n = len(labels)
_log(f"Found {n} final atlases")

# ── Load all atlases upfront ──────────────────────────────────────────────────
_log("Loading all atlas meshes...")
atlases = []
for i, p in enumerate(atlas_paths):
    atlases.append(load_vertices(p))
    if (i + 1) % 10 == 0:
        _log(f"  loaded {i+1}/{n}")

# ── Compute upper triangle, fill symmetric matrix ─────────────────────────────
matrix = [[0.0] * n for _ in range(n)]
total_pairs = n * (n - 1) // 2
done = 0
t_start = time.time()

for i in range(n):
    for j in range(i + 1, n):
        d = mean_nn_dist(atlases[i], atlases[j])
        matrix[i][j] = d
        matrix[j][i] = d
        done += 1
        if done % 100 == 0:
            elapsed = time.time() - t_start
            rate    = done / elapsed
            eta     = (total_pairs - done) / rate
            _log(f"  {done}/{total_pairs} pairs  eta {eta/60:.1f} min")

# ── Write output ──────────────────────────────────────────────────────────────
result = {"labels": labels, "matrix": matrix}
out_path = os.path.join(EXP_ROOT, "atlas_pairwise.json")
with open(out_path, "w") as f:
    json.dump(result, f, indent=2)
_log(f"Saved → {out_path}")
_log("DONE")
