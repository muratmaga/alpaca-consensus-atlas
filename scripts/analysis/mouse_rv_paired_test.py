#!/usr/bin/env python3
"""Paired Wilcoxon test on the RV coefficient matrix:
   consensus (B) vs original fixed-reference (A, unsmoothed production).

For each of the 62 mouse reference choices, load PCDs from two pipeline trees:
  - B (consensus):       EXP_ROOT_B/exp_*/pcd/    (PCDs against consensus_atlas.ply)
  - A (fixed reference): EXP_ROOT_A/exp_*/pcd/    (PCDs against the raw bootstrap PLY)

Under each pipeline, compute the 62 × 62 RV matrix between reference choices
(Escoufier 1973, RV between the centred Gram matrices of GPA-aligned PCDs).
Then take the 1891 upper-triangle pairs from each matrix and run a paired
Wilcoxon signed-rank test on (RV_B, RV_A) per (i, j) reference pair.

Output:
  EXP_ROOT_B/report_rv_paired/rv_paired_summary.txt
  EXP_ROOT_B/report_rv_paired/rv_paired_pairs.csv
"""

import os, json, glob, time
import numpy as np
from itertools import combinations
from scipy import stats

EXP_ROOT_B = os.environ.get(
    "EXP_ROOT_B",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline",
)
EXP_ROOT_A = os.environ.get(
    "EXP_ROOT_A",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-fixed-reference-clean",
)
PCD_SUBDIR = os.environ.get("PCD_SUBDIR", "pcd")
REPORT = os.path.join(EXP_ROOT_B, "report_rv_paired")
os.makedirs(REPORT, exist_ok=True)


def load_pcd(exp_dir, sub):
    files = sorted(glob.glob(os.path.join(exp_dir, sub, "*.mrk.json")))
    out = []
    for f in files:
        with open(f) as fh:
            d = json.load(fh)
        out.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
    return np.array(out, dtype=np.float64)


def gpa(configs, max_iter=200, tol=1e-10):
    X = configs.copy()
    X -= X.mean(axis=1, keepdims=True)
    cs = np.sqrt((X ** 2).sum(axis=(1, 2), keepdims=True)); cs[cs == 0] = 1.0
    X /= cs
    mu = X.mean(0); mn = np.sqrt((mu ** 2).sum())
    if mn > 0: mu /= mn
    for _ in range(max_iter):
        mp = mu.copy()
        for i in range(len(X)):
            H = X[i].T @ mu
            U, _, Vt = np.linalg.svd(H)
            d = np.linalg.det(Vt.T @ U.T)
            R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
            X[i] = X[i] @ R.T
        mu = X.mean(0); mn = np.sqrt((mu ** 2).sum())
        if mn > 0: mu /= mn
        if np.sqrt(((mu - mp) ** 2).sum()) < tol: break
    return X


def gram(X):
    Y = X.reshape(X.shape[0], -1)
    Y = Y - Y.mean(0)
    return Y @ Y.T


def rv(G1, G2):
    n = np.trace(G1 @ G2); d = np.sqrt(np.trace(G1 @ G1) * np.trace(G2 @ G2))
    return float(n / d) if d > 0 else 0.0


def build_rv_matrix(label, root):
    print(f"\n[{label}] loading PCDs from {root}/exp_*/{PCD_SUBDIR}")
    refs = sorted(d for d in os.listdir(root)
                  if d.startswith("exp_") and os.path.isdir(os.path.join(root, d, PCD_SUBDIR)))
    counts = {d: len(glob.glob(os.path.join(root, d, PCD_SUBDIR, "*.mrk.json"))) for d in refs}
    modal = max(set(counts.values()), key=list(counts.values()).count)
    refs = [d for d in refs if counts[d] == modal]
    N = len(refs)
    t0 = time.time()
    grams = []
    for r in refs:
        X = gpa(load_pcd(os.path.join(root, r), PCD_SUBDIR))
        grams.append(gram(X))
    print(f"  GPA done ({N} refs, {modal} specimens) in {time.time()-t0:.0f}s")
    M = np.ones((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            v = rv(grams[i], grams[j])
            M[i, j] = M[j, i] = v
    return M, refs


M_B, refs_B = build_rv_matrix("consensus (B)", EXP_ROOT_B)
M_A, refs_A = build_rv_matrix("fixed reference (A)", EXP_ROOT_A)
assert refs_B == refs_A, f"reference lists differ:\n B-only: {set(refs_B)-set(refs_A)}\n A-only: {set(refs_A)-set(refs_B)}"
N = len(refs_B)

iu = np.triu_indices(N, k=1)
x_B = M_B[iu]
x_A = M_A[iu]
d = x_B - x_A
n_B_better = int(np.sum(d > 0)); n_A_better = int(np.sum(d < 0))
dz = d.mean() / d.std(ddof=1)

w_two = stats.wilcoxon(x_B, x_A, alternative="two-sided")
w_grt = stats.wilcoxon(x_B, x_A, alternative="greater")

# Pair CSV
pair_csv = os.path.join(REPORT, "rv_paired_pairs.csv")
with open(pair_csv, "w") as f:
    f.write("ref_i,ref_j,RV_B,RV_A,diff_B_minus_A\n")
    for (i, j), b, a, dv in zip(zip(*iu), x_B, x_A, d):
        f.write(f"{refs_B[i]},{refs_B[j]},{b:.6f},{a:.6f},{dv:.6f}\n")

# Summary
lines = []
def log(s=""):
    print(s); lines.append(s)

log("=" * 70)
log("RV COEFFICIENT — PAIRED COMPARISON: consensus (B) vs fixed reference (A)")
log("=" * 70)
log(f"EXP_ROOT_B (consensus)      : {EXP_ROOT_B}")
log(f"EXP_ROOT_A (fixed reference): {EXP_ROOT_A}")
log(f"PCD_SUBDIR                  : {PCD_SUBDIR}")
log(f"N references   : {N}")
log(f"N paired pairs : {len(x_B)}")
log("")
log("Per-pipeline RV summary (across 1891 reference pairs):")
log(f"  Consensus (B)        : mean={x_B.mean():.6f}  min={x_B.min():.6f}  max={x_B.max():.6f}  SD={x_B.std(ddof=1):.6f}")
log(f"  Fixed reference (A)  : mean={x_A.mean():.6f}  min={x_A.min():.6f}  max={x_A.max():.6f}  SD={x_A.std(ddof=1):.6f}")
log("")
log("Paired difference (B − A):")
log(f"  mean Δ : {d.mean():.6f}   median Δ : {np.median(d):.6f}")
log(f"  B > A in {n_B_better} / {len(d)} pairs ({100*n_B_better/len(d):.1f}%)")
log(f"  A > B in {n_A_better} / {len(d)} pairs ({100*n_A_better/len(d):.1f}%)")
log("")
log("Paired Wilcoxon signed-rank test:")
log(f"  two-sided     : W = {w_two.statistic:.1f}   p = {w_two.pvalue:.3e}")
log(f"  one-sided B>A : W = {w_grt.statistic:.1f}   p = {w_grt.pvalue:.3e}")
log(f"  Cohen's d_z   : {dz:.3f}")
log("")
log(f"Outputs written to: {REPORT}")

txt = os.path.join(REPORT, "rv_paired_summary.txt")
with open(txt, "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"\nWrote {txt}\nWrote {pair_csv}")
