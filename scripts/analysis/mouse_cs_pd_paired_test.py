#!/usr/bin/env python3
"""Paired Wilcoxon test on cross-reference Pearson correlations:
   consensus (B) vs original fixed-reference (A, unsmoothed production).

For each reference choice i, GPA-align the 62 PCDs and compute
  - the 62-dim centroid-size (CS) vector
  - the 1891-dim pairwise-Procrustes-distance (PD) vector

Then build the 62 × 62 cross-reference Pearson r matrices (one each for CS
and PD) under both pipelines:
  - B (consensus):       EXP_ROOT_B/exp_*/pcd/  (consensus_atlas as matchingPCD template)
  - A (fixed reference): EXP_ROOT_A/exp_*/pcd/  (raw bootstrap PLY as matchingPCD template)

Run a paired Wilcoxon signed-rank test on the 1891 upper-triangle (r_B, r_A)
observations for each metric.

Output:
  EXP_ROOT_B/report_cs_pd_paired/cs_pd_paired_summary.txt
  EXP_ROOT_B/report_cs_pd_paired/cs_paired_pairs.csv
  EXP_ROOT_B/report_cs_pd_paired/pd_paired_pairs.csv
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
REPORT = os.path.join(EXP_ROOT_B, "report_cs_pd_paired")
os.makedirs(REPORT, exist_ok=True)


def load_pcd(exp_dir, sub):
    files = sorted(glob.glob(os.path.join(exp_dir, sub, "*.mrk.json")))
    out = []
    for f in files:
        with open(f) as fh:
            d = json.load(fh)
        out.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
    return np.array(out, dtype=np.float64)


def centroid_sizes(configs):
    X = configs - configs.mean(axis=1, keepdims=True)
    return np.sqrt((X ** 2).sum(axis=(1, 2)))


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


def proc_distances(aligned):
    n = aligned.shape[0]
    X = aligned.reshape(n, -1)
    out = []
    for i, j in combinations(range(n), 2):
        out.append(np.sqrt(((X[i] - X[j]) ** 2).sum()))
    return np.array(out)


def corr_mat(mat):
    Z = mat - mat.mean(axis=1, keepdims=True)
    nm = np.sqrt((Z ** 2).sum(axis=1, keepdims=True)); nm[nm == 0] = 1.0
    Z /= nm
    return Z @ Z.T


def build(label, root):
    print(f"\n[{label}] loading PCDs from {root}/exp_*/{PCD_SUBDIR}")
    refs = sorted(d for d in os.listdir(root)
                  if d.startswith("exp_") and os.path.isdir(os.path.join(root, d, PCD_SUBDIR)))
    counts = {d: len(glob.glob(os.path.join(root, d, PCD_SUBDIR, "*.mrk.json"))) for d in refs}
    modal = max(set(counts.values()), key=list(counts.values()).count)
    refs = [d for d in refs if counts[d] == modal]
    N = len(refs); n_spec = modal; n_pairs = n_spec * (n_spec - 1) // 2
    print(f"  N={N} refs, n_spec={n_spec}, n_pairs={n_pairs}")
    CS = np.zeros((N, n_spec)); PD = np.zeros((N, n_pairs))
    t0 = time.time()
    for i, r in enumerate(refs):
        pts = load_pcd(os.path.join(root, r), PCD_SUBDIR)
        CS[i] = centroid_sizes(pts)
        PD[i] = proc_distances(gpa(pts))
    print(f"  data loaded in {time.time()-t0:.0f}s")
    return corr_mat(CS), corr_mat(PD), refs


cs_B, pd_B, refs_B = build("consensus (B)", EXP_ROOT_B)
cs_A, pd_A, refs_A = build("fixed reference (A)", EXP_ROOT_A)
assert refs_B == refs_A, "reference lists differ"
N = len(refs_B)

iu = np.triu_indices(N, k=1)


def paired_summary(B_mat, A_mat, name, log_fn, csv_path):
    xB = B_mat[iu]; xA = A_mat[iu]
    d = xB - xA
    w_two = stats.wilcoxon(xB, xA, alternative="two-sided")
    nB = int(np.sum(d > 0)); nA = int(np.sum(d < 0))
    dz = d.mean() / d.std(ddof=1)

    log_fn(f"\n{name}")
    log_fn(f"  B mean={xB.mean():.6f}  min={xB.min():.6f}  max={xB.max():.6f}  SD={xB.std(ddof=1):.6f}")
    log_fn(f"  A mean={xA.mean():.6f}  min={xA.min():.6f}  max={xA.max():.6f}  SD={xA.std(ddof=1):.6f}")
    log_fn(f"  Δ(B-A) mean={d.mean():.6f}  median={np.median(d):.6f}")
    log_fn(f"  B > A in {nB} / {len(d)} pairs ({100*nB/len(d):.1f}%)")
    log_fn(f"  A > B in {nA} / {len(d)} pairs ({100*nA/len(d):.1f}%)")
    log_fn(f"  Paired Wilcoxon (two-sided): W = {w_two.statistic:.1f}   p = {w_two.pvalue:.3e}")
    log_fn(f"  Cohen's d_z : {dz:.3f}")

    with open(csv_path, "w") as f:
        f.write("ref_i,ref_j,r_B,r_A,diff_B_minus_A\n")
        for (i, j), b, a, dv in zip(zip(*iu), xB, xA, d):
            f.write(f"{refs_B[i]},{refs_B[j]},{b:.6f},{a:.6f},{dv:.6f}\n")


lines = []
def log(s=""):
    print(s); lines.append(s)

log("=" * 70)
log("CS / PD CROSS-REF PEARSON r — PAIRED COMPARISON: B vs A (unsmoothed)")
log("=" * 70)
log(f"EXP_ROOT_B (consensus)      : {EXP_ROOT_B}")
log(f"EXP_ROOT_A (fixed reference): {EXP_ROOT_A}")
log(f"PCD_SUBDIR                  : {PCD_SUBDIR}")
log(f"N references   : {N}")
log(f"N paired pairs : {len(iu[0])}")

paired_summary(cs_B, cs_A, "Cross-ref Pearson r — centroid sizes (CS vectors)",
               log, os.path.join(REPORT, "cs_paired_pairs.csv"))
paired_summary(pd_B, pd_A, "Cross-ref Pearson r — pairwise Procrustes distance (PD vectors)",
               log, os.path.join(REPORT, "pd_paired_pairs.csv"))

log("")
log(f"Outputs written to: {REPORT}")

txt = os.path.join(REPORT, "cs_pd_paired_summary.txt")
with open(txt, "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"\nWrote {txt}")
