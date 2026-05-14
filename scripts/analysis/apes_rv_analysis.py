#!/usr/bin/env python3
"""RV coefficient analysis of 81 ALPACA ape morphospaces.

Outputs (written to EXP_ROOT/report/):
  rv_heatmap.png          — 81×81 RV matrix heatmap
  rv_pca.png              — PCA of the √(1−RV) distance matrix
  rv_pca_no_outliers.png  — same, excluding 10 lowest-RV refs
  rv_centrality.png       — per-ref mean RV (morphospace similarity to others)
  rv_summary.txt          — numerical summary

Usage:
    python3 apes_rv_analysis.py
    EXP_ROOT=/path/to/gpa_results python3 apes_rv_analysis.py
"""

import os, json, glob, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.lines import Line2D

EXP_ROOT     = os.environ.get(
    "EXP_ROOT",
    "/home2/maga/box/PI_Maga/SI_great_ape/Models_ds/gpa_results"
)
SPECIES_CSV  = os.environ.get(
    "SPECIES_CSV",
    "/home2/maga/box/PI_Maga/SI_great_ape/Models/species_map.csv"
)
REPORT = os.path.join(EXP_ROOT, "report")
os.makedirs(REPORT, exist_ok=True)

SPECIES_COLORS = {
    "Gorilla":         "#2196F3",
    "Pan_troglodytes": "#4CAF50",
    "Pongo_pygmaeus":  "#FF5722",
}
SPECIES_SHORT = {
    "Gorilla": "Gorilla", "Pan_troglodytes": "Pan", "Pongo_pygmaeus": "Pongo",
}

species_legend = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8,
           label=SPECIES_SHORT[s])
    for s, c in SPECIES_COLORS.items()
]


def _build_species_map():
    import csv as _csv
    fname_to_sp = {}
    with open(SPECIES_CSV) as fh:
        for row in _csv.DictReader(fh):
            fname_to_sp[row["filename"]] = row["species"]
    exp_to_usnm, exp_to_sp = {}, {}
    for ref_txt in glob.glob(os.path.join(EXP_ROOT, "exp_*/reference.txt")):
        exp   = os.path.basename(os.path.dirname(ref_txt))
        fname = open(ref_txt).read().strip()
        exp_to_usnm[exp] = os.path.splitext(fname)[0]
        exp_to_sp[exp]   = fname_to_sp.get(fname, "unknown")
    return exp_to_usnm, exp_to_sp

exp_to_usnm, exp_to_sp = _build_species_map()

def usnm(exp):    return exp_to_usnm.get(exp, exp)
def sp_color(exp): return SPECIES_COLORS.get(exp_to_sp.get(exp, ""), "gray")


# ── Data loading ──────────────────────────────────────────────────────────────

def load_pcd(ref):
    files = sorted(glob.glob(os.path.join(EXP_ROOT, ref, "pcd", "*.mrk.json")))
    blocks = []
    for f in files:
        with open(f) as fh:
            d = json.load(fh)
        blocks.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
    return np.array(blocks, dtype=np.float64)


# ── Procrustes GPA ────────────────────────────────────────────────────────────

def gpa(configs, max_iter=200, tol=1e-10):
    X = configs.copy()
    n, k, m = X.shape
    X -= X.mean(axis=1, keepdims=True)
    cs = np.sqrt((X ** 2).sum(axis=(1, 2), keepdims=True))
    cs[cs == 0] = 1.0
    X /= cs
    mu = X.mean(axis=0)
    mu_norm = np.sqrt((mu ** 2).sum())
    if mu_norm > 0:
        mu /= mu_norm
    for _ in range(max_iter):
        mu_prev = mu.copy()
        for i in range(n):
            H = X[i].T @ mu
            U, _, Vt = np.linalg.svd(H)
            d = np.linalg.det(Vt.T @ U.T)
            D = np.diag([1.0, 1.0, d])
            R = Vt.T @ D @ U.T
            X[i] = X[i] @ R.T
        mu = X.mean(axis=0)
        mu_norm = np.sqrt((mu ** 2).sum())
        if mu_norm > 0:
            mu /= mu_norm
        if np.sqrt(((mu - mu_prev) ** 2).sum()) < tol:
            break
    return X


# ── RV coefficient ─────────────────────────────────────────────────────────────

def gram_matrix(configs_aligned):
    X = configs_aligned.reshape(configs_aligned.shape[0], -1)
    X = X - X.mean(axis=0)
    return X @ X.T


def rv(G1, G2):
    num   = np.trace(G1 @ G2)
    denom = np.sqrt(np.trace(G1 @ G1) * np.trace(G2 @ G2))
    return float(num / denom) if denom > 0 else 0.0


# ── PCA on distance matrix (classical MDS) ────────────────────────────────────

def dist_pca(dist_matrix, labels, title, outfile, highlight=None):
    D2 = dist_matrix ** 2
    n  = D2.shape[0]
    H  = np.eye(n) - np.ones((n, n)) / n
    B  = -0.5 * H @ D2 @ H
    eigvals, eigvecs = np.linalg.eigh(B)
    idx     = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    coords  = eigvecs[:, :2] * np.sqrt(np.maximum(eigvals[:2], 0))
    pos_var = eigvals[eigvals > 0]
    pct_var = eigvals[:2] / pos_var.sum() * 100

    colors = [sp_color(lbl) for lbl in labels]

    fig, ax = plt.subplots(figsize=(13, 10))
    ax.scatter(coords[:, 0], coords[:, 1], c=colors, s=60, zorder=3, alpha=0.85)
    if highlight:
        hi_idx = [labels.index(h) for h in highlight if h in labels]
        ax.scatter(coords[hi_idx, 0], coords[hi_idx, 1],
                   s=120, facecolors="none", edgecolors="black", linewidths=1.5, zorder=4)
    for i, lbl in enumerate(labels):
        ax.annotate(usnm(lbl), (coords[i, 0], coords[i, 1]),
                    fontsize=5.5, ha="center", va="bottom",
                    xytext=(0, 4), textcoords="offset points",
                    color=sp_color(lbl))
    ax.legend(handles=species_legend, fontsize=9, loc="best")
    ax.set_xlabel(f"PC1 ({pct_var[0]:.1f}% of variance)", fontsize=10)
    ax.set_ylabel(f"PC2 ({pct_var[1]:.1f}% of variance)", fontsize=10)
    ax.set_title(title, fontsize=11)
    ax.axhline(0, color="gray", lw=0.5, ls="--")
    ax.axvline(0, color="gray", lw=0.5, ls="--")
    ax.grid(True, alpha=0.2)
    plt.tight_layout()
    plt.savefig(outfile, dpi=150)
    plt.close()
    return pct_var


# ── Main ──────────────────────────────────────────────────────────────────────

_all_refs = sorted(
    d for d in os.listdir(EXP_ROOT)
    if os.path.isdir(os.path.join(EXP_ROOT, d, "pcd"))
)
_counts = {d: len(glob.glob(os.path.join(EXP_ROOT, d, "pcd", "*.mrk.json"))) for d in _all_refs}
_modal  = max(set(_counts.values()), key=list(_counts.values()).count)
refs    = [d for d in _all_refs if _counts[d] == _modal]
if len(refs) < len(_all_refs):
    print(f"  WARNING: excluded {len(_all_refs)-len(refs)} incomplete ref(s): "
          f"{[d for d in _all_refs if _counts[d] != _modal]}")
N = len(refs)
print(f"Processing {N} references...")

t0 = time.time()
grams = {}
for i, ref in enumerate(refs):
    pts     = load_pcd(ref)
    aligned = gpa(pts)
    grams[ref] = gram_matrix(aligned)
    if (i + 1) % 10 == 0:
        print(f"  {i+1}/{N}  ({time.time()-t0:.0f}s)")

print(f"GPA done in {time.time()-t0:.1f}s")

# ── 81×81 RV matrix ───────────────────────────────────────────────────────────
print("Computing RV matrix...")
rv_mat = np.ones((N, N))
for i in range(N):
    for j in range(i + 1, N):
        v = rv(grams[refs[i]], grams[refs[j]])
        rv_mat[i, j] = rv_mat[j, i] = v

dist_mat = np.sqrt(np.maximum(1.0 - rv_mat, 0.0))

# ── Figure 1: RV heatmap ──────────────────────────────────────────────────────
print("Figure 1: RV heatmap")
sort_idx  = np.argsort(rv_mat.sum(axis=1))[::-1]
sm_exp    = [refs[i] for i in sort_idx]
sm_usnm   = [usnm(e) for e in sm_exp]
rv_s      = rv_mat[np.ix_(sort_idx, sort_idx)]

fig, ax = plt.subplots(figsize=(16, 14))
im = ax.imshow(rv_s, cmap="RdYlGn", vmin=rv_mat[rv_mat < 1].min(), vmax=1.0,
               aspect="auto")
ax.set_xticks(range(N)); ax.set_xticklabels(sm_usnm, rotation=90, fontsize=5.5)
ax.set_yticks(range(N)); ax.set_yticklabels(sm_usnm, fontsize=5.5)
for lbl, exp in zip(ax.get_xticklabels(), sm_exp):
    lbl.set_color(sp_color(exp))
for lbl, exp in zip(ax.get_yticklabels(), sm_exp):
    lbl.set_color(sp_color(exp))
fig.colorbar(im, ax=ax, shrink=0.8, label="RV coefficient")
ax.set_title("RV coefficient matrix — pairwise morphospace similarity (great apes)\n"
             "sorted by mean RV (most central top-left)", fontsize=11)
ax.legend(handles=species_legend, fontsize=8, loc="upper right",
          bbox_to_anchor=(1.18, 1.0))
plt.tight_layout()
plt.savefig(os.path.join(REPORT, "rv_heatmap.png"), dpi=150)
plt.close()
print("  saved rv_heatmap.png")

# ── Figure 2: PCA of distance matrix ──────────────────────────────────────────
print("Figure 2: PCA of RV distance matrix")
row_means   = dist_mat.sum(axis=1) / (N - 1)
n_outliers  = min(10, max(0, N - 3))
outlier_idx = np.argsort(row_means)[-n_outliers:] if n_outliers > 0 else np.array([], dtype=int)
outliers    = [refs[i] for i in outlier_idx]

pct = dist_pca(
    dist_mat, refs,
    f"Morphospace similarity — PCA of √(1−RV) distances (great apes, {N} refs)\n"
    "Colour = species; point colour intensity = mean distance to other morphospaces",
    os.path.join(REPORT, "rv_pca.png"),
    highlight=outliers,
)
print(f"  saved rv_pca.png  (PC1={pct[0]:.1f}%, PC2={pct[1]:.1f}%)")

if n_outliers > 0:
    keep_mask  = np.argsort(row_means)[:-n_outliers]
    sub_labels = [refs[i] for i in keep_mask]
    sub_dist   = dist_mat[np.ix_(keep_mask, keep_mask)]
    outlier_usnm = [usnm(e) for e in outliers]
    pct2 = dist_pca(
        sub_dist, sub_labels,
        f"Morphospace similarity — PCA excluding {n_outliers} most dissimilar references\n"
        f"({', '.join(outlier_usnm)})",
        os.path.join(REPORT, "rv_pca_no_outliers.png"),
    )
    print(f"  saved rv_pca_no_outliers.png  (PC1={pct2[0]:.1f}%, PC2={pct2[1]:.1f}%)")
else:
    pct2 = (0.0, 0.0)
    print(f"  skipped rv_pca_no_outliers.png — only {N} refs")

# ── Figure 3: mean RV per reference ───────────────────────────────────────────
print("Figure 3: RV centrality")
mean_rv      = (rv_mat.sum(axis=1) - 1.0) / (N - 1)
sort_rv      = np.argsort(mean_rv)
sorted_refs  = [refs[i] for i in sort_rv]
sorted_usnm  = [usnm(e) for e in sorted_refs]
vals_s       = mean_rv[sort_rv]
bar_colors   = [sp_color(e) for e in sorted_refs]

fig, ax = plt.subplots(figsize=(18, 5))
ax.bar(range(N), vals_s, color=bar_colors, alpha=0.85)
ax.axhline(mean_rv.mean(), color="black", linestyle="--", linewidth=1.5,
           label=f"grand mean = {mean_rv.mean():.4f}")
ax.set_xticks(range(N))
ax.set_xticklabels(sorted_usnm, rotation=90, fontsize=6)
for lbl, exp in zip(ax.get_xticklabels(), sorted_refs):
    lbl.set_color(sp_color(exp))
ax.set_ylabel("Mean RV coefficient to all other morphospaces")
ax.set_title("Per-reference morphospace centrality — sorted ascending (great apes)\n"
             "Higher = more representative morphospace; lower = idiosyncratic")
ax.legend(handles=species_legend + [ax.get_legend_handles_labels()[0][0]], fontsize=8)
ax.grid(True, alpha=0.3, axis="y")
plt.tight_layout()
plt.savefig(os.path.join(REPORT, "rv_centrality.png"), dpi=150)
plt.close()
print("  saved rv_centrality.png")

# ── Summary text ──────────────────────────────────────────────────────────────
lines = []
def log(s=""):
    print(s); lines.append(s)

log("=" * 70)
log("RV COEFFICIENT ANALYSIS — MORPHOSPACE SIMILARITY (GREAT APES)")
log("=" * 70)

off = rv_mat[np.triu_indices(N, k=1)]
log(f"\nRV coefficient (all pairs, n={len(off)}):")
log(f"  min    : {off.min():.6f}")
log(f"  median : {np.median(off):.6f}")
log(f"  mean   : {off.mean():.6f}")
log(f"  max    : {off.max():.6f}")
log(f"  SD     : {off.std():.6f}")
log(f"  CV     : {off.std()/off.mean()*100:.2f}%")

log(f"\nMost central morphospaces (highest mean RV):")
for i in np.argsort(mean_rv)[-10:][::-1]:
    log(f"  {usnm(refs[i]):<20} ({SPECIES_SHORT.get(exp_to_sp.get(refs[i],''),'?')})  mean RV = {mean_rv[i]:.6f}")

log(f"\nMost idiosyncratic morphospaces (lowest mean RV):")
for i in np.argsort(mean_rv)[:10]:
    log(f"  {usnm(refs[i]):<20} ({SPECIES_SHORT.get(exp_to_sp.get(refs[i],''),'?')})  mean RV = {mean_rv[i]:.6f}")

log(f"\nPC1 variance explained: {pct[0]:.1f}%  (full {N}-ref PCA)")
log(f"PC2 variance explained: {pct[1]:.1f}%")

if n_outliers > 0:
    log(f"\nOutliers excluded in second PCA: {', '.join(outlier_usnm)}")
    log(f"PC1 variance explained: {pct2[0]:.1f}%  ({N-n_outliers}-ref PCA)")
    log(f"PC2 variance explained: {pct2[1]:.1f}%")

log("=" * 70)

out_txt = os.path.join(REPORT, "rv_summary.txt")
with open(out_txt, "w") as f:
    f.write("\n".join(lines) + "\n")

print(f"\nAll outputs in {REPORT}/")
print(f"Total time: {time.time()-t0:.1f}s")
