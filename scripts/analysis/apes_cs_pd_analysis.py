#!/usr/bin/env python3
"""Centroid size and pairwise Procrustes distance analysis across 81 ape references.

For each of the 81 reference atlases:
  - Centroid size (CS) per specimen (from raw, translated-but-unscaled configs)
  - Pairwise Procrustes distances (PD) between all C(81,2)=3240 specimen pairs
    (from GPA-aligned, size-normalised configs)

Then:
  - Per-specimen spread of CS across refs  (SD, CV)
  - Per-pair spread of PD across refs      (SD, CV)
  - Cross-ref Pearson correlation of CS vectors and PD vectors
  - Summary figures

Outputs written to EXP_ROOT/report/.

Usage:
    python3 apes_cs_pd_analysis.py
    EXP_ROOT=/path/to/gpa_results python3 apes_cs_pd_analysis.py
"""

import os, json, glob, time
import numpy as np
from itertools import combinations
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

EXP_ROOT    = os.environ.get(
    "EXP_ROOT",
    "/home2/maga/box/PI_Maga/SI_great_ape/Models_ds/gpa_results"
)
SPECIES_CSV = os.environ.get(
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

def _build_species_map():
    import csv as _csv
    fname_to_sp  = {}
    with open(SPECIES_CSV) as fh:
        for row in _csv.DictReader(fh):
            fname_to_sp[row["filename"]] = row["species"]
    exp_to_usnm = {}
    exp_to_sp   = {}
    for ref_txt in glob.glob(os.path.join(EXP_ROOT, "exp_*/reference.txt")):
        exp   = os.path.basename(os.path.dirname(ref_txt))
        fname = open(ref_txt).read().strip()
        exp_to_usnm[exp] = os.path.splitext(fname)[0]
        exp_to_sp[exp]   = fname_to_sp.get(fname, "unknown")
    # specimen-level map: "USNM013965.mrk" -> species
    spec_to_sp = {}
    for fname, sp in fname_to_sp.items():
        stem = os.path.splitext(fname)[0]   # USNM013965
        spec_to_sp[stem + ".mrk"] = sp
    return exp_to_usnm, exp_to_sp, spec_to_sp

exp_to_usnm, exp_to_sp, spec_to_sp = _build_species_map()

def usnm(exp):
    return exp_to_usnm.get(exp, exp)

def sp_color(exp):
    return SPECIES_COLORS.get(exp_to_sp.get(exp, ""), "gray")

def spec_color(spec):
    return SPECIES_COLORS.get(spec_to_sp.get(spec, ""), "gray")

species_legend = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8,
           label=SPECIES_SHORT[s])
    for s, c in SPECIES_COLORS.items()
]


# ── helpers ───────────────────────────────────────────────────────────────────

def load_pcd(ref):
    files = sorted(glob.glob(os.path.join(EXP_ROOT, ref, "pcd", "*.mrk.json")))
    blocks = []
    for f in files:
        with open(f) as fh:
            d = json.load(fh)
        blocks.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
    return np.array(blocks, dtype=np.float64)


def centroid_sizes(configs):
    X = configs - configs.mean(axis=1, keepdims=True)
    return np.sqrt((X ** 2).sum(axis=(1, 2)))


def gpa(configs, max_iter=200, tol=1e-10):
    X = configs.copy()
    X -= X.mean(axis=1, keepdims=True)
    cs = np.sqrt((X ** 2).sum(axis=(1, 2), keepdims=True))
    cs[cs == 0] = 1.0
    X /= cs
    mu = X.mean(axis=0)
    nrm = np.sqrt((mu ** 2).sum())
    if nrm > 0:
        mu /= nrm
    for _ in range(max_iter):
        mu_prev = mu.copy()
        for i in range(len(X)):
            H = X[i].T @ mu
            U, _, Vt = np.linalg.svd(H)
            d = np.linalg.det(Vt.T @ U.T)
            R = Vt.T @ np.diag([1., 1., d]) @ U.T
            X[i] = X[i] @ R.T
        mu = X.mean(axis=0)
        nrm = np.sqrt((mu ** 2).sum())
        if nrm > 0:
            mu /= nrm
        if np.sqrt(((mu - mu_prev) ** 2).sum()) < tol:
            break
    return X


def proc_distances(aligned):
    n = aligned.shape[0]
    X = aligned.reshape(n, -1)
    dists = []
    for i, j in combinations(range(n), 2):
        dists.append(np.sqrt(((X[i] - X[j]) ** 2).sum()))
    return np.array(dists)


def pairwise_correlation_matrix(mat):
    Z = mat - mat.mean(axis=1, keepdims=True)
    norms = np.sqrt((Z ** 2).sum(axis=1, keepdims=True))
    norms[norms == 0] = 1.0
    Z /= norms
    return Z @ Z.T


# ── collect data ──────────────────────────────────────────────────────────────

_all_refs = sorted(
    d for d in os.listdir(EXP_ROOT)
    if os.path.isdir(os.path.join(EXP_ROOT, d, "pcd"))
)
# keep only experiments with the modal specimen count (drops incomplete runs)
_counts = {d: len(glob.glob(os.path.join(EXP_ROOT, d, "pcd", "*.mrk.json"))) for d in _all_refs}
_modal  = max(set(_counts.values()), key=list(_counts.values()).count)
refs    = [d for d in _all_refs if _counts[d] == _modal]
if len(refs) < len(_all_refs):
    print(f"  WARNING: excluded {len(_all_refs)-len(refs)} incomplete ref(s): "
          f"{[d for d in _all_refs if _counts[d] != _modal]}")
N = len(refs)

spec_files = sorted(glob.glob(os.path.join(EXP_ROOT, refs[0], "pcd", "*.mrk.json")))
specimens  = [os.path.splitext(os.path.basename(f))[0] for f in spec_files]
n_spec     = len(specimens)
n_pairs    = n_spec * (n_spec - 1) // 2
pair_labels = [(specimens[i], specimens[j]) for i, j in combinations(range(n_spec), 2)]

CS_mat = np.zeros((N, n_spec))
PD_mat = np.zeros((N, n_pairs))

print(f"Processing {N} refs  ({n_spec} specimens, {n_pairs} pairs)...")
t0 = time.time()

for ri, ref in enumerate(refs):
    pts            = load_pcd(ref)
    CS_mat[ri]     = centroid_sizes(pts)
    aligned        = gpa(pts)
    PD_mat[ri]     = proc_distances(aligned)
    if (ri + 1) % 10 == 0:
        print(f"  {ri+1}/{N}  ({time.time()-t0:.0f}s)")

print(f"Done in {time.time()-t0:.1f}s")


# ── spread analysis ───────────────────────────────────────────────────────────

cs_mean = CS_mat.mean(axis=0)
cs_sd   = CS_mat.std(axis=0)
cs_cv   = cs_sd / cs_mean * 100

pd_mean = PD_mat.mean(axis=0)
pd_sd   = PD_mat.std(axis=0)
pd_cv   = pd_sd / pd_mean * 100

cs_corr = pairwise_correlation_matrix(CS_mat)
pd_corr = pairwise_correlation_matrix(PD_mat)


# ── Figure 1: CS spread per specimen ─────────────────────────────────────────
print("Figure 1: CS spread")

sort_cs = np.argsort(cs_mean)
fig, axes = plt.subplots(1, 2, figsize=(18, 5))

sorted_specs      = [specimens[i] for i in sort_cs]
sorted_spec_colors = [spec_color(s) for s in sorted_specs]

ax = axes[0]
ax.bar(range(n_spec), cs_mean[sort_cs],
       yerr=cs_sd[sort_cs], capsize=2, color=sorted_spec_colors, alpha=0.85, ecolor="gray")
ax.set_xticks(range(n_spec))
ax.set_xticklabels(sorted_specs, rotation=90, fontsize=5.5)
for lbl, spec in zip(ax.get_xticklabels(), sorted_specs):
    lbl.set_color(spec_color(spec))
ax.set_ylabel(f"Centroid size (mm, mean ± SD across {N} refs)")
ax.set_title(f"Centroid size per specimen — sorted by mean\nerror bars = SD across {N} reference atlases")
ax.legend(handles=species_legend, fontsize=8, loc="upper left")
ax.grid(True, alpha=0.3, axis="y")

ax = axes[1]
ax.hist(cs_cv, bins=20, color="steelblue", alpha=0.8, edgecolor="white")
ax.axvline(cs_cv.mean(), color="navy", linestyle="--",
           label=f"mean CV = {cs_cv.mean():.3f}%")
ax.set_xlabel(f"CV of centroid size across {N} refs (%)")
ax.set_ylabel("Number of specimens")
ax.set_title("Spread of centroid size estimates across references\n(CV per specimen)")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(os.path.join(REPORT, "cs_spread.png"), dpi=150)
plt.close()
print("  saved cs_spread.png")


# ── Figure 2: PD spread per pair ─────────────────────────────────────────────
print("Figure 2: PD spread")

fig, axes = plt.subplots(1, 2, figsize=(13, 5))

ax = axes[0]
ax.scatter(pd_mean, pd_cv, s=3, alpha=0.4, color="steelblue")
ax.set_xlabel("Mean pairwise Procrustes distance")
ax.set_ylabel(f"CV across {N} refs (%)")
ax.set_title(f"Pairwise Procrustes distance spread\nCV vs mean distance (n={n_pairs} pairs)")
ax.grid(True, alpha=0.3)
top_cv_idx = np.argsort(pd_cv)[-5:]
for idx in top_cv_idx:
    ax.annotate(f"{pair_labels[idx][0]}–{pair_labels[idx][1]}",
                (pd_mean[idx], pd_cv[idx]), fontsize=5, ha="left",
                xytext=(3, 0), textcoords="offset points")

ax = axes[1]
ax.hist(pd_cv, bins=40, color="steelblue", alpha=0.8, edgecolor="white")
ax.axvline(pd_cv.mean(), color="navy", linestyle="--",
           label=f"mean CV = {pd_cv.mean():.3f}%")
ax.set_xlabel(f"CV of pairwise Procrustes distance across {N} refs (%)")
ax.set_ylabel("Number of pairs")
ax.set_title("Distribution of pairwise distance CV")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig(os.path.join(REPORT, "pd_spread.png"), dpi=150)
plt.close()
print("  saved pd_spread.png")


# ── Figure 3: cross-ref correlation heatmaps ──────────────────────────────────
print("Figure 3: cross-ref correlation heatmaps")

def corr_heatmap(corr, refs, title, outfile):
    import matplotlib.cm as cm
    from matplotlib.colors import BoundaryNorm, ListedColormap

    sort_idx = np.argsort(corr.sum(axis=1))[::-1]
    cs       = corr[np.ix_(sort_idx, sort_idx)]
    sl_exp   = [refs[i] for i in sort_idx]
    sl_usnm  = [usnm(e) for e in sl_exp]

    off_vals = corr[np.triu_indices(len(refs), k=1)]
    vmin     = np.floor(off_vals.min() * 100) / 100
    vmax     = 1.0
    n_levels = 15
    step     = (vmax - vmin) / n_levels

    base_cmap     = cm.get_cmap("coolwarm")
    colors        = [base_cmap(i / (n_levels - 1)) for i in range(n_levels)]
    discrete_cmap = ListedColormap(colors)
    boundaries    = np.linspace(vmin - step / 2, vmax + step / 2, n_levels + 1)
    ticks         = np.linspace(vmin, vmax, n_levels)
    norm = BoundaryNorm(boundaries, ncolors=n_levels, clip=True)

    fig, ax = plt.subplots(figsize=(16, 14))
    im = ax.imshow(cs, cmap=discrete_cmap, norm=norm, aspect="auto")

    ax.set_xticks(range(len(sl_usnm)))
    ax.set_xticklabels(sl_usnm, rotation=90, fontsize=5.5)
    ax.set_yticks(range(len(sl_usnm)))
    ax.set_yticklabels(sl_usnm, fontsize=5.5)

    # color tick labels by species
    for lbl, exp in zip(ax.get_xticklabels(), sl_exp):
        lbl.set_color(sp_color(exp))
    for lbl, exp in zip(ax.get_yticklabels(), sl_exp):
        lbl.set_color(sp_color(exp))

    cbar = fig.colorbar(im, ax=ax, shrink=0.8, label="Pearson r",
                        boundaries=boundaries, ticks=ticks)
    cbar.ax.set_yticklabels([f"{v:.3f}" for v in ticks], fontsize=8)
    ax.set_title(title, fontsize=11)
    ax.legend(handles=species_legend, fontsize=8, loc="upper right",
              bbox_to_anchor=(1.18, 1.0))
    plt.tight_layout()
    plt.savefig(outfile, dpi=150)
    plt.close()

corr_heatmap(cs_corr, refs,
             f"Cross-ref correlation of centroid sizes\n"
             f"Each cell = Pearson r between {n_spec}-specimen CS vectors of two refs",
             os.path.join(REPORT, "cs_corr_heatmap.png"))
print("  saved cs_corr_heatmap.png")

corr_heatmap(pd_corr, refs,
             f"Cross-ref correlation of pairwise Procrustes distances\n"
             f"Each cell = Pearson r between {n_pairs}-pair PD vectors of two refs",
             os.path.join(REPORT, "pd_corr_heatmap.png"))
print("  saved pd_corr_heatmap.png")


# ── Figure 4: CS vs PD mean correlation per ref ───────────────────────────────
print("Figure 4: CS vs PD mean correlation per ref")

cs_mean_corr = (cs_corr.sum(axis=1) - 1.0) / (N - 1)
pd_mean_corr = (pd_corr.sum(axis=1) - 1.0) / (N - 1)

sort_idx      = np.argsort(cs_mean_corr)
sorted_refs   = [refs[i] for i in sort_idx]
sorted_usnm   = [usnm(e) for e in sorted_refs]
sorted_colors = [sp_color(e) for e in sorted_refs]

fig, axes = plt.subplots(2, 1, figsize=(18, 8), sharex=True)

for ax, vals, ylabel, title in zip(
    axes,
    [cs_mean_corr[sort_idx], pd_mean_corr[sort_idx]],
    ["Mean Pearson r (CS)", "Mean Pearson r (PD)"],
    ["Centroid size — mean cross-ref correlation (sorted)",
     "Pairwise Procrustes distance — mean cross-ref correlation"],
):
    ax.bar(range(N), vals, color=sorted_colors, alpha=0.85)
    ax.axhline(vals.mean(), color="black", linestyle="--", linewidth=1.2,
               label=f"mean = {vals.mean():.6f}")
    ax.set_xticks(range(N))
    ax.set_xticklabels(sorted_usnm, rotation=90, fontsize=6)
    for lbl, exp in zip(ax.get_xticklabels(), sorted_refs):
        lbl.set_color(sp_color(exp))
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(handles=species_legend + [ax.get_legend_handles_labels()[0][0]], fontsize=8)
    ax.grid(True, alpha=0.3, axis="y")

plt.tight_layout()
plt.savefig(os.path.join(REPORT, "cs_pd_mean_corr.png"), dpi=150)
plt.close()
print("  saved cs_pd_mean_corr.png")


# ── Summary ───────────────────────────────────────────────────────────────────
lines = []
def log(s=""):
    print(s); lines.append(s)

log("=" * 70)
log("CENTROID SIZE AND PROCRUSTES DISTANCE — SPREAD AND CORRELATION")
log(f"Great apes: {N} refs, {n_spec} specimens, {n_pairs} pairs")
log("=" * 70)

log("\n--- Centroid Size ---")
log(f"  Per-specimen CV across {N} refs:")
log(f"    min    : {cs_cv.min():.4f}%")
log(f"    mean   : {cs_cv.mean():.4f}%")
log(f"    median : {np.median(cs_cv):.4f}%")
log(f"    max    : {cs_cv.max():.4f}%")
log(f"\n  Most variable specimens (highest CV):")
for i in np.argsort(cs_cv)[-5:][::-1]:
    log(f"    {specimens[i]:<25}  CV={cs_cv[i]:.4f}%  mean CS={cs_mean[i]:.3f}")
log(f"\n  Cross-ref Pearson r (CS vectors):")
off = cs_corr[np.triu_indices(N, k=1)]
log(f"    min={off.min():.6f}  mean={off.mean():.6f}  max={off.max():.6f}")
log(f"\n  Lowest mean CS correlation (most idiosyncratic):")
for i in np.argsort(cs_mean_corr)[:5]:
    log(f"    {refs[i]:<25}  mean r={cs_mean_corr[i]:.6f}")

log("\n--- Pairwise Procrustes Distances ---")
log(f"  Per-pair CV across {N} refs:")
log(f"    min    : {pd_cv.min():.4f}%")
log(f"    mean   : {pd_cv.mean():.4f}%")
log(f"    median : {np.median(pd_cv):.4f}%")
log(f"    max    : {pd_cv.max():.4f}%")
log(f"\n  Most variable pairs (highest CV):")
for i in np.argsort(pd_cv)[-5:][::-1]:
    a, b = pair_labels[i]
    log(f"    {a} — {b:<20}  CV={pd_cv[i]:.4f}%")
log(f"\n  Cross-ref Pearson r (PD vectors):")
off2 = pd_corr[np.triu_indices(N, k=1)]
log(f"    min={off2.min():.6f}  mean={off2.mean():.6f}  max={off2.max():.6f}")
log(f"\n  Lowest mean PD correlation (most idiosyncratic):")
for i in np.argsort(pd_mean_corr)[:5]:
    log(f"    {refs[i]:<25}  mean r={pd_mean_corr[i]:.6f}")

log("=" * 70)

with open(os.path.join(REPORT, "cs_pd_summary.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")

print(f"\nAll outputs in {REPORT}/")
print(f"Total time: {time.time()-t0:.1f}s")
