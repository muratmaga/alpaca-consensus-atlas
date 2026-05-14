#!/usr/bin/env python3
"""Render the RV / CS-corr / PD-corr heatmaps with references sorted by species.

Produces three NEW PNGs alongside the existing report (does not overwrite):
    rv_heatmap_by_species.png
    cs_corr_heatmap_by_species.png
    pd_corr_heatmap_by_species.png

Within each species block the references are sub-sorted by their mean
correlation/RV to all other refs (most central first), so the diagonal blocks
read like the original plots but blocks are species-aligned.
"""
import os, json, glob, csv
from itertools import combinations
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D

EXP_ROOT    = os.environ.get("EXP_ROOT",    "/home2/maga/box/PI_Maga/SI_great_ape/Models/gpa_results")
SPECIES_CSV = os.environ.get("SPECIES_CSV", "/home2/maga/box/PI_Maga/SI_great_ape/Models/species_map.csv")
REPORT      = os.path.join(EXP_ROOT, "report")

SPECIES_COLORS = {
    "Gorilla":         "#2196F3",
    "Pan_troglodytes": "#4CAF50",
    "Pongo_pygmaeus":  "#FF5722",
}
SPECIES_SHORT = {"Gorilla": "Gorilla", "Pan_troglodytes": "Pan", "Pongo_pygmaeus": "Pongo"}
SPECIES_ORDER = ["Gorilla", "Pan_troglodytes", "Pongo_pygmaeus"]

species_legend = [
    Line2D([0],[0], marker="o", color="w", markerfacecolor=c, markersize=8,
           label=SPECIES_SHORT[s])
    for s, c in SPECIES_COLORS.items()
]

fname_to_sp = {row["filename"]: row["species"]
               for row in csv.DictReader(open(SPECIES_CSV))}

exp_fname, exp_sp = {}, {}
for ref_txt in sorted(glob.glob(os.path.join(EXP_ROOT, "exp_*/reference.txt"))):
    exp = os.path.basename(os.path.dirname(ref_txt))
    fn  = open(ref_txt).read().strip()
    exp_fname[exp] = fn
    exp_sp[exp]    = fname_to_sp.get(fn, "unknown")


# ── Load PCD data, GPA, compute matrices ──────────────────────────────────────
def load_pcd(ref):
    files = sorted(glob.glob(os.path.join(EXP_ROOT, ref, "pcd", "*.mrk.json")))
    blocks, fns = [], []
    for f in files:
        d = json.load(open(f))
        blocks.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
        fns.append(os.path.basename(f).replace(".mrk.json", ".ply"))
    return np.array(blocks, dtype=np.float64), fns


def gpa(X, max_iter=200, tol=1e-10):
    X = X.copy()
    X -= X.mean(axis=1, keepdims=True)
    cs = np.sqrt((X**2).sum(axis=(1,2), keepdims=True))
    cs[cs == 0] = 1.0; X /= cs
    mu = X.mean(axis=0); n = np.sqrt((mu**2).sum())
    if n > 0: mu /= n
    for _ in range(max_iter):
        mp = mu.copy()
        for i in range(len(X)):
            H = X[i].T @ mu; U, _, Vt = np.linalg.svd(H)
            d = np.linalg.det(Vt.T @ U.T)
            R = Vt.T @ np.diag([1., 1., d]) @ U.T
            X[i] = X[i] @ R.T
        mu = X.mean(axis=0); n = np.sqrt((mu**2).sum())
        if n > 0: mu /= n
        if np.sqrt(((mu - mp)**2).sum()) < tol: break
    return X


def gram(X):
    F = X.reshape(X.shape[0], -1); F = F - F.mean(0)
    return F @ F.T


def rv(G1, G2):
    num = np.trace(G1 @ G2); den = np.sqrt(np.trace(G1@G1) * np.trace(G2@G2))
    return float(num/den) if den > 0 else 0.0


def pairwise_pd(aligned):
    F = aligned.reshape(aligned.shape[0], -1)
    return np.array([np.sqrt(((F[i]-F[j])**2).sum()) for i,j in combinations(range(F.shape[0]), 2)])


print("Loading PCDs and computing RV / CS / PD ...")
_refs_all = sorted(d for d in os.listdir(EXP_ROOT)
                   if os.path.isdir(os.path.join(EXP_ROOT, d, "pcd")))
# Use only refs with the modal specimen count
_counts   = {d: len(glob.glob(os.path.join(EXP_ROOT, d, "pcd", "*.mrk.json"))) for d in _refs_all}
_modal    = max(set(_counts.values()), key=list(_counts.values()).count)
refs      = [d for d in _refs_all if _counts[d] == _modal]
N         = len(refs)

# Build CS and PD vectors per ref; also gather Gram matrices for RV
grams = {}
CS_mat, PD_mat = [], []
specimen_fns = None
for i, r in enumerate(refs):
    cfgs, fns = load_pcd(r)
    if specimen_fns is None:
        specimen_fns = fns
    p = cfgs.shape[1]
    cs = np.sqrt(((cfgs - cfgs.mean(axis=1, keepdims=True))**2).sum(axis=(1,2)) / p)
    aligned = gpa(cfgs)
    pd = pairwise_pd(aligned)
    CS_mat.append(cs)
    PD_mat.append(pd)
    grams[r] = gram(aligned)
    if (i + 1) % 10 == 0:
        print(f"  {i+1}/{N}")
CS_mat = np.array(CS_mat)
PD_mat = np.array(PD_mat)

print("Computing RV matrix ...")
rv_mat = np.ones((N, N))
for i in range(N):
    for j in range(i+1, N):
        v = rv(grams[refs[i]], grams[refs[j]])
        rv_mat[i, j] = rv_mat[j, i] = v

cs_corr = np.corrcoef(CS_mat)
pd_corr = np.corrcoef(PD_mat)


# ── Species sort: within each species, sort by mean similarity to others ──────
def species_sort_order(mat, refs, exp_sp):
    """Return indices that group by species (Gorilla, Pan, Pongo), within each
    species sorted by mean of mat row descending."""
    mean_per_ref = mat.sum(axis=1) - np.diag(mat)
    mean_per_ref /= (mat.shape[0] - 1)
    out = []
    for sp in SPECIES_ORDER:
        idxs = [i for i, r in enumerate(refs) if exp_sp.get(r) == sp]
        idxs.sort(key=lambda i: -mean_per_ref[i])
        out.extend(idxs)
    return out


def usnm(exp): return os.path.splitext(exp_fname[exp])[0]
def sp_col(exp): return SPECIES_COLORS.get(exp_sp.get(exp), "gray")


def render_heatmap(mat, refs, sort_idx, title, outfile, cmap="RdYlGn",
                   discrete=False, label="value", vmin_floor=None):
    sm   = [refs[i] for i in sort_idx]
    M    = mat[np.ix_(sort_idx, sort_idx)]
    lbls = [usnm(e) for e in sm]

    off_vals = mat[np.triu_indices(len(refs), k=1)]
    vmin = (np.floor(off_vals.min()*100)/100) if vmin_floor is None else vmin_floor
    vmax = 1.0

    fig, ax = plt.subplots(figsize=(16, 14))
    if discrete:
        n_levels = 15
        step = (vmax - vmin) / n_levels
        base = cm.get_cmap(cmap)
        colors = [base(i / (n_levels-1)) for i in range(n_levels)]
        dcmap = ListedColormap(colors)
        bounds = np.linspace(vmin - step/2, vmax + step/2, n_levels + 1)
        ticks  = np.linspace(vmin, vmax, n_levels)
        norm = BoundaryNorm(bounds, ncolors=n_levels, clip=True)
        im = ax.imshow(M, cmap=dcmap, norm=norm, aspect="auto")
        cbar = fig.colorbar(im, ax=ax, shrink=0.8, label=label,
                            boundaries=bounds, ticks=ticks)
        cbar.ax.set_yticklabels([f"{v:.3f}" for v in ticks], fontsize=8)
    else:
        im = ax.imshow(M, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
        fig.colorbar(im, ax=ax, shrink=0.8, label=label)

    ax.set_xticks(range(len(lbls)))
    ax.set_xticklabels(lbls, rotation=90, fontsize=5.5)
    ax.set_yticks(range(len(lbls)))
    ax.set_yticklabels(lbls, fontsize=5.5)
    for tl, exp in zip(ax.get_xticklabels(), sm): tl.set_color(sp_col(exp))
    for tl, exp in zip(ax.get_yticklabels(), sm): tl.set_color(sp_col(exp))

    # Draw block separators between species groups
    sp_seq  = [exp_sp[e] for e in sm]
    edges = [i for i in range(1, len(sp_seq)) if sp_seq[i] != sp_seq[i-1]]
    for e in edges:
        ax.axhline(e - 0.5, color="black", lw=1.0)
        ax.axvline(e - 0.5, color="black", lw=1.0)

    ax.set_title(title, fontsize=11)
    ax.legend(handles=species_legend, fontsize=8, loc="upper right",
              bbox_to_anchor=(1.18, 1.0))
    plt.tight_layout()
    plt.savefig(outfile, dpi=150)
    plt.close()
    print(f"  saved {os.path.basename(outfile)}")


print("Rendering species-sorted heatmaps ...")
order_rv = species_sort_order(rv_mat,  refs, exp_sp)
order_cs = species_sort_order(cs_corr, refs, exp_sp)
order_pd = species_sort_order(pd_corr, refs, exp_sp)

render_heatmap(
    rv_mat, refs, order_rv,
    "RV coefficient matrix — pairwise morphospace similarity (great apes)\n"
    "sorted by species; within-species: most central top-left",
    os.path.join(REPORT, "rv_heatmap_by_species.png"),
    cmap="RdYlGn", discrete=False, label="RV coefficient",
    vmin_floor=rv_mat[rv_mat < 1].min(),
)

render_heatmap(
    cs_corr, refs, order_cs,
    f"Cross-ref correlation of centroid sizes (sorted by species)\n"
    f"Each cell = Pearson r between {len(specimen_fns)}-specimen CS vectors of two refs",
    os.path.join(REPORT, "cs_corr_heatmap_by_species.png"),
    cmap="coolwarm", discrete=True, label="Pearson r",
)

render_heatmap(
    pd_corr, refs, order_pd,
    f"Cross-ref correlation of pairwise Procrustes distances (sorted by species)\n"
    f"Each cell = Pearson r between PD vectors of two refs",
    os.path.join(REPORT, "pd_corr_heatmap_by_species.png"),
    cmap="coolwarm", discrete=True, label="Pearson r",
)

print(f"Done. Output in {REPORT}/")
