#!/usr/bin/env python3
"""Statistical analysis and figures for the 81-reference mouse strain atlas experiment.

Reads analysis.json (per-experiment) and atlas_pairwise.json from EXP_ROOT.

Outputs (all written to EXP_ROOT/report/):
  convergence.png         — convergence curves for all 81 experiments
  atlas_pca.png           — atlas shape-space PCA (81×81 pairwise distances)
  atlas_pca_no_outliers.png
  pairwise_rowmeans.png   — per-reference mean distance to all other atlases
  specimen_fit.png        — distribution of specimen→atlas distances per reference
  summary_stats.txt       — numerical summary + statistical tests

Usage:
    python3 apes_report.py
    EXP_ROOT=/path/to/gpa_results python3 apes_report.py
"""

import os
import json
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from scipy import stats

EXP_ROOT    = os.environ.get("EXP_ROOT",    "/home2/maga/box/PI_Maga/SI_great_ape/Models_ds/gpa_results")
SPECIES_CSV = os.environ.get("SPECIES_CSV", "/home2/maga/box/PI_Maga/SI_great_ape/Models/species_map.csv")
REPORT      = os.path.join(EXP_ROOT, "report")
os.makedirs(REPORT, exist_ok=True)

SPECIES_COLORS = {"Mouse": "#555555"}
SPECIES_SHORT = {"Mouse": "Mouse"}


# ── Build exp → species mapping ───────────────────────────────────────────────
def _build_species_map():
    import csv as _csv
    fname_to_sp = {}
    with open(SPECIES_CSV) as fh:
        for row in _csv.DictReader(fh):
            fname_to_sp[row["filename"]] = row["species"]
    exp_to_sp, exp_to_usnm = {}, {}
    for ref_txt in glob.glob(os.path.join(EXP_ROOT, "exp_*/reference.txt")):
        exp = os.path.basename(os.path.dirname(ref_txt))
        fname = open(ref_txt).read().strip()
        exp_to_sp[exp]   = fname_to_sp.get(fname, "unknown")
        exp_to_usnm[exp] = os.path.splitext(fname)[0]
    return exp_to_sp, exp_to_usnm

exp_species, exp_to_usnm = _build_species_map()


def sp_color(exp):
    return SPECIES_COLORS.get(exp_species.get(exp, "unknown"), "gray")

def sp_label(exp):
    return exp_to_usnm.get(exp, exp)


# ── Load data ─────────────────────────────────────────────────────────────────
print("Loading data...")

exp_data = {}
for f in sorted(glob.glob(os.path.join(EXP_ROOT, "exp_*/analysis.json"))):
    ref = os.path.basename(os.path.dirname(f))
    with open(f) as fh:
        exp_data[ref] = json.load(fh)

refs = sorted(exp_data.keys())
N    = len(refs)
print(f"  {N} experiments loaded")

_pw_full = os.path.join(EXP_ROOT, "atlas_pairwise.json")
_pw_ds   = os.path.join(EXP_ROOT, "atlas_pairwise_downsampled.json")
_pw_path = _pw_full if os.path.exists(_pw_full) else _pw_ds
print(f"  using pairwise matrix: {os.path.basename(_pw_path)}")
with open(_pw_path) as f:
    pw_data = json.load(f)
pw_labels = pw_data["labels"]
pw_matrix = np.array(pw_data["matrix"])

species_legend = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8, label=SPECIES_SHORT[s])
    for s, c in SPECIES_COLORS.items()
]


# ── 1. Convergence curves ─────────────────────────────────────────────────────
print("Figure 1: convergence curves")

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

ax = axes[0]
conv_arrays = []
step_from, step_to = None, None
for ref in refs:
    steps  = exp_data[ref]["convergence"]
    values = [s["rms_mm"] for s in steps]
    if step_from is None:
        step_from = [s["from"] for s in steps]
        step_to   = [s["to"]   for s in steps]
    conv_arrays.append(values)
    ax.plot(range(len(values)), values, alpha=0.3, linewidth=0.9, color=sp_color(ref))

conv_arr = np.array(conv_arrays)

# Compact transition labels: "raw→smoothed", "smoothed→iter00", ...
def _short(name):
    return {"original": "raw",
            "reference_smoothed": "smoothed",
            "consensus_atlas": "final"}.get(name, name)
step_labels = [f"{_short(a)} → {_short(b)}" for a, b in zip(step_from, step_to)]

ax.plot(range(conv_arr.shape[1]), conv_arr.mean(axis=0),
        color="black", linewidth=2.2, label="mean", zorder=5)
ax.fill_between(range(conv_arr.shape[1]),
                conv_arr.mean(0) - conv_arr.std(0),
                conv_arr.mean(0) + conv_arr.std(0),
                alpha=0.15, color="black", label="±1 SD")
ax.set_xticks(range(len(step_labels)))
ax.set_xticklabels(step_labels, rotation=35, ha="right", fontsize=8)
ax.set_ylabel("RMS displacement (mm)")
ax.set_title(f"Atlas convergence — all {N} references (mouse strains)")
ax.legend(fontsize=8, loc="upper right")
ax.grid(True, alpha=0.3)

ax = axes[1]
iter_data = [conv_arr[:, i] for i in range(conv_arr.shape[1])]
bp = ax.boxplot(iter_data, patch_artist=True, notch=False)
for patch in bp["boxes"]:
    patch.set_facecolor("lightsteelblue")
    patch.set_alpha(0.8)
ax.set_xticks(range(1, len(step_labels) + 1))
ax.set_xticklabels(step_labels, rotation=35, ha="right", fontsize=8)
ax.set_ylabel("RMS displacement (mm)")
ax.set_title("Convergence step distribution")
ax.grid(True, alpha=0.3, axis="y")

plt.tight_layout()
plt.savefig(os.path.join(REPORT, "convergence.png"), dpi=150)
plt.close()
print("  saved convergence.png")

# ── 2. PCA of inter-atlas distances ──────────────────────────────────────────
print("Figure 2: atlas shape-space PCA")

row_means = pw_matrix.sum(axis=1) / (N - 1)
sort_idx  = np.argsort(row_means)


def _atlas_pca(matrix, labels, title, outfile):
    D2 = matrix ** 2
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
    for i, lbl in enumerate(labels):
        ax.annotate(sp_label(lbl), (coords[i, 0], coords[i, 1]),
                    fontsize=5.5, ha="center", va="bottom",
                    xytext=(0, 4), textcoords="offset points", color=sp_color(lbl))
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


pct = _atlas_pca(pw_matrix, pw_labels,
                 f"Atlas shape space — PCA of {N}×{N} pairwise distances (mouse strains)",
                 os.path.join(REPORT, "atlas_pca.png"))
print(f"  saved atlas_pca.png  (PC1={pct[0]:.1f}%, PC2={pct[1]:.1f}%)")

n_outliers  = min(10, max(0, N - 3))   # leave at least 3 refs for the PCA
if n_outliers > 0:
    keep_mask   = np.argsort(row_means)[:-n_outliers]
    sub_labels  = [pw_labels[i] for i in keep_mask]
    sub_matrix  = pw_matrix[np.ix_(keep_mask, keep_mask)]
    excluded    = [pw_labels[i] for i in np.argsort(row_means)[-n_outliers:]]
    pct2 = _atlas_pca(sub_matrix, sub_labels,
                      f"Atlas shape space — PCA excluding {n_outliers} highest outliers\n"
                      f"({', '.join(excluded)})",
                      os.path.join(REPORT, "atlas_pca_no_outliers.png"))
    print(f"  saved atlas_pca_no_outliers.png  (PC1={pct2[0]:.1f}%, PC2={pct2[1]:.1f}%)")
else:
    print(f"  skipped atlas_pca_no_outliers.png — only {N} refs, not enough to exclude outliers")

# ── 3. Per-reference centrality bar chart ─────────────────────────────────────
print("Figure 3: per-reference centrality")

sorted_labels = [pw_labels[i] for i in sort_idx]
mean_dists    = row_means[sort_idx]
bar_colors    = [sp_color(lbl) for lbl in sorted_labels]

fig, ax = plt.subplots(figsize=(18, 5))
ax.bar(range(N), mean_dists, color=bar_colors)
ax.axhline(mean_dists.mean(), color="black", linestyle="--",
           linewidth=1.5, label=f"mean = {mean_dists.mean():.4f} mm")
ax.axhline(mean_dists.mean() + 2 * mean_dists.std(), color="red", linestyle=":",
           linewidth=1.2, label="mean + 2SD")
ax.set_xticks(range(N))
ax.set_xticklabels([sp_label(l) for l in sorted_labels], rotation=90, fontsize=6)
ax.set_ylabel("Mean distance to all other atlases (mm)")
ax.set_title("Per-reference atlas centrality (sorted) — mouse strains")
handles = species_legend + ax.get_legend_handles_labels()[0]
ax.legend(handles=handles, fontsize=8)
ax.grid(True, alpha=0.3, axis="y")
plt.tight_layout()
plt.savefig(os.path.join(REPORT, "pairwise_rowmeans.png"), dpi=150)
plt.close()
print("  saved pairwise_rowmeans.png")

# ── 4. Specimen fit distribution per reference ────────────────────────────────
print("Figure 4: specimen→atlas fit distributions")

fit_data   = []
fit_labels = []
fit_means  = []
for ref in refs:
    pairwise_d = exp_data[ref]["pairwise"].get("consensus_atlas", {})
    dists = list(pairwise_d.values())
    fit_data.append(dists)
    fit_labels.append(ref)
    fit_means.append(np.mean(dists))

sort_fit     = np.argsort(fit_means)
fit_data_s   = [fit_data[i]   for i in sort_fit]
fit_labels_s = [fit_labels[i] for i in sort_fit]
fit_means_s  = [fit_means[i]  for i in sort_fit]

global_mean = np.mean(fit_means_s)
global_std  = np.std(fit_means_s)

fig, ax = plt.subplots(figsize=(20, 6))
bp = ax.boxplot(fit_data_s, patch_artist=True, notch=False,
                flierprops=dict(marker=".", markersize=3, alpha=0.5))
for i, (patch, ref) in enumerate(zip(bp["boxes"], fit_labels_s)):
    patch.set_facecolor(sp_color(ref))
    patch.set_alpha(0.85)
ax.axhline(global_mean, color="black", linestyle="--", linewidth=1.5,
           label=f"grand mean = {global_mean:.4f} mm")
ax.set_xticks(range(1, N + 1))
ax.set_xticklabels([sp_label(l) for l in fit_labels_s], rotation=90, fontsize=6)
ax.set_ylabel("Mean NN distance specimen → final atlas (mm)")
ax.set_title(f"Specimen fit to final consensus atlas — all {N} references sorted (mouse strains)")
ax.legend(handles=species_legend + [ax.get_legend_handles_labels()[0][0]], fontsize=8)
ax.grid(True, alpha=0.3, axis="y")
plt.tight_layout()
plt.savefig(os.path.join(REPORT, "specimen_fit.png"), dpi=150)
plt.close()
print("  saved specimen_fit.png")

# ── 5. Summary stats + statistical tests ─────────────────────────────────────
print("Computing statistics...")

lines = []
def log(s=""):
    print(s)
    lines.append(s)

log("=" * 70)
log("MOUSE STRAIN ATLAS ANALYSIS — SUMMARY STATISTICS")
log("=" * 70)

log(f"\nN experiments: {N}")

log("\n--- Convergence ---")
log(f"{'Step':<35} {'mean (mm)':>10} {'SD':>8} {'min':>8} {'max':>8}")
log("-" * 72)
for i, lbl in enumerate(step_labels):
    col = conv_arr[:, i]
    log(f"{lbl:<35} {col.mean():10.4f} {col.std():8.4f} {col.min():8.4f} {col.max():8.4f}")

threshold = 0.05
log(f"\nFinal step RMS by species:")
for sp in SPECIES_COLORS.keys():
    sp_refs  = [r for r in refs if exp_species.get(r) == sp]
    if not sp_refs:
        log(f"  {SPECIES_SHORT[sp]:<10}  (no references)")
        continue
    sp_idx   = [refs.index(r) for r in sp_refs]
    sp_final = conv_arr[sp_idx, -1]
    log(f"  {SPECIES_SHORT[sp]:<10}  mean={sp_final.mean():.4f}  SD={sp_final.std():.4f}  "
        f"min={sp_final.min():.4f}  max={sp_final.max():.4f}  n={len(sp_refs)}")

log("\n--- Inter-atlas pairwise distances ---")
log(f"  Range:  {pw_matrix[pw_matrix>0].min():.4f} – {pw_matrix.max():.4f} mm")
log(f"  Mean:   {pw_matrix[pw_matrix>0].mean():.4f} mm")
log(f"  SD:     {pw_matrix[pw_matrix>0].std():.4f} mm")

log(f"\n  Most central (lowest mean dist to others):")
for i in sort_idx[:5]:
    log(f"    {pw_labels[i]:<12} {sp_label(pw_labels[i]):<12} {row_means[i]:.4f} mm")

log(f"\n  Most peripheral (highest mean dist to others):")
for i in sort_idx[-5:][::-1]:
    log(f"    {pw_labels[i]:<12} {sp_label(pw_labels[i]):<12} {row_means[i]:.4f} mm")

rows = [pw_matrix[i, [j for j in range(N) if j != i]] for i in range(N)]
kw_stat, kw_p = stats.kruskal(*rows)
log(f"\n  Kruskal-Wallis (uniform centrality): H={kw_stat:.2f}, p={kw_p:.4g}")
log(f"  {'Reference choice significantly affects inter-atlas distance' if kw_p < 0.05 else 'No significant difference'}")

log("\n--- Specimen fit to final atlas ---")
log(f"  Grand mean:  {global_mean:.4f} mm")
log(f"  Grand SD:    {global_std:.4f} mm")
log(f"  Range:       {min(fit_means_s):.4f} – {max(fit_means_s):.4f} mm")

log(f"\n  Best-fitting atlases:")
for i in range(5):
    log(f"    {fit_labels_s[i]:<12} {sp_label(fit_labels_s[i]):<12} {fit_means_s[i]:.4f} mm")

log(f"\n  Worst-fitting atlases:")
for i in range(-1, -6, -1):
    log(f"    {fit_labels_s[i]:<12} {sp_label(fit_labels_s[i]):<12} {fit_means_s[i]:.4f} mm")

kw2_stat, kw2_p = stats.kruskal(*fit_data)
log(f"\n  Kruskal-Wallis (specimen fit uniform): H={kw2_stat:.2f}, p={kw2_p:.4g}")
log(f"  {'Reference choice significantly affects specimen fit' if kw2_p < 0.05 else 'No significant difference'}")

cv = global_std / global_mean * 100
log(f"\n  CV of mean fit distances: {cv:.1f}%")
log(f"  {'Low bias — any reference is practically equivalent' if cv < 5 else 'Moderate variation — some references produce better-fitting atlases'}")

log("\n" + "=" * 70)

out_txt = os.path.join(REPORT, "summary_stats.txt")
with open(out_txt, "w") as f:
    f.write("\n".join(lines) + "\n")

print(f"\nAll outputs in {REPORT}/")
print("  convergence.png")
print("  atlas_pca.png")
print("  atlas_pca_no_outliers.png")
print("  pairwise_rowmeans.png")
print("  specimen_fit.png")
print("  summary_stats.txt")
