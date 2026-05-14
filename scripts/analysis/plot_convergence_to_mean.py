#!/usr/bin/env python3
"""Visualize how each atlas converges toward the population mean across iterations.

For each experiment, at each atlas stage (smoothed → iter00–04 → final), compute
the mean NN distance from that atlas to all 62 specimens.  An atlas close to the
population mean has the lowest average specimen distance.  All 62 lines should
start spread apart (biased toward their reference) and converge as iterations progress.

Output: BIG_ONE/report/convergence_to_mean.png
"""

import os
import json
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm

BIG_ONE = os.environ.get("BIG_ONE", "/home/maga/Desktop/big-one")
REPORT  = os.path.join(BIG_ONE, "report")
os.makedirs(REPORT, exist_ok=True)

# ── Load per-experiment pairwise data ─────────────────────────────────────────
STAGES = ["reference_smoothed", "iter00", "iter01", "iter02", "iter03", "iter04", "consensus_atlas"]
STAGE_LABELS = ["Smoothed\nref", "Iter 1", "Iter 2", "Iter 3", "Iter 4", "Iter 5", "Final\natlas"]
X = np.arange(len(STAGES))

exp_means = {}   # ref → array of shape (n_stages,)

for f in sorted(glob.glob(os.path.join(BIG_ONE, "*/analysis.json"))):
    ref = os.path.basename(os.path.dirname(f))
    with open(f) as fh:
        d = json.load(fh)
    pw = d["pairwise"]
    means = []
    for stage in STAGES:
        dists = list(pw[stage].values())
        means.append(np.mean(dists))
    exp_means[ref] = np.array(means)

refs  = sorted(exp_means.keys())
data  = np.array([exp_means[r] for r in refs])   # (62, 7)

# ── Figure ────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 1, figsize=(10, 10),
                         gridspec_kw={"height_ratios": [3, 1]})

# ── Top panel: individual trajectories ───────────────────────────────────────
ax = axes[0]

# colour by starting distance (how far the reference is from the population mean)
start_vals = data[:, 0]
norm       = plt.Normalize(start_vals.min(), start_vals.max())
cmap       = cm.coolwarm

for i, ref in enumerate(refs):
    color = cmap(norm(start_vals[i]))
    ax.plot(X, data[i], color=color, alpha=0.55, linewidth=1.2)

# Mean and ±1 SD band
mean_line = data.mean(axis=0)
std_line  = data.std(axis=0)
ax.fill_between(X, mean_line - std_line, mean_line + std_line,
                color="black", alpha=0.12, zorder=3)
ax.plot(X, mean_line, color="black", linewidth=2.5, zorder=4, label="Mean across references")

# Colorbar for starting distance
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax, pad=0.01, shrink=0.85)
cbar.set_label("Starting distance (smoothed ref → specimens, mm)", fontsize=9)

ax.set_xticks(X)
ax.set_xticklabels(STAGE_LABELS, fontsize=10)
ax.set_ylabel("Mean NN distance to all 62 specimens (mm)", fontsize=11)
ax.set_title("Consensus atlas convergence toward population mean\n"
             "Each line = one reference; colour = starting distance from population mean",
             fontsize=12)
ax.legend(fontsize=10)
ax.grid(True, alpha=0.25)

# Annotate spread at first and last stage
spread_start = data[:, 0].std()
spread_end   = data[:, -1].std()
ax.annotate(f"SD = {spread_start:.4f} mm", xy=(0, data[:, 0].mean()),
            xytext=(0.3, data[:, 0].mean() + spread_start * 1.5),
            fontsize=8, color="gray",
            arrowprops=dict(arrowstyle="->", color="gray", lw=0.8))
ax.annotate(f"SD = {spread_end:.4f} mm", xy=(len(STAGES)-1, data[:, -1].mean()),
            xytext=(len(STAGES)-2, data[:, -1].mean() + spread_start * 1.2),
            fontsize=8, color="gray",
            arrowprops=dict(arrowstyle="->", color="gray", lw=0.8))

# ── Bottom panel: SD across experiments at each stage (spread shrinkage) ─────
ax2 = axes[1]
stage_sd = data.std(axis=0)
ax2.bar(X, stage_sd, color="steelblue", alpha=0.75, width=0.55)
ax2.set_xticks(X)
ax2.set_xticklabels(STAGE_LABELS, fontsize=10)
ax2.set_ylabel("SD across 62 references (mm)", fontsize=10)
ax2.set_title("Spread between reference-specific atlases shrinks with iterations", fontsize=11)
ax2.grid(True, alpha=0.25, axis="y")

# Percent reduction from smoothed to final
pct = (stage_sd[0] - stage_sd[-1]) / stage_sd[0] * 100
ax2.text(0.97, 0.90, f"{pct:.0f}% spread reduction\nsmoothed → final",
         transform=ax2.transAxes, ha="right", va="top",
         fontsize=9, color="navy",
         bbox=dict(boxstyle="round,pad=0.3", facecolor="lightyellow", alpha=0.8))

plt.tight_layout()
out = os.path.join(REPORT, "convergence_to_mean.png")
plt.savefig(out, dpi=150)
plt.close()
print(f"Saved → {out}")

# ── Print key numbers ─────────────────────────────────────────────────────────
print(f"\nSD across references at each stage:")
for lbl, sd in zip(STAGE_LABELS, stage_sd):
    bar = "█" * int(sd / stage_sd[0] * 30)
    print(f"  {lbl.replace(chr(10),' '):<18} {sd:.5f} mm  {bar}")
print(f"\nSpread reduction: {pct:.1f}%")
print(f"Mean distance range: {data[:,-1].min():.4f} – {data[:,-1].max():.4f} mm at final stage")
