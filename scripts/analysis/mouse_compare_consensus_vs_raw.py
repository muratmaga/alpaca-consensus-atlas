#!/usr/bin/env python3
"""Paired comparison: consensus-atlas PCDs vs raw (unsmoothed) fixed-reference PCDs
on the 62-strain mouse dataset.

For each pair of specimens (a, b) and each of the 62 references, compute the
within-reference pairwise Procrustes distance PD[i; a,b] from each PCD set
(after GPA within that reference's specimen set):
    A = original fixed reference (raw bootstrap PLY as matchingPCD template)
    B = consensus atlas (consensus_atlas.ply as matchingPCD template)

Then for each (a, b) pair compute σ_A and σ_B = stdev of PD across references.
Paired Wilcoxon over the 1891 specimen pairs tests whether σ_B < σ_A (i.e.,
consensus construction reduces reference-choice variance).

Reads from EXP_ROOT_B/exp_*/<PCD_SUBDIR>/ (consensus) and
EXP_ROOT_A/exp_*/<PCD_SUBDIR>/ (fixed reference).

To reproduce the main-text mouse result, run with the defaults below:
    EXP_ROOT_B=/.../mouse-consensus-pipeline       (consensus PCDs)
    EXP_ROOT_A=/.../mouse-fixed-reference-clean    (fixed-reference PCDs)
    PCD_SUBDIR=pcd                                 (subdir in each tree)

Outputs to EXP_ROOT_B/<REPORT_SUBDIR>/ (default report_consensus_vs_unsmoothed/):
    paired_variance.csv          per-pair σ_A, σ_B, ratio
    paired_variance_stats.txt    Wilcoxon overall summary
    paired_variance.png          boxplot σ_A vs σ_B
    scatter_sigma_A_vs_B.png     diagonal scatter, one dot per (a,b) pair
"""
import os, json, glob, csv
from itertools import combinations
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

# Two pipeline trees:
#   B (consensus)        — mouse-consensus-pipeline/exp_NNN/pcd/                  (consensus_atlas.ply template)
#   A (fixed reference)  — mouse-fixed-reference-clean/exp_NNN/pcd/               (raw bootstrap PLY template)
EXP_ROOT_B    = os.environ.get("EXP_ROOT_B",    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline")
EXP_ROOT_A    = os.environ.get("EXP_ROOT_A",    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-fixed-reference-clean")
SPECIES_CSV   = os.environ.get("SPECIES_CSV",   "/home/maga/Desktop/gpa-experiments/Final_Set/models/mouse/strain_map.csv")
PCD_SUBDIR    = os.environ.get("PCD_SUBDIR",    "pcd")
REPORT_SUBDIR = os.environ.get("REPORT_SUBDIR", "report_consensus_vs_unsmoothed")
REPORT        = os.path.join(EXP_ROOT_B, REPORT_SUBDIR)
os.makedirs(REPORT, exist_ok=True)

SPECIES_SHORT = {"Mouse": "Mouse"}


def load_pcd(pcd_dir):
    files = sorted(glob.glob(os.path.join(pcd_dir, "*.mrk.json")))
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
            H = X[i].T @ mu
            U, _, Vt = np.linalg.svd(H)
            d = np.linalg.det(Vt.T @ U.T)
            R = Vt.T @ np.diag([1., 1., d]) @ U.T
            X[i] = X[i] @ R.T
        mu = X.mean(axis=0); n = np.sqrt((mu**2).sum())
        if n > 0: mu /= n
        if np.sqrt(((mu - mp)**2).sum()) < tol:
            break
    return X


def pairwise_pd(aligned):
    F = aligned.reshape(aligned.shape[0], -1)
    return np.array([np.sqrt(((F[i]-F[j])**2).sum())
                     for i, j in combinations(range(F.shape[0]), 2)])


sp = {row["filename"]: row["species"]
      for row in csv.DictReader(open(SPECIES_CSV))}

# ── Discover refs with PCDs in both pipeline trees ────────────────────────────
refs = sorted(d for d in os.listdir(EXP_ROOT_B)
              if d.startswith("exp_")
              and os.path.isdir(os.path.join(EXP_ROOT_B, d, PCD_SUBDIR))
              and os.path.isdir(os.path.join(EXP_ROOT_A, d, PCD_SUBDIR)))
print(f"Refs with PCDs in both trees ({EXP_ROOT_B}/exp_*/{PCD_SUBDIR}/ and {EXP_ROOT_A}/exp_*/{PCD_SUBDIR}/): {len(refs)}")
print(f"Output dir: {REPORT}")

# Build PD matrices: shape (N_refs, N_pairs) for condition A and B.
PD_A, PD_B = [], []
specimen_fns = None
for ri, ref in enumerate(refs):
    cfgs_b, fns_b = load_pcd(os.path.join(EXP_ROOT_B, ref, PCD_SUBDIR))
    cfgs_a, fns_a = load_pcd(os.path.join(EXP_ROOT_A, ref, PCD_SUBDIR))
    if fns_b != fns_a:
        print(f"WARN ref {ref}: B vs A specimen lists differ — skipping")
        continue
    if specimen_fns is None:
        specimen_fns = fns_b
    elif fns_b != specimen_fns:
        print(f"WARN ref {ref}: specimen filenames differ from first ref — skipping")
        continue
    aligned_a = gpa(cfgs_a); PD_A.append(pairwise_pd(aligned_a))
    aligned_b = gpa(cfgs_b); PD_B.append(pairwise_pd(aligned_b))
    if (ri+1) % 10 == 0:
        print(f"  {ri+1}/{len(refs)}")

PD_A = np.array(PD_A)   # (N_refs, N_pairs)
PD_B = np.array(PD_B)
N_pairs = PD_A.shape[1]
N_specs = len(specimen_fns)
print(f"N specimens={N_specs}  N pairs={N_pairs}  N refs used={PD_A.shape[0]}")

# Per-pair stdev across refs
sigma_A = PD_A.std(axis=0)
sigma_B = PD_B.std(axis=0)

# Species labels per pair (a,b)
species = [sp.get(f, "?") for f in specimen_fns]
pair_species = []
for a, b in combinations(range(N_specs), 2):
    sa, sb = species[a], species[b]
    if sa == sb:
        key = sa
    else:
        key = "x_" + "_".join(sorted([sa, sb]))
    pair_species.append(key)
pair_species = np.array(pair_species)

# ── Save per-pair table ───────────────────────────────────────────────────────
csv_path = os.path.join(REPORT, "paired_variance.csv")
with open(csv_path, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["spec_a", "spec_b", "species_pair", "sigma_raw", "sigma_consensus", "ratio_B_over_A"])
    for k, (a, b) in enumerate(combinations(range(N_specs), 2)):
        ratio = sigma_B[k] / sigma_A[k] if sigma_A[k] > 0 else float("nan")
        w.writerow([specimen_fns[a], specimen_fns[b], pair_species[k],
                    f"{sigma_A[k]:.6f}", f"{sigma_B[k]:.6f}", f"{ratio:.4f}"])
print(f"Saved {csv_path}")

# ── Paired Wilcoxon overall + by species pair ─────────────────────────────────
lines = []
def log(s=""):
    print(s); lines.append(s)

log("Paired comparison: consensus PD variance (B) vs raw PD variance (A)")
log("=" * 70)
log(f"N references used: {PD_A.shape[0]}")
log(f"N specimens      : {N_specs}")
log(f"N pairs          : {N_pairs}")
log("")

# Wilcoxon signed-rank: null = σ_B − σ_A is symmetric about 0
def report_group(name, mask):
    n = mask.sum()
    if n < 5:
        log(f"  {name:<20}  n={n:<4}  (too few pairs)")
        return
    diff = sigma_B[mask] - sigma_A[mask]
    if np.all(diff == 0):
        log(f"  {name:<20}  n={n:<4}  all-zero diffs"); return
    stat, p = wilcoxon(sigma_B[mask], sigma_A[mask], alternative="less")
    med_A = float(np.median(sigma_A[mask]))
    med_B = float(np.median(sigma_B[mask]))
    med_ratio = float(np.median(sigma_B[mask] / np.maximum(sigma_A[mask], 1e-12)))
    log(f"  {name:<20}  n={n:<4}  med σ_A={med_A:.4f}  med σ_B={med_B:.4f}  "
        f"med ratio B/A={med_ratio:.3f}  W={stat:.0f}  p_less={p:.3g}")

log("Wilcoxon (alt='less' = consensus reduces variance):")
report_group("ALL pairs", np.ones(N_pairs, dtype=bool))
log("")
log("By species pair:")
for k in sorted(set(pair_species.tolist())):
    report_group(k, pair_species == k)
log("")
log("Interpretation:")
log("  med ratio < 1 → consensus atlas gives more stable PD across reference choices")
log("  p_less < 0.05 → effect is statistically significant for that group")

with open(os.path.join(REPORT, "paired_variance_stats.txt"), "w") as fh:
    fh.write("\n".join(lines) + "\n")

# ── Plots ─────────────────────────────────────────────────────────────────────
groups = sorted(set(pair_species.tolist()))
fig, ax = plt.subplots(figsize=(6, 6))
data_pairs, positions, labels = [], [], []
for i, g in enumerate(groups):
    m = pair_species == g
    data_pairs.append(sigma_A[m]); data_pairs.append(sigma_B[m])
    positions += [2 * i + 1.0, 2 * i + 1.5]
    labels    += [f"{g}\nraw", f"{g}\nconsensus"]
bp = ax.boxplot(data_pairs, positions=positions, widths=0.35,
                labels=labels, showfliers=False, patch_artist=True)
for i, patch in enumerate(bp["boxes"]):
    patch.set_facecolor("#FFCDD2" if i % 2 == 0 else "#BBDEFB")
ax.set_xlim(positions[0] - 0.4, positions[-1] + 0.4)
ax.set_ylabel("σ of pairwise PD across references")
ax.set_title("Reference-choice PD variance per specimen pair,\nraw (red) vs consensus (blue)")
ax.tick_params(axis="x", labelsize=9)
plt.tight_layout()
plt.savefig(os.path.join(REPORT, "paired_variance.png"), dpi=150)
plt.close()

fig, ax = plt.subplots(figsize=(8, 8))
ax.scatter(sigma_A, sigma_B, s=4, alpha=0.5)
m = max(sigma_A.max(), sigma_B.max())
ax.plot([0, m], [0, m], "k--", lw=1)
ax.set_xlabel("σ raw reference (A)")
ax.set_ylabel("σ consensus atlas (B)")
ax.set_title(f"Per-pair PD variance: dots below y=x indicate consensus is more stable")
ax.set_aspect("equal")
plt.tight_layout()
plt.savefig(os.path.join(REPORT, "scatter_sigma_A_vs_B.png"), dpi=150)
plt.close()

print(f"\nReport in {REPORT}/")
