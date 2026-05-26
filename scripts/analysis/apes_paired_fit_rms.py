#!/usr/bin/env python3
"""Per-reference fit-quality paired test: is the population spread (RMS Procrustes
residual to the GPA mean) smaller under the consensus pipeline than under the
fixed-reference (raw) pipeline, holding the reference choice constant?

For each reference i ∈ {exp_001 … exp_N}:
    Condition A (raw):       62 PCDs in exp_i/pcd_raw/, GPA-aligned
    Condition B (consensus): 62 PCDs in exp_i/pcd/,     GPA-aligned

For each condition, after GPA (unit centroid size, rotation-aligned):
    RMS_resid(i, c) = sqrt(mean_j PD(specimen_j, GPA_mean)^2)

The mean centroid size of the PCDs (before scaling) gives the mm conversion:
    RMS_resid_mm(i, c) = RMS_resid(i, c) * mean_CS(i, c)

Paired Wilcoxon over the N references tests whether RMS_resid_B < RMS_resid_A.

Reads from EXP_ROOT/exp_*/pcd/ and EXP_ROOT/exp_*/pcd_raw/.

Outputs to EXP_ROOT/report_paired_fit_rms/:
    paired_fit_rms.csv           per-ref RMS_A, RMS_B (dim + mm), ratio
    paired_fit_rms_stats.txt     Wilcoxon over the N references
    paired_fit_rms.png           per-ref A vs B scatter + boxplot
"""
import os, json, glob, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

EXP_ROOT      = os.environ.get("EXP_ROOT",      "/tmp/gpa_results")
PCD_B_SUBDIR  = os.environ.get("PCD_B_SUBDIR",  "pcd")           # consensus-atlas template
PCD_A_SUBDIR  = os.environ.get("PCD_A_SUBDIR",  "pcd_raw")       # fixed-reference template
REPORT_SUBDIR = os.environ.get("REPORT_SUBDIR", "report_paired_fit_rms")
REPORT        = os.path.join(EXP_ROOT, REPORT_SUBDIR)
os.makedirs(REPORT, exist_ok=True)


def load_pcd(pcd_dir):
    files = sorted(glob.glob(os.path.join(pcd_dir, "*.mrk.json")))
    blocks, fns = [], []
    for f in files:
        d = json.load(open(f))
        blocks.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
        fns.append(os.path.basename(f).replace(".mrk.json", ".ply"))
    return np.array(blocks, dtype=np.float64), fns


def gpa_with_cs(X, max_iter=200, tol=1e-10):
    """Generalized Procrustes alignment. Returns aligned configs (unit CS, mean-centered)
    AND the per-configuration centroid size *before* scaling."""
    X = X.copy()
    X -= X.mean(axis=1, keepdims=True)
    cs = np.sqrt((X ** 2).sum(axis=(1, 2)))                   # (N,) — per-config CS in raw mm
    cs_safe = np.where(cs > 0, cs, 1.0)
    X /= cs_safe[:, None, None]
    mu = X.mean(axis=0); n = np.sqrt((mu ** 2).sum())
    if n > 0: mu /= n
    for _ in range(max_iter):
        mp = mu.copy()
        for i in range(len(X)):
            H = X[i].T @ mu
            U, _, Vt = np.linalg.svd(H)
            d = np.linalg.det(Vt.T @ U.T)
            R = Vt.T @ np.diag([1., 1., d]) @ U.T
            X[i] = X[i] @ R.T
        mu = X.mean(axis=0); n = np.sqrt((mu ** 2).sum())
        if n > 0: mu /= n
        if np.sqrt(((mu - mp) ** 2).sum()) < tol:
            break
    return X, mu, cs


def fit_rms(aligned, mean_shape):
    """Per-specimen PD to GPA mean; return RMS over specimens."""
    F = (aligned - mean_shape).reshape(aligned.shape[0], -1)
    pd = np.sqrt((F ** 2).sum(axis=1))
    return float(np.sqrt((pd ** 2).mean())), pd


# ── Loop refs ────────────────────────────────────────────────────────────────
refs = sorted(d for d in os.listdir(EXP_ROOT)
              if d.startswith("exp_")
              and os.path.isdir(os.path.join(EXP_ROOT, d, PCD_B_SUBDIR))
              and os.path.isdir(os.path.join(EXP_ROOT, d, PCD_A_SUBDIR)))
print(f"refs with both pcd/ and pcd_raw/: {len(refs)}")

rows = []
for ri, ref in enumerate(refs):
    cfgs_b, fns_b = load_pcd(os.path.join(EXP_ROOT, ref, PCD_B_SUBDIR))
    cfgs_a, fns_a = load_pcd(os.path.join(EXP_ROOT, ref, PCD_A_SUBDIR))
    if fns_a != fns_b:
        print(f"WARN {ref}: specimens differ between conditions — skipping")
        continue

    aligned_a, mu_a, cs_a = gpa_with_cs(cfgs_a)
    aligned_b, mu_b, cs_b = gpa_with_cs(cfgs_b)
    rms_a_dim, _ = fit_rms(aligned_a, mu_a)
    rms_b_dim, _ = fit_rms(aligned_b, mu_b)

    mean_cs_a = float(cs_a.mean())
    mean_cs_b = float(cs_b.mean())
    mean_cs   = (mean_cs_a + mean_cs_b) / 2.0  # common scale for the ratio comparison

    rows.append({
        "ref": ref,
        "rms_a_dim": rms_a_dim,
        "rms_b_dim": rms_b_dim,
        "mean_cs_a": mean_cs_a,
        "mean_cs_b": mean_cs_b,
        "rms_a_mm":  rms_a_dim * mean_cs,
        "rms_b_mm":  rms_b_dim * mean_cs,
    })
    if (ri + 1) % 10 == 0:
        print(f"  {ri+1}/{len(refs)}")

N = len(rows)
rms_a_dim = np.array([r["rms_a_dim"] for r in rows])
rms_b_dim = np.array([r["rms_b_dim"] for r in rows])
rms_a_mm  = np.array([r["rms_a_mm"]  for r in rows])
rms_b_mm  = np.array([r["rms_b_mm"]  for r in rows])
ratio     = rms_b_dim / np.maximum(rms_a_dim, 1e-12)

# ── CSV ──────────────────────────────────────────────────────────────────────
csv_path = os.path.join(REPORT, "paired_fit_rms.csv")
with open(csv_path, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["reference", "rms_a_dim", "rms_b_dim", "rms_a_mm", "rms_b_mm",
                "ratio_B_over_A", "mean_cs_a", "mean_cs_b"])
    for r in rows:
        rat = r["rms_b_dim"] / r["rms_a_dim"] if r["rms_a_dim"] > 0 else float("nan")
        w.writerow([r["ref"], f"{r['rms_a_dim']:.6f}", f"{r['rms_b_dim']:.6f}",
                    f"{r['rms_a_mm']:.5f}",  f"{r['rms_b_mm']:.5f}",
                    f"{rat:.4f}", f"{r['mean_cs_a']:.3f}", f"{r['mean_cs_b']:.3f}"])
print(f"wrote {csv_path}")

# ── Wilcoxon ─────────────────────────────────────────────────────────────────
stat, p_less = wilcoxon(rms_b_dim, rms_a_dim, alternative="less")
stat_g, p_greater = wilcoxon(rms_b_dim, rms_a_dim, alternative="greater")
stat_t, p_two = wilcoxon(rms_b_dim, rms_a_dim, alternative="two-sided")
n_B_lt_A = int((rms_b_dim < rms_a_dim).sum())

lines = []
def log(s=""):
    print(s); lines.append(s)

log(f"Per-reference paired fit-RMS test  (EXP_ROOT={EXP_ROOT})")
log("=" * 70)
log(f"N references                   : {N}")
log(f"n with RMS_B < RMS_A           : {n_B_lt_A} / {N}")
log("")
log(f"{'metric':<28} {'median A':>12} {'median B':>12} {'median ratio':>14}")
log(f"{'dimensionless RMS residual':<28} {np.median(rms_a_dim):>12.5f} {np.median(rms_b_dim):>12.5f} {np.median(ratio):>14.4f}")
log(f"{'mm (× mean CS)':<28} {np.median(rms_a_mm):>12.4f} {np.median(rms_b_mm):>12.4f} {np.median(ratio):>14.4f}")
log("")
log(f"Wilcoxon signed-rank (one-sided, alt='less'  — consensus tightens fit) : W={stat:.0f}  p={p_less:.3g}")
log(f"Wilcoxon signed-rank (one-sided, alt='greater'— fixed tightens fit)    : W={stat_g:.0f}  p={p_greater:.3g}")
log(f"Wilcoxon signed-rank (two-sided)                                       : W={stat_t:.0f}  p={p_two:.3g}")
log("")
log("Interpretation:")
log("  ratio < 1 → the consensus atlas yields a tighter sample (lower")
log("              per-specimen Procrustes residual to the GPA mean) than")
log("              the smoothed-reference template, holding the reference")
log("              choice constant.")
log("  Each datapoint is one reference choice; the pairing is exact since")
log("              the specimen set is the same in A and B.")

stats_path = os.path.join(REPORT, "paired_fit_rms_stats.txt")
open(stats_path, "w").write("\n".join(lines) + "\n")
print(f"wrote {stats_path}")

# ── Plots ────────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))

ax = axes[0]
m = max(rms_a_mm.max(), rms_b_mm.max())
mn = min(rms_a_mm.min(), rms_b_mm.min())
pad = 0.05 * (m - mn)
ax.plot([mn - pad, m + pad], [mn - pad, m + pad], "k--", lw=1, label="y = x")
ax.scatter(rms_a_mm, rms_b_mm, s=18, alpha=0.7)
ax.set_xlabel("RMS residual under fixed reference (mm)")
ax.set_ylabel("RMS residual under consensus (mm)")
ax.set_title(f"Per-reference fit RMS — A vs B ({N} references)\ndots below y=x → consensus tightens")
ax.legend()
ax.grid(alpha=0.3)
ax.set_aspect("equal")

ax = axes[1]
bp = ax.boxplot([rms_a_mm, rms_b_mm], tick_labels=["raw / fixed (A)", "consensus (B)"], patch_artist=True)
bp["boxes"][0].set_facecolor("#FFCDD2")
bp["boxes"][1].set_facecolor("#BBDEFB")
ax.set_ylabel("Per-reference RMS residual (mm)")
ax.set_title("Distribution across references")
for i, vals in enumerate([rms_a_mm, rms_b_mm]):
    ax.scatter(np.full_like(vals, i + 1) + np.random.uniform(-0.06, 0.06, size=len(vals)),
               vals, s=8, alpha=0.5, color="k", zorder=3)
ax.grid(alpha=0.3, axis="y")

plt.tight_layout()
png_path = os.path.join(REPORT, "paired_fit_rms.png")
plt.savefig(png_path, dpi=140, bbox_inches="tight")
plt.close()
print(f"wrote {png_path}")
print(f"\nReport in {REPORT}/")
