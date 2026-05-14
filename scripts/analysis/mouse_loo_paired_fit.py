#!/usr/bin/env python3
"""Leave-one-out paired fit test for the mouse consensus pipeline.

For each LOO experiment i (exp_001 .. exp_062 under EXP_ROOT):

  1. Identify the held-out specimen from exp_i/heldout.txt.
  2. Load 62 PCDs from exp_i/pcd/        (consensus-atlas template, Condition B).
     Load 62 PCDs from exp_i/pcd_raw/    (reference_smoothed template, Condition A).
  3. Separate into 61 training PCDs (every specimen except the held-out) and
     1 test PCD (the held-out).
  4. GPA-align the 61 training PCDs (unit centroid size, rotation-aligned);
     compute the mean shape μ_train.
  5. Center + scale the held-out PCD to unit CS, then rotate (Kabsch) to
     minimise residual against μ_train. The residual is the per-specimen
     Procrustes distance from the held-out specimen to the training mean —
     a genuine out-of-sample fit score.

  In dimensional units, residual × mean(training CS) ≈ mm.

Result: 62 paired (cond A, cond B) residuals → paired Wilcoxon
(alt='less' → consensus tightens out-of-sample fit).

Outputs to EXP_ROOT/report_loo_fit/:
  loo_fit.csv             per-exp held-out filename, RMS_A_dim, RMS_B_dim, mm, ratio
  loo_fit_stats.txt       Wilcoxon results + headline numbers
  loo_fit.png             A vs B scatter (one dot per held-out specimen) + boxplot
"""
import os, json, glob, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

EXP_ROOT = os.environ.get("EXP_ROOT", "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-LOO")
REPORT   = os.path.join(EXP_ROOT, "report_loo_fit")
os.makedirs(REPORT, exist_ok=True)


def load_pcd(pcd_dir):
    files = sorted(glob.glob(os.path.join(pcd_dir, "*.mrk.json")))
    blocks, fns = [], []
    for f in files:
        d = json.load(open(f))
        blocks.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
        fns.append(os.path.basename(f).replace(".mrk.json", ".ply"))
    return np.array(blocks, dtype=np.float64), fns


def kabsch(src, tgt):
    """Return R minimising ||R src - tgt||^2 (both already centred)."""
    H = src.T @ tgt
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    return Vt.T @ np.diag([1., 1., d]) @ U.T


def gpa_train(X, max_iter=200, tol=1e-10):
    """Standard GPA on a (N, P, 3) stack. Returns aligned configs (unit-CS,
    mean-centred), the GPA mean μ, and the per-config centroid size before
    scaling."""
    X = X.copy()
    X -= X.mean(axis=1, keepdims=True)
    cs = np.sqrt((X ** 2).sum(axis=(1, 2)))
    cs_safe = np.where(cs > 0, cs, 1.0)
    X /= cs_safe[:, None, None]
    mu = X.mean(axis=0); n = np.sqrt((mu ** 2).sum())
    if n > 0: mu /= n
    for _ in range(max_iter):
        mp = mu.copy()
        for i in range(len(X)):
            R = kabsch(X[i], mu)
            X[i] = X[i] @ R.T
        mu = X.mean(axis=0); n = np.sqrt((mu ** 2).sum())
        if n > 0: mu /= n
        if np.sqrt(((mu - mp) ** 2).sum()) < tol:
            break
    return X, mu, cs


def project_holdout(test, mu_train):
    """Centre + unit-CS-scale `test`, then Kabsch-rotate to μ_train.
    Returns aligned config (unit-CS) and CS-before-scaling."""
    t = test - test.mean(axis=0)
    cs = float(np.sqrt((t ** 2).sum()))
    if cs > 0:
        t = t / cs
    R = kabsch(t, mu_train)
    return t @ R.T, cs


def proc_dist(a, b):
    """Procrustes distance between two aligned, unit-CS configurations."""
    return float(np.sqrt(((a - b) ** 2).sum()))


exps = sorted(d for d in os.listdir(EXP_ROOT) if d.startswith("exp_"))
print(f"LOO experiments: {len(exps)}")

rows = []
for ri, exp in enumerate(exps):
    exp_dir = os.path.join(EXP_ROOT, exp)
    heldout_basename = open(os.path.join(exp_dir, "heldout.txt")).read().strip()

    pcd_b, fns_b = load_pcd(os.path.join(exp_dir, "pcd"))
    pcd_a, fns_a = load_pcd(os.path.join(exp_dir, "pcd_raw"))
    if fns_a != fns_b:
        print(f"WARN {exp}: pcd/pcd_raw specimen sets differ — skipping")
        continue

    try:
        held_idx = fns_b.index(heldout_basename)
    except ValueError:
        print(f"WARN {exp}: heldout {heldout_basename} not found in PCDs — skipping")
        continue

    # Split training (61) and test (1)
    mask = np.ones(len(fns_b), dtype=bool); mask[held_idx] = False

    train_a = pcd_a[mask]; test_a = pcd_a[held_idx]
    train_b = pcd_b[mask]; test_b = pcd_b[held_idx]

    # GPA the 61 training configs separately under each condition
    aligned_a, mu_a, cs_train_a = gpa_train(train_a)
    aligned_b, mu_b, cs_train_b = gpa_train(train_b)

    # Project held-out specimen into each condition's GPA frame
    proj_a, cs_test_a = project_holdout(test_a, mu_a)
    proj_b, cs_test_b = project_holdout(test_b, mu_b)

    rms_a_dim = proc_dist(proj_a, mu_a)
    rms_b_dim = proc_dist(proj_b, mu_b)

    # mm scale = mean training CS for that condition
    rms_a_mm = rms_a_dim * float(cs_train_a.mean())
    rms_b_mm = rms_b_dim * float(cs_train_b.mean())

    rows.append({
        "exp": exp, "heldout": heldout_basename,
        "rms_a_dim": rms_a_dim, "rms_b_dim": rms_b_dim,
        "rms_a_mm":  rms_a_mm,  "rms_b_mm":  rms_b_mm,
        "mean_train_cs_a": float(cs_train_a.mean()),
        "mean_train_cs_b": float(cs_train_b.mean()),
    })
    if (ri + 1) % 10 == 0:
        print(f"  {ri+1}/{len(exps)}")

N = len(rows)
rms_a_dim = np.array([r["rms_a_dim"] for r in rows])
rms_b_dim = np.array([r["rms_b_dim"] for r in rows])
rms_a_mm  = np.array([r["rms_a_mm"]  for r in rows])
rms_b_mm  = np.array([r["rms_b_mm"]  for r in rows])
ratio     = rms_b_dim / np.maximum(rms_a_dim, 1e-12)

# CSV
csv_path = os.path.join(REPORT, "loo_fit.csv")
with open(csv_path, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["exp","heldout","rms_a_dim","rms_b_dim","rms_a_mm","rms_b_mm",
                "ratio_B_over_A","mean_train_cs_a","mean_train_cs_b"])
    for r in rows:
        rat = r["rms_b_dim"] / r["rms_a_dim"] if r["rms_a_dim"] > 0 else float("nan")
        w.writerow([r["exp"], r["heldout"],
                    f"{r['rms_a_dim']:.6f}", f"{r['rms_b_dim']:.6f}",
                    f"{r['rms_a_mm']:.5f}",  f"{r['rms_b_mm']:.5f}",
                    f"{rat:.4f}",
                    f"{r['mean_train_cs_a']:.3f}", f"{r['mean_train_cs_b']:.3f}"])
print(f"wrote {csv_path}")

# Wilcoxon
stat_l, p_less    = wilcoxon(rms_b_dim, rms_a_dim, alternative="less")
stat_g, p_greater = wilcoxon(rms_b_dim, rms_a_dim, alternative="greater")
stat_t, p_two     = wilcoxon(rms_b_dim, rms_a_dim, alternative="two-sided")
n_B_lt_A = int((rms_b_dim < rms_a_dim).sum())

lines = []
def log(s=""):
    print(s); lines.append(s)

log(f"Leave-one-out paired fit test  (EXP_ROOT={EXP_ROOT})")
log("=" * 70)
log(f"N held-out specimens                : {N}")
log(f"n with RMS_B < RMS_A (consensus tighter): {n_B_lt_A} / {N}")
log("")
log(f"{'metric':<32} {'median A':>12} {'median B':>12} {'median ratio':>14}")
log(f"{'dimensionless Procrustes resid':<32} {np.median(rms_a_dim):>12.5f} {np.median(rms_b_dim):>12.5f} {np.median(ratio):>14.4f}")
log(f"{'mm (× mean train CS)':<32} {np.median(rms_a_mm):>12.4f} {np.median(rms_b_mm):>12.4f} {np.median(ratio):>14.4f}")
log("")
log(f"Wilcoxon (alt='less'   — consensus tightens out-of-sample fit) : W={stat_l:.0f}  p={p_less:.3g}")
log(f"Wilcoxon (alt='greater'— fixed tightens out-of-sample fit)     : W={stat_g:.0f}  p={p_greater:.3g}")
log(f"Wilcoxon (two-sided)                                           : W={stat_t:.0f}  p={p_two:.3g}")
log("")
log("Interpretation:")
log("  Each held-out specimen never appears in the consensus build, so this")
log("  is a genuine out-of-sample fit test (free from the trained-on-test-set")
log("  bias that the earlier per-reference fit-RMS test was vulnerable to).")
log("  ratio < 1 → consensus atlas yields a closer out-of-sample fit to the")
log("              training-set GPA mean than the smoothed-reference template.")

stats_path = os.path.join(REPORT, "loo_fit_stats.txt")
open(stats_path, "w").write("\n".join(lines) + "\n")
print(f"wrote {stats_path}")

# Plots
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))

ax = axes[0]
m = max(rms_a_mm.max(), rms_b_mm.max())
mn = min(rms_a_mm.min(), rms_b_mm.min())
pad = 0.05 * (m - mn)
ax.plot([mn - pad, m + pad], [mn - pad, m + pad], "k--", lw=1, label="y = x")
ax.scatter(rms_a_mm, rms_b_mm, s=20, alpha=0.7)
ax.set_xlabel("Held-out specimen residual under fixed reference (mm)")
ax.set_ylabel("Held-out specimen residual under consensus (mm)")
ax.set_title(f"LOO out-of-sample fit — A vs B ({N} held-out specimens)\ndots below y=x → consensus tightens")
ax.legend(); ax.grid(alpha=0.3); ax.set_aspect("equal")

ax = axes[1]
bp = ax.boxplot([rms_a_mm, rms_b_mm], tick_labels=["raw / fixed (A)", "consensus (B)"], patch_artist=True)
bp["boxes"][0].set_facecolor("#FFCDD2")
bp["boxes"][1].set_facecolor("#BBDEFB")
ax.set_ylabel("Held-out specimen residual to training mean (mm)")
ax.set_title("Distribution across held-out specimens")
for i, vals in enumerate([rms_a_mm, rms_b_mm]):
    ax.scatter(np.full_like(vals, i + 1) + np.random.uniform(-0.06, 0.06, size=len(vals)),
               vals, s=8, alpha=0.5, color="k", zorder=3)
ax.grid(alpha=0.3, axis="y")

plt.tight_layout()
png_path = os.path.join(REPORT, "loo_fit.png")
plt.savefig(png_path, dpi=140, bbox_inches="tight")
plt.close()
print(f"wrote {png_path}")
print(f"\nReport in {REPORT}/")
