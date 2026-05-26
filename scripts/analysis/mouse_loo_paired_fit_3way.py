#!/usr/bin/env python3
"""Three-way leave-one-out out-of-sample fit test for the mouse pipeline.

For each LOO experiment i (exp_001 .. exp_062 under LOO_EXP_ROOT):

  - Held-out specimen is identified from exp_i/heldout.txt.
  - Bootstrap reference is identified from exp_i/reference.txt — by
    construction this is the cyclic-next specimen (refs[(i mod 62)+1]).
  - Three pipelines:

      B_consensus    template = LOO_EXP_ROOT/exp_i/pcd/         (61-spec consensus atlas)
      A_smoothed     template = LOO_EXP_ROOT/exp_i/pcd_raw/     (reference_smoothed.ply of exp_i bootstrap)
      A_unsmoothed   template = NS_EXP_ROOT/exp_<bootstrap_id>/pcd_unsmoothed/
                                                                 (raw bootstrap PLY, no smoothing — the
                                                                  actual geomorphTab production behaviour)

  - For each pipeline, the 62 PCDs are split into 61 training + 1
    held-out, the 61 training PCDs are GPA-aligned (unit centroid size),
    the held-out PCD is Kabsch-rotated to the training mean μ, and the
    Procrustes distance to μ is the per-experiment fit residual.

Paired Wilcoxon over the 62 LOO experiments compares the three pipelines
pairwise (Bonferroni × 3).

Outputs to LOO_EXP_ROOT/report_loo_fit_3way/:
  loo_fit_3way.csv               per-exp residual per pipeline (dim + mm) + ratios
  loo_fit_3way_stats.txt         per-pipeline + pairwise Wilcoxon summary
  loo_fit_3way.png               scatter triptych + boxplot
"""
import os, json, glob, csv
from itertools import combinations
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

LOO_EXP_ROOT = os.environ.get(
    "LOO_EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-LOO",
)
NS_EXP_ROOT = os.environ.get(
    "NS_EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline",
)
REPORT = os.path.join(LOO_EXP_ROOT, "report_loo_fit_3way")
os.makedirs(REPORT, exist_ok=True)

PIPELINES = ["A_unsmoothed", "A_smoothed", "B_consensus"]
COLOURS = {
    "B_consensus":   "#5e8db4",
    "A_smoothed":    "#c47474",
    "A_unsmoothed":  "#7ab07a",
}


def load_pcd(pcd_dir):
    files = sorted(glob.glob(os.path.join(pcd_dir, "*.mrk.json")))
    blocks, fns = [], []
    for f in files:
        d = json.load(open(f))
        blocks.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
        fns.append(os.path.basename(f).replace(".mrk.json", ".ply"))
    return np.array(blocks, dtype=np.float64), fns


def kabsch(src, tgt):
    H = src.T @ tgt
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    return Vt.T @ np.diag([1., 1., d]) @ U.T


def gpa_train(X, max_iter=200, tol=1e-10):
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
    t = test - test.mean(axis=0)
    cs = float(np.sqrt((t ** 2).sum()))
    if cs > 0:
        t = t / cs
    R = kabsch(t, mu_train)
    return t @ R.T, cs


def proc_dist(a, b):
    return float(np.sqrt(((a - b) ** 2).sum()))


# Map bootstrap-specimen filename → mouse-consensus-pipeline exp dir, by reading reference.txt.
ns_exps = sorted(d for d in os.listdir(NS_EXP_ROOT) if d.startswith("exp_"))
ns_bootstrap_to_exp = {}
for ns_exp in ns_exps:
    ref_txt = os.path.join(NS_EXP_ROOT, ns_exp, "reference.txt")
    if os.path.isfile(ref_txt):
        ns_bootstrap_to_exp[open(ref_txt).read().strip()] = ns_exp


loo_exps = sorted(d for d in os.listdir(LOO_EXP_ROOT) if d.startswith("exp_"))
print(f"LOO experiments: {len(loo_exps)}")
print(f"no-smoothing exp lookup map: {len(ns_bootstrap_to_exp)} entries")


rows = []
for loo_exp in loo_exps:
    loo_dir = os.path.join(LOO_EXP_ROOT, loo_exp)
    heldout_basename   = open(os.path.join(loo_dir, "heldout.txt")).read().strip()
    bootstrap_basename = open(os.path.join(loo_dir, "reference.txt")).read().strip()

    ns_exp = ns_bootstrap_to_exp.get(bootstrap_basename)
    if not ns_exp:
        print(f"WARN {loo_exp}: bootstrap {bootstrap_basename} not found in no-smoothing exps — skipping")
        continue
    ns_pcd_unsmoothed_dir = os.path.join(NS_EXP_ROOT, ns_exp, "pcd_unsmoothed")
    if not os.path.isdir(ns_pcd_unsmoothed_dir):
        print(f"WARN {loo_exp}: {ns_pcd_unsmoothed_dir} missing — skipping")
        continue

    pcd_B,  fns_B  = load_pcd(os.path.join(loo_dir, "pcd"))
    pcd_As, fns_As = load_pcd(os.path.join(loo_dir, "pcd_raw"))
    pcd_Au, fns_Au = load_pcd(ns_pcd_unsmoothed_dir)
    if fns_B != fns_As or fns_B != fns_Au:
        print(f"WARN {loo_exp}: specimen sets differ across pipelines — skipping")
        continue
    try:
        held_idx = fns_B.index(heldout_basename)
    except ValueError:
        print(f"WARN {loo_exp}: heldout {heldout_basename} not in PCDs — skipping")
        continue

    mask = np.ones(len(fns_B), dtype=bool); mask[held_idx] = False

    triplet_residuals = {}
    triplet_residuals_mm = {}
    for pname, pcd in (("B_consensus", pcd_B), ("A_smoothed", pcd_As), ("A_unsmoothed", pcd_Au)):
        train = pcd[mask]
        test  = pcd[held_idx]
        aligned_train, mu_train, cs_train = gpa_train(train)
        proj_test, cs_test = project_holdout(test, mu_train)
        rms_dim = proc_dist(proj_test, mu_train)
        rms_mm  = rms_dim * float(cs_train.mean())
        triplet_residuals[pname]    = rms_dim
        triplet_residuals_mm[pname] = rms_mm

    rows.append({
        "loo_exp": loo_exp,
        "ns_exp_for_unsmoothed": ns_exp,
        "heldout": heldout_basename,
        "bootstrap": bootstrap_basename,
        "rms_dim": triplet_residuals,
        "rms_mm":  triplet_residuals_mm,
    })

print(f"Processed {len(rows)} LOO experiments with all three pipelines.")


# Vector-ise
rms_dim = {p: np.array([r["rms_dim"][p] for r in rows]) for p in PIPELINES}
rms_mm  = {p: np.array([r["rms_mm"][p]  for r in rows]) for p in PIPELINES}
N = len(rows)


# CSV
csv_path = os.path.join(REPORT, "loo_fit_3way.csv")
with open(csv_path, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["loo_exp", "ns_exp_for_unsmoothed", "heldout", "bootstrap"]
               + [f"rms_{p}_dim" for p in PIPELINES]
               + [f"rms_{p}_mm"  for p in PIPELINES]
               + ["ratio_B_over_A_smoothed_dim", "ratio_B_over_A_unsmoothed_dim"])
    for r in rows:
        d = r["rms_dim"]; m = r["rms_mm"]
        ratio_s = d["B_consensus"] / d["A_smoothed"]    if d["A_smoothed"]   > 0 else float("nan")
        ratio_u = d["B_consensus"] / d["A_unsmoothed"]  if d["A_unsmoothed"] > 0 else float("nan")
        w.writerow([r["loo_exp"], r["ns_exp_for_unsmoothed"], r["heldout"], r["bootstrap"]]
                   + [f"{d[p]:.6f}" for p in PIPELINES]
                   + [f"{m[p]:.5f}" for p in PIPELINES]
                   + [f"{ratio_s:.4f}", f"{ratio_u:.4f}"])
print(f"wrote {csv_path}")


# Pairwise Wilcoxon (paired across LOO experiments; Bonferroni × 3)
pairwise = []
for p1, p2 in combinations(PIPELINES, 2):
    a, b = rms_dim[p1], rms_dim[p2]
    n_lt = int((a < b).sum())   # p1 fits tighter
    n_gt = int((a > b).sum())
    n_eq = int((a == b).sum())
    stat_l, p_l = wilcoxon(a, b, alternative="less")
    stat_g, p_g = wilcoxon(a, b, alternative="greater")
    stat_t, p_t = wilcoxon(a, b, alternative="two-sided")
    pairwise.append({
        "p1": p1, "p2": p2,
        "median_p1": float(np.median(a)), "median_p2": float(np.median(b)),
        "mean_p1":   float(np.mean(a)),   "mean_p2":   float(np.mean(b)),
        "n_p1_lt_p2": n_lt, "n_p1_gt_p2": n_gt, "n_eq": n_eq,
        "p_less": float(p_l), "p_greater": float(p_g), "p_two": float(p_t),
        "p_two_bonf": min(1.0, 3 * float(p_t)),
    })


lines = []
def log(s=""): print(s); lines.append(s)

log("Three-way LOO out-of-sample fit test")
log("=" * 78)
log(f"N LOO experiments                : {N}")
log(f"LOO_EXP_ROOT (B + A_smoothed)    : {LOO_EXP_ROOT}")
log(f"NS_EXP_ROOT  (A_unsmoothed src)  : {NS_EXP_ROOT}")
log("  A_unsmoothed PCDs are taken from mouse-consensus-pipeline/exp_<bootstrap>/pcd_unsmoothed/")
log("  for each LOO experiment, where <bootstrap> = LOO experiment's cyclic-next specimen.")
log("")
log(f"{'pipeline':<16} {'median dim':>12} {'mean dim':>12} {'median mm':>12} {'mean mm':>12}")
for p in PIPELINES:
    log(f"{p:<16} {np.median(rms_dim[p]):>12.5f} {np.mean(rms_dim[p]):>12.5f} "
        f"{np.median(rms_mm[p]):>12.4f} {np.mean(rms_mm[p]):>12.4f}")
log("")
log("Pairwise Wilcoxon (paired across LOO experiments; Bonferroni × 3):")
for t in pairwise:
    log(f"  {t['p1']:<16} vs {t['p2']:<16}   "
        f"median {t['median_p1']:.5f} vs {t['median_p2']:.5f}   "
        f"{t['p1']}<{t['p2']}: {t['n_p1_lt_p2']}/{N}  tied: {t['n_eq']}")
    log(f"      two-sided p = {t['p_two']:.3g}   (Bonferroni × 3 = {t['p_two_bonf']:.3g})")
    log(f"      less        p = {t['p_less']:.3g}   greater p = {t['p_greater']:.3g}")
log("")
log("Interpretation:")
log("  For each LOO experiment, the held-out specimen is never seen by the consensus")
log("  build (B_consensus). For A_smoothed and A_unsmoothed there is no atlas build; the")
log("  fixed reference is the bootstrap specimen's smoothed-or-raw mesh respectively.")
log("  Lower rms = the held-out specimen sits closer to the training-set GPA mean")
log("  under that pipeline's PCD extraction.")
log("  A_unsmoothed reflects the actual geomorphTab production behaviour (raw PLY as")
log("  matchingPCD template, no smoothing, no iteration).")

stats_path = os.path.join(REPORT, "loo_fit_3way_stats.txt")
open(stats_path, "w").write("\n".join(lines) + "\n")
print(f"wrote {stats_path}")


# ── Figure ────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Panel 1: triptych scatter — A_unsmoothed vs B, A_smoothed vs B, A_unsmoothed vs A_smoothed
ax = axes[0]
mx = max(max(rms_mm[p].max() for p in PIPELINES), 1e-3)
mn = min(min(rms_mm[p].min() for p in PIPELINES), 1e-3)
pad = 0.05 * (mx - mn)
xlim = (mn - pad, mx + pad)
ax.plot(xlim, xlim, "k--", lw=1, alpha=0.5, label="y = x")
# B (y-axis) vs each A (x-axis)
ax.scatter(rms_mm["A_unsmoothed"], rms_mm["B_consensus"], s=22, alpha=0.75,
           color=COLOURS["A_unsmoothed"], label="B vs A_unsmoothed")
ax.scatter(rms_mm["A_smoothed"],   rms_mm["B_consensus"], s=22, alpha=0.75,
           color=COLOURS["A_smoothed"], marker="^", label="B vs A_smoothed")
ax.set_xlim(xlim); ax.set_ylim(xlim); ax.set_aspect("equal")
ax.set_xlabel("Held-out residual under fixed reference (mm)")
ax.set_ylabel("Held-out residual under consensus B (mm)")
ax.set_title(f"LOO out-of-sample fit  ({N} held-out specimens)\n"
             "dots below y=x → consensus tightens")
ax.legend()
ax.grid(alpha=0.3)

# Panel 2: 3-way boxplot
ax = axes[1]
data = [rms_mm[p] for p in PIPELINES]
bp = ax.boxplot(data, tick_labels=PIPELINES, patch_artist=True, showfliers=True)
for box, p in zip(bp["boxes"], PIPELINES):
    box.set(facecolor=COLOURS[p], alpha=0.85)
for i, p in enumerate(PIPELINES):
    ax.scatter(np.full_like(rms_mm[p], i + 1) + np.random.uniform(-0.1, 0.1, size=len(rms_mm[p])),
               rms_mm[p], s=10, alpha=0.45, color="k", zorder=3)
ax.set_ylabel("Held-out Procrustes residual (mm)")
ax.set_title("Distribution across held-out specimens")
ax.grid(alpha=0.3, axis="y")

plt.suptitle(f"Three-way LOO out-of-sample fit — mouse (n={N})", fontsize=13.5, y=1.02)
plt.tight_layout()
png_path = os.path.join(REPORT, "loo_fit_3way.png")
plt.savefig(png_path, dpi=140, bbox_inches="tight")
plt.close()
print(f"wrote {png_path}")

print(f"\nReport in {REPORT}/")
