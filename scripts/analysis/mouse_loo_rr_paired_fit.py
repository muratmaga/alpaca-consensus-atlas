#!/usr/bin/env python3
"""Round-robin LOO paired-fit test for the mouse pipeline.

For every (held-out specimen i, bootstrap specimen j) pair in the round-robin
(i, j ∈ 1..62, i != j; 3782 pairs total), compute the per-pair Procrustes
residual under two pipelines:

  Pipeline B (consensus): residual of i's PCD (extracted against the LOO
    consensus atlas built from 61 specimens, bootstrapped from j) to the GPA
    mean of the other 61 training PCDs in the same pipeline.

  Pipeline A (original Templates): residual of i's PCD (extracted against j's
    raw bootstrap PLY) to the GPA mean of the other 61 training PCDs in the
    same pipeline.

Within-pair difference d(i, j) = r_B(i, j) - r_A(i, j) isolates the consensus-
iteration effect for that specific (held-out, bootstrap) pair.

Two levels of statistical reporting:
  - Per-specimen (n = 62, primary inferential): for each i, aggregate the 61
    d(i, j) values to a mean δ(i). Paired Wilcoxon signed-rank on the 62 δ(i)
    values (equivalent to paired Wilcoxon on the specimen-level means of r_A
    and r_B). This is the headline test.
  - Per-pair (n = 3782, descriptive only): how many of the 3782 pair-level
    differences are negative (consensus tighter) vs positive (consensus
    looser). Reported as a descriptive count, NOT a hypothesis test, because
    the 3782 observations are not independent (clustered by held-out specimen).

Inputs:
  LOO_RR_EXP_ROOT/exp_h{HID}_b{BID}/pcd/*.mrk.json   — 62 PCDs per pair (B)
  NS_EXP_ROOT/exp_{BID}/pcd_unsmoothed/*.mrk.json    — 62 PCDs per bootstrap (A)
                                                       (same for every i that uses
                                                       this bootstrap j; the held-out
                                                       only enters the GPA-mean step)

Outputs (LOO_RR_EXP_ROOT/report_loo_rr_fit/):
  loo_rr_per_pair.csv         all 3782 (i, j) rows with r_A, r_B, d
  loo_rr_per_specimen.csv     62 rows: per-specimen mean r_A, mean r_B, δ
  loo_rr_stats.txt            Wilcoxon test + descriptive summary
  loo_rr_heatmap.png          62×61 heatmap of d(i, j)
  loo_rr_per_specimen.png     scatter + boxplot of specimen-level δ
"""
import os, json, glob, csv, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

LOO_RR_EXP_ROOT = os.environ.get(
    "LOO_RR_EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-LOO-RR",
)
NS_EXP_ROOT = os.environ.get(
    "NS_EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline",
)
REPORT = os.path.join(LOO_RR_EXP_ROOT, "report_loo_rr_fit")
os.makedirs(REPORT, exist_ok=True)


# ── Helpers ──────────────────────────────────────────────────────────────────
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


# ── Build the bootstrap-id → mouse-consensus-pipeline exp lookup ──────────────────
ns_bootstrap_to_exp = {}
for ns_exp in sorted(d for d in os.listdir(NS_EXP_ROOT) if d.startswith("exp_")):
    ref_txt = os.path.join(NS_EXP_ROOT, ns_exp, "reference.txt")
    if os.path.isfile(ref_txt):
        ns_bootstrap_to_exp[open(ref_txt).read().strip()] = ns_exp


# ── Enumerate LOO-RR exps ───────────────────────────────────────────────────
exp_re = re.compile(r"^exp_h(\d{3})_b(\d{3})$")
exp_dirs = [d for d in sorted(os.listdir(LOO_RR_EXP_ROOT)) if exp_re.match(d)]
print(f"Round-robin LOO experiments found: {len(exp_dirs)} (expected 3782)")

# Cache A PCDs by bootstrap_file so we only load each once
a_pcd_cache = {}


def get_a_pcds(bootstrap_file):
    if bootstrap_file not in a_pcd_cache:
        ns_exp = ns_bootstrap_to_exp.get(bootstrap_file)
        if not ns_exp:
            raise RuntimeError(f"no NS exp for bootstrap {bootstrap_file}")
        pcd_dir = os.path.join(NS_EXP_ROOT, ns_exp, "pcd_unsmoothed")
        a_pcd_cache[bootstrap_file] = load_pcd(pcd_dir)
    return a_pcd_cache[bootstrap_file]


# ── Process every (held-out, bootstrap) pair ────────────────────────────────
rows = []
for ri, exp in enumerate(exp_dirs):
    exp_dir = os.path.join(LOO_RR_EXP_ROOT, exp)
    try:
        heldout_file = open(os.path.join(exp_dir, "heldout.txt")).read().strip()
        bootstrap_file = open(os.path.join(exp_dir, "reference.txt")).read().strip()
    except OSError:
        print(f"WARN {exp}: missing heldout/reference.txt — skipping")
        continue

    b_pcd_dir = os.path.join(exp_dir, "pcd")
    if not os.path.isdir(b_pcd_dir):
        print(f"WARN {exp}: no pcd/ dir — skipping")
        continue

    pcd_b, fns_b = load_pcd(b_pcd_dir)
    pcd_a, fns_a = get_a_pcds(bootstrap_file)
    if fns_b != fns_a:
        print(f"WARN {exp}: specimen sets differ between pipelines — skipping")
        continue
    try:
        held_idx = fns_b.index(heldout_file)
    except ValueError:
        print(f"WARN {exp}: heldout {heldout_file} not in PCDs — skipping")
        continue

    mask = np.ones(len(fns_b), dtype=bool); mask[held_idx] = False

    # B side
    aligned_b, mu_b, cs_b = gpa_train(pcd_b[mask])
    proj_b, _ = project_holdout(pcd_b[held_idx], mu_b)
    r_b_dim = proc_dist(proj_b, mu_b)
    r_b_mm  = r_b_dim * float(cs_b.mean())

    # A side
    aligned_a, mu_a, cs_a = gpa_train(pcd_a[mask])
    proj_a, _ = project_holdout(pcd_a[held_idx], mu_a)
    r_a_dim = proc_dist(proj_a, mu_a)
    r_a_mm  = r_a_dim * float(cs_a.mean())

    rows.append({
        "exp": exp,
        "heldout": heldout_file,
        "bootstrap": bootstrap_file,
        "r_a_dim": r_a_dim, "r_b_dim": r_b_dim,
        "r_a_mm":  r_a_mm,  "r_b_mm":  r_b_mm,
        "d_dim":   r_b_dim - r_a_dim,
        "d_mm":    r_b_mm  - r_a_mm,
    })

    if (ri + 1) % 200 == 0:
        print(f"  {ri+1}/{len(exp_dirs)}")

print(f"Processed {len(rows)} pairs")


# ── Per-pair CSV ────────────────────────────────────────────────────────────
per_pair_path = os.path.join(REPORT, "loo_rr_per_pair.csv")
with open(per_pair_path, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["exp", "heldout", "bootstrap", "r_a_dim", "r_b_dim", "r_a_mm", "r_b_mm", "d_dim", "d_mm"])
    for r in rows:
        w.writerow([r["exp"], r["heldout"], r["bootstrap"],
                    f"{r['r_a_dim']:.6f}", f"{r['r_b_dim']:.6f}",
                    f"{r['r_a_mm']:.5f}",  f"{r['r_b_mm']:.5f}",
                    f"{r['d_dim']:+.6f}",   f"{r['d_mm']:+.5f}"])
print(f"wrote {per_pair_path}")


# ── Per-specimen aggregation ────────────────────────────────────────────────
by_heldout = {}
for r in rows:
    by_heldout.setdefault(r["heldout"], []).append(r)

per_specimen_rows = []
for heldout in sorted(by_heldout.keys()):
    rs = by_heldout[heldout]
    r_a_dim = np.array([r["r_a_dim"] for r in rs])
    r_b_dim = np.array([r["r_b_dim"] for r in rs])
    r_a_mm  = np.array([r["r_a_mm"]  for r in rs])
    r_b_mm  = np.array([r["r_b_mm"]  for r in rs])
    per_specimen_rows.append({
        "heldout": heldout,
        "n_pairs": len(rs),
        "mean_r_a_dim": float(r_a_dim.mean()), "mean_r_b_dim": float(r_b_dim.mean()),
        "mean_r_a_mm":  float(r_a_mm.mean()),  "mean_r_b_mm":  float(r_b_mm.mean()),
        "delta_dim":    float(r_b_dim.mean() - r_a_dim.mean()),
        "delta_mm":     float(r_b_mm.mean()  - r_a_mm.mean()),
    })

per_spec_path = os.path.join(REPORT, "loo_rr_per_specimen.csv")
with open(per_spec_path, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["heldout", "n_pairs",
                "mean_r_a_dim", "mean_r_b_dim",
                "mean_r_a_mm",  "mean_r_b_mm",
                "delta_dim", "delta_mm"])
    for r in per_specimen_rows:
        w.writerow([r["heldout"], r["n_pairs"],
                    f"{r['mean_r_a_dim']:.6f}", f"{r['mean_r_b_dim']:.6f}",
                    f"{r['mean_r_a_mm']:.5f}",  f"{r['mean_r_b_mm']:.5f}",
                    f"{r['delta_dim']:+.6f}",   f"{r['delta_mm']:+.5f}"])
print(f"wrote {per_spec_path}")


# ── Primary inferential test: paired Wilcoxon on 62 specimen-level means ────
ma = np.array([r["mean_r_a_dim"] for r in per_specimen_rows])
mb = np.array([r["mean_r_b_dim"] for r in per_specimen_rows])
n_specs = len(per_specimen_rows)

stat_l, p_l = wilcoxon(mb, ma, alternative="less")
stat_g, p_g = wilcoxon(mb, ma, alternative="greater")
stat_t, p_t = wilcoxon(mb, ma, alternative="two-sided")
n_b_lt_a = int((mb < ma).sum())
n_b_gt_a = int((mb > ma).sum())
n_eq     = int((mb == ma).sum())

# Per-pair descriptive count
d_all = np.array([r["d_dim"] for r in rows])
n_pairs_b_lt_a = int((d_all < 0).sum())
n_pairs_b_gt_a = int((d_all > 0).sum())
n_pairs_eq    = int((d_all == 0).sum())


lines = []
def _log(s=""):
    print(s); lines.append(s)

_log("Round-robin LOO paired-fit test  (mouse, 62 × 61 = 3782 pairs)")
_log("=" * 78)
_log(f"LOO_RR_EXP_ROOT : {LOO_RR_EXP_ROOT}")
_log(f"NS_EXP_ROOT     : {NS_EXP_ROOT}")
_log(f"N pairs found   : {len(rows)} / 3782")
_log(f"N specimens     : {n_specs}")
_log("")
_log("PRIMARY TEST — paired Wilcoxon on 62 specimen-level mean residuals")
_log("(each specimen contributes one observation = mean over 61 bootstrap choices)")
_log(f"  median mean_r_A (original Templates): {np.median(ma):.5f}  (dim)")
_log(f"  median mean_r_B (consensus)         : {np.median(mb):.5f}  (dim)")
_log(f"  median ratio mean_r_B / mean_r_A    : {float(np.median(mb/ma)):.4f}")
_log(f"  specimens with mean_r_B < mean_r_A  : {n_b_lt_a} / {n_specs}")
_log(f"  Wilcoxon (alt='less', B < A)        : W = {stat_l:.0f}  p = {p_l:.3g}")
_log(f"  Wilcoxon (alt='greater', B > A)     : W = {stat_g:.0f}  p = {p_g:.3g}")
_log(f"  Wilcoxon (two-sided)                : W = {stat_t:.0f}  p = {p_t:.3g}")
_log("")
_log(f"DESCRIPTIVE — pair-level signs across all {len(rows)} (held-out, bootstrap) pairs:")
_log(f"  consensus tighter (d < 0)  : {n_pairs_b_lt_a} / {len(rows)}  ({100.*n_pairs_b_lt_a/len(rows):.1f}%)")
_log(f"  consensus looser  (d > 0)  : {n_pairs_b_gt_a} / {len(rows)}  ({100.*n_pairs_b_gt_a/len(rows):.1f}%)")
_log(f"  tied              (d = 0)  : {n_pairs_eq} / {len(rows)}")
_log(f"  NOTE: this count is descriptive only — the 3782 observations are not")
_log(f"  independent (clustered by held-out specimen). The primary test above")
_log(f"  aggregates to one observation per specimen before applying Wilcoxon.")

stats_path = os.path.join(REPORT, "loo_rr_stats.txt")
open(stats_path, "w").write("\n".join(lines) + "\n")
print(f"wrote {stats_path}")


# ── Heatmap of d(i, j) ──────────────────────────────────────────────────────
# Build a 62×62 matrix with NaN on the diagonal (i == j is invalid).
heldouts   = sorted({r["heldout"]   for r in rows})
bootstraps = sorted({r["bootstrap"] for r in rows})
ho_idx = {h: i for i, h in enumerate(heldouts)}
bo_idx = {b: i for i, b in enumerate(bootstraps)}
H = len(heldouts); B = len(bootstraps)
D = np.full((H, B), np.nan, dtype=np.float64)
for r in rows:
    D[ho_idx[r["heldout"]], bo_idx[r["bootstrap"]]] = r["d_mm"]

fig, ax = plt.subplots(figsize=(14, 13))
vmax = float(np.nanmax(np.abs(D)))
im = ax.imshow(D, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
fig.colorbar(im, ax=ax, shrink=0.7, label=r"$d(i,j) = r_B - r_A$  (mm)")
ax.set_xticks(range(B)); ax.set_xticklabels([b.replace(".ply", "") for b in bootstraps], rotation=90, fontsize=6)
ax.set_yticks(range(H)); ax.set_yticklabels([h.replace(".ply", "") for h in heldouts], fontsize=6)
ax.set_xlabel("Bootstrap specimen (j)")
ax.set_ylabel("Held-out specimen (i)")
ax.set_title(f"Round-robin LOO  d(i, j) = r_B − r_A  (n = {len(rows)} pairs)\n"
             "blue: consensus tighter   |   red: consensus looser   |   white: tied")
plt.tight_layout()
heatmap_path = os.path.join(REPORT, "loo_rr_heatmap.png")
plt.savefig(heatmap_path, dpi=140, bbox_inches="tight"); plt.close()
print(f"wrote {heatmap_path}")


# ── Specimen-level scatter + boxplot ────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(14, 5.8))

ax = axes[0]
ma_mm = np.array([r["mean_r_a_mm"] for r in per_specimen_rows])
mb_mm = np.array([r["mean_r_b_mm"] for r in per_specimen_rows])
mn, mx = min(ma_mm.min(), mb_mm.min()), max(ma_mm.max(), mb_mm.max())
pad = 0.05 * (mx - mn)
ax.plot([mn-pad, mx+pad], [mn-pad, mx+pad], "k--", lw=1, alpha=0.6, label="y = x")
ax.scatter(ma_mm, mb_mm, s=22, alpha=0.75, color="#5e8db4")
ax.set_xlim(mn-pad, mx+pad); ax.set_ylim(mn-pad, mx+pad); ax.set_aspect("equal")
ax.set_xlabel("Specimen-level mean residual under original Templates A (mm)")
ax.set_ylabel("Specimen-level mean residual under consensus B (mm)")
ax.set_title(f"Per-specimen bootstrap-averaged residuals ({n_specs} specimens)\n"
             f"dots below y=x → consensus tighter on average")
ax.legend(); ax.grid(alpha=0.3)

ax = axes[1]
bp = ax.boxplot([ma_mm, mb_mm], tick_labels=["original Templates (A)", "consensus (B)"],
                patch_artist=True, showfliers=True)
bp["boxes"][0].set(facecolor="#7ab07a", alpha=0.85)
bp["boxes"][1].set(facecolor="#5e8db4", alpha=0.85)
rng = np.random.default_rng(0)
for i, vals in enumerate([ma_mm, mb_mm]):
    ax.scatter(np.full_like(vals, i+1) + rng.uniform(-0.08, 0.08, size=len(vals)),
               vals, s=10, alpha=0.5, color="k", zorder=3)
ax.set_ylabel("Specimen-level mean residual (mm)")
ax.set_title("Distribution across held-out specimens")
ax.grid(alpha=0.3, axis="y")

plt.suptitle(f"Round-robin LOO out-of-sample fit — bootstrap-averaged "
             f"({n_specs} specimens, {len(rows)} pairs)", fontsize=13.5, y=1.02)
plt.tight_layout()
spec_png = os.path.join(REPORT, "loo_rr_per_specimen.png")
plt.savefig(spec_png, dpi=140, bbox_inches="tight"); plt.close()
print(f"wrote {spec_png}")

print(f"\nReport in {REPORT}/")
