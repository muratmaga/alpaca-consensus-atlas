#!/usr/bin/env python3
"""Three-way k-means stability test for the mouse consensus pipeline.

For each bootstrap-reference choice i ∈ trial set, run the
GPA→PCA→k-means template-selection pipeline three ways:

  Pipeline B            template = consensus_atlas.ply        (consensus, no smoothing)
  Pipeline A_smoothed   template = reference_smoothed.ply     (20-iter Taubin reference)
  Pipeline A_unsmoothed template = raw unsmoothed PLY         (geomorphTab production behaviour)

For each trial × pipeline:
  - GPA-align the 62 PCDs from that exp's pcd/, pcd_raw/, or pcd_unsmoothed/
  - PCA on the vectorised GPA-aligned configurations, keep all N-1 PCs
  - scipy.cluster.vq.kmeans (thresh=0, iter=100, np.random.seed(1000) per call)
  - Pick K specimens nearest each cluster centroid

Then across N_TRIALS reference choices, measure pick-set stability per
pipeline:
  - pairwise Jaccard of pick K-tuples
  - per-specimen pick frequency
  - entropy of the pick distribution
  - unique-specimen count (out of 62)

Cross-pipeline tests (paired Wilcoxon over trial pairs):
  - B  vs A_smoothed
  - B  vs A_unsmoothed
  - A_smoothed vs A_unsmoothed
With Bonferroni correction over the 3 pairwise tests.

Reads from EXP_ROOT/exp_*/{pcd,pcd_raw,pcd_unsmoothed}/.

Outputs to EXP_ROOT/report_kmeans_stability_3way_n<N>_k<K>/:
  manifest.json                          — trial list, seeds, K, pipelines
  kmeans_picks_3way.csv                  — per (trial, pipeline) K-tuple
  pick_frequency_3way.csv                — per (specimen, pipeline) count
  jaccard_pairs_3way.csv                 — per (trial_i, trial_j) three Jaccards
  kmeans_stability_3way_stats.txt        — pipeline summaries + pairwise Wilcoxons
  kmeans_stability_3way.png              — 3-column boxplot + per-specimen bars

Env vars:
  EXP_ROOT      (default: mouse-consensus-pipeline local path)
  N_TRIALS      (default: 62)
  K_TEMPLATES   (default: 5)
  TRIAL_SEED    (default: 42)
"""
import os, json, glob, csv
from itertools import combinations
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.vq import kmeans, vq
from scipy.stats import wilcoxon

EXP_ROOT = os.environ.get(
    "EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline",
)
N_TRIALS    = int(os.environ.get("N_TRIALS", "62"))
K           = int(os.environ.get("K_TEMPLATES", "5"))
KMEANS_ITER = 100
KMEANS_SEED = 1000
TRIAL_SEED  = 42

PIPELINES = [
    ("B_consensus",   "pcd",            "consensus_atlas.ply"),
    ("A_smoothed",    "pcd_raw",        "reference_smoothed.ply"),
    ("A_unsmoothed",  "pcd_unsmoothed", "raw_reference.ply"),
]
PIPELINE_NAMES = [p[0] for p in PIPELINES]
PIPELINE_COLOURS = {
    "B_consensus":   "#5e8db4",
    "A_smoothed":    "#c47474",
    "A_unsmoothed":  "#7ab07a",
}

REPORT = os.path.join(EXP_ROOT, f"report_kmeans_stability_3way_n{N_TRIALS}_k{K}")
os.makedirs(REPORT, exist_ok=True)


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
    cs = np.sqrt((X ** 2).sum(axis=(1, 2), keepdims=True))
    cs[cs == 0] = 1.0
    X /= cs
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
    return X


def pca_scores(aligned):
    N = aligned.shape[0]
    F = aligned.reshape(N, -1)
    F = F - F.mean(axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(F, full_matrices=False)
    return (U * S)[:, :N - 1]


def kmeans_pick(scores, K, fns):
    np.random.seed(KMEANS_SEED)
    centers, _ = kmeans(scores, K, thresh=0, iter=KMEANS_ITER)
    cluster_id, min_dists = vq(scores, centers)
    picks = []
    for k in range(K):
        idx = [j for j, c in enumerate(cluster_id) if c == k]
        if not idx:
            continue
        dists = [min_dists[j] for j in idx]
        picks.append(fns[idx[int(np.argmin(dists))]])
    return tuple(sorted(picks))


def jaccard(a, b):
    sa, sb = set(a), set(b)
    return 1.0 if (not sa and not sb) else len(sa & sb) / len(sa | sb)


def entropy_of(counts):
    c = np.asarray([v for v in counts if v > 0], dtype=np.float64)
    p = c / c.sum()
    return float(-(p * np.log2(p)).sum())


# ── Trial selection ─────────────────────────────────────────────────────────
all_exps = sorted(d for d in os.listdir(EXP_ROOT) if d.startswith("exp_"))
rng = np.random.default_rng(TRIAL_SEED)
chosen_idx = sorted(rng.choice(len(all_exps), N_TRIALS, replace=False).tolist())
trials = [all_exps[i] for i in chosen_idx]
print(f"Trial selection ({N_TRIALS}, seed={TRIAL_SEED}): {trials[:3]} ... {trials[-3:]}")


# ── Run k-means for each (trial, pipeline) ─────────────────────────────────
picks = {p: {} for p in PIPELINE_NAMES}
canonical_fns = None
for trial in trials:
    exp_dir = os.path.join(EXP_ROOT, trial)
    triplet = {}
    for pname, subdir, _ in PIPELINES:
        pcd_dir = os.path.join(exp_dir, subdir)
        if not os.path.isdir(pcd_dir):
            print(f"WARN {trial}/{subdir} missing — skipping")
            triplet = None
            break
        cfgs, fns = load_pcd(pcd_dir)
        if canonical_fns is None:
            canonical_fns = fns
        if fns != canonical_fns:
            print(f"WARN {trial}/{subdir}: filenames differ from canonical — skipping")
            triplet = None
            break
        triplet[pname] = (cfgs, fns)
    if triplet is None:
        continue
    for pname, (cfgs, fns) in triplet.items():
        scores = pca_scores(gpa(cfgs))
        picks[pname][trial] = kmeans_pick(scores, K, fns)

# Keep only trials where all three pipelines succeeded.
trials = sorted(set.intersection(*[set(picks[p].keys()) for p in PIPELINE_NAMES]))
print(f"Trials with all three pipelines run: {len(trials)}")


# ── Manifest ───────────────────────────────────────────────────────────────
with open(os.path.join(REPORT, "manifest.json"), "w") as f:
    json.dump({
        "trial_seed": TRIAL_SEED,
        "kmeans_seed": KMEANS_SEED,
        "kmeans_iter": KMEANS_ITER,
        "K": K,
        "n_trials": len(trials),
        "exp_root": EXP_ROOT,
        "pipelines": [{"name": n, "subdir": s, "template": t}
                      for n, s, t in PIPELINES],
        "trials": trials,
    }, f, indent=2)


# ── Picks table ────────────────────────────────────────────────────────────
with open(os.path.join(REPORT, "kmeans_picks_3way.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["trial", "pipeline"] + [f"pick{i+1}" for i in range(K)])
    for t in trials:
        for pname in PIPELINE_NAMES:
            row = list(picks[pname][t])
            w.writerow([t, pname] + row + [""] * (K - len(row)))


# ── Pairwise Jaccards within each pipeline ────────────────────────────────
jaccards = {p: [] for p in PIPELINE_NAMES}
pair_labels = []
for ti, tj in combinations(trials, 2):
    pair_labels.append((ti, tj))
    for pname in PIPELINE_NAMES:
        jaccards[pname].append(jaccard(picks[pname][ti], picks[pname][tj]))
jaccards = {p: np.array(v) for p, v in jaccards.items()}

with open(os.path.join(REPORT, "jaccard_pairs_3way.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["trial_i", "trial_j"] + [f"jaccard_{p}" for p in PIPELINE_NAMES])
    for (ti, tj), jb, ja_s, ja_u in zip(
        pair_labels, jaccards["B_consensus"], jaccards["A_smoothed"], jaccards["A_unsmoothed"]
    ):
        w.writerow([ti, tj, f"{jb:.4f}", f"{ja_s:.4f}", f"{ja_u:.4f}"])


# ── Per-specimen pick frequency ───────────────────────────────────────────
all_specs = sorted({s for p in PIPELINE_NAMES for tps in picks[p].values() for s in tps})
freq = {p: {s: 0 for s in all_specs} for p in PIPELINE_NAMES}
for p in PIPELINE_NAMES:
    for t in trials:
        for s in picks[p][t]:
            freq[p][s] += 1

with open(os.path.join(REPORT, "pick_frequency_3way.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["specimen"] + [f"freq_{p}" for p in PIPELINE_NAMES])
    for s in sorted(all_specs, key=lambda x: -sum(freq[p][x] for p in PIPELINE_NAMES)):
        w.writerow([s] + [freq[p][s] for p in PIPELINE_NAMES])


# ── Wilcoxon tests across pipeline pairs ──────────────────────────────────
pairwise_tests = []
for p1, p2 in combinations(PIPELINE_NAMES, 2):
    j1, j2 = jaccards[p1], jaccards[p2]
    stat_g, p_g = wilcoxon(j1, j2, alternative="greater")
    stat_l, p_l = wilcoxon(j1, j2, alternative="less")
    stat_t, p_t = wilcoxon(j1, j2, alternative="two-sided")
    n_p1_gt_p2 = int((j1 > j2).sum())
    n_p1_lt_p2 = int((j1 < j2).sum())
    n_eq      = int((j1 == j2).sum())
    pairwise_tests.append({
        "p1": p1, "p2": p2,
        "med_p1": float(np.median(j1)), "med_p2": float(np.median(j2)),
        "mean_p1": float(np.mean(j1)),  "mean_p2": float(np.mean(j2)),
        "n_p1_gt": n_p1_gt_p2, "n_p1_lt": n_p1_lt_p2, "n_eq": n_eq,
        "stat_g": int(stat_g), "p_g": float(p_g),
        "stat_l": int(stat_l), "p_l": float(p_l),
        "stat_t": int(stat_t), "p_t": float(p_t),
    })


# ── Summary text ──────────────────────────────────────────────────────────
lines = []
def log(s=""): print(s); lines.append(s)

log("3-way k-means stability test")
log("=" * 78)
log(f"K (templates per run)           : {K}")
log(f"N trial bootstrap-references    : {len(trials)}  (seed {TRIAL_SEED})")
log(f"K-means seed (every call)       : {KMEANS_SEED}")
log(f"K-means iter (scipy)            : {KMEANS_ITER}")
log("")
log("Per-pipeline summary:")
log(f"  {'pipeline':<16} {'med J':>8} {'mean J':>9} {'uniq':>6}/{len(all_specs):<3} {'entropy':>9}")
for p in PIPELINE_NAMES:
    nU = sum(1 for v in freq[p].values() if v > 0)
    H  = entropy_of(freq[p].values())
    medJ = float(np.median(jaccards[p]))
    meanJ = float(np.mean(jaccards[p]))
    log(f"  {p:<16} {medJ:>8.4f} {meanJ:>9.4f} {nU:>6}/{len(all_specs):<3} {H:>9.3f}")
log("")
log("Pairwise Wilcoxon (Bonferroni correction: × 3 comparisons):")
for t in pairwise_tests:
    delta_dir = "−" if t["mean_p1"] > t["mean_p2"] else "+"
    log(f"  {t['p1']:<16} vs {t['p2']:<16}  med {t['med_p1']:.3f} vs {t['med_p2']:.3f}  "
        f"mean {t['mean_p1']:.3f} vs {t['mean_p2']:.3f}  "
        f"{t['p1']}>{t['p2']}: {t['n_p1_gt']}/{len(pair_labels)}  "
        f"tied: {t['n_eq']}")
    log(f"      Wilcoxon two-sided  p = {t['p_t']:.3g}   "
        f"(Bonferroni × 3 = {min(1.0, 3 * t['p_t']):.3g})")
    log(f"      Wilcoxon greater    p = {t['p_g']:.3g}")
log("")
log("Interpretation:")
log("  Lower 'uniq' / 'entropy' and higher 'med/mean J' = more consistent picks")
log("  across reference choices. B_consensus should win on all three counts if")
log("  the consensus pipeline genuinely produces more reference-invariant")
log("  downstream morphospaces.")
log("  A_smoothed vs A_unsmoothed quantifies how much the pre-smoothing step")
log("  alone changes the geomorphTab production behaviour.")

with open(os.path.join(REPORT, "kmeans_stability_3way_stats.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")


# ── Figure ─────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(15, 6))

# Panel 1: 3-way Jaccard boxplot
ax = axes[0]
data = [jaccards[p] for p in PIPELINE_NAMES]
bp = ax.boxplot(data, tick_labels=PIPELINE_NAMES, patch_artist=True, showfliers=True)
for box, p in zip(bp["boxes"], PIPELINE_NAMES):
    box.set(facecolor=PIPELINE_COLOURS[p], alpha=0.85)
for i, p in enumerate(PIPELINE_NAMES):
    ax.scatter(np.full_like(jaccards[p], i + 1) + np.random.uniform(-0.12, 0.12, size=len(jaccards[p])),
               jaccards[p], s=3, alpha=0.18, color="k", zorder=3)
ax.set_ylim(-0.05, 1.05)
ax.set_ylabel(f"Pairwise Jaccard of K-means picks (K={K})")
ax.set_title(f"Pick consistency across {len(trials)} reference choices\n({len(pair_labels)} pairs each pipeline)")
ax.grid(alpha=0.3, axis="y")

# Panel 2: per-specimen pick frequencies — 3-bar grouped
ax = axes[1]
order = sorted(all_specs, key=lambda s: -sum(freq[p][s] for p in PIPELINE_NAMES))
x = np.arange(len(order))
w = 0.28
for i, p in enumerate(PIPELINE_NAMES):
    vals = [freq[p][s] for s in order]
    ax.bar(x + (i - 1) * w, vals, width=w, label=p, color=PIPELINE_COLOURS[p], alpha=0.9)
ax.set_xticks(x)
ax.set_xticklabels([s.replace(".ply", "") for s in order], rotation=80, fontsize=7)
ax.set_ylabel(f"# trials (out of {len(trials)}) that picked this specimen")
ax.set_title("Per-specimen k-means pick frequency  "
             f"(B uniq={sum(1 for v in freq['B_consensus'].values() if v>0)},  "
             f"A_smooth uniq={sum(1 for v in freq['A_smoothed'].values() if v>0)},  "
             f"A_raw uniq={sum(1 for v in freq['A_unsmoothed'].values() if v>0)})")
ax.legend()
ax.grid(alpha=0.3, axis="y")

plt.suptitle(f"3-way K-means stability — K={K}, n_trials={len(trials)}",
             fontsize=13.5, y=1.02)
plt.tight_layout()
out_png = os.path.join(REPORT, "kmeans_stability_3way.png")
plt.savefig(out_png, dpi=140, bbox_inches="tight")
plt.close()

print(f"\nReport in {REPORT}/")
