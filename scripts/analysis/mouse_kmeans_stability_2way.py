#!/usr/bin/env python3
"""Two-way k-means stability test for the mouse consensus pipeline.

For each bootstrap-reference choice i ∈ trial set, run the
GPA→PCA→k-means template-selection pipeline two ways:

  Pipeline A (Fixed reference): template = raw_reference.ply  (raw bootstrap PLY, no smoothing, no consensus)
  Pipeline B (Consensus):       template = consensus_atlas.ply (consensus, no final smoothing)

For each trial × pipeline:
  - GPA-align the 62 PCDs from EXP_ROOT_A/exp_*/pcd/ (A) or EXP_ROOT_B/exp_*/pcd/ (B)
  - PCA on the vectorised GPA-aligned configurations, keep all N-1 PCs
  - scipy.cluster.vq.kmeans (thresh=0, iter=100, np.random.seed(1000) per call)
  - Pick K specimens nearest each cluster centroid

Then across N_TRIALS reference choices, measure pick-set stability per
pipeline:
  - pairwise Jaccard of pick K-tuples
  - per-specimen pick frequency
  - entropy of the pick distribution
  - unique-specimen count (out of 62)

Cross-pipeline test (paired Wilcoxon over trial pairs):
  - A (Fixed reference) vs B (Consensus)

Reads from EXP_ROOT_A/exp_*/<PCD_SUBDIR>/ and EXP_ROOT_B/exp_*/<PCD_SUBDIR>/.

Outputs to EXP_ROOT_B/report_kmeans_stability_2way_n<N>_k<K>/:
  manifest.json                          — trial list, seeds, K, pipelines
  kmeans_picks_2way.csv                  — per (trial, pipeline) K-tuple
  pick_frequency_2way.csv                — per (specimen, pipeline) count
  jaccard_pairs_2way.csv                 — per (trial_i, trial_j) two Jaccards
  kmeans_stability_2way_stats.txt        — pipeline summaries + pairwise Wilcoxon
  kmeans_stability_2way.png              — 2-column boxplot + per-specimen bars

Env vars:
  EXP_ROOT_B    (default: mouse-consensus-pipeline local path, holds consensus PCDs)
  EXP_ROOT_A    (default: mouse-fixed-reference-clean local path, holds fixed-reference PCDs)
  PCD_SUBDIR    (default: pcd)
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

EXP_ROOT_B = os.environ.get(
    "EXP_ROOT_B",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline",
)
EXP_ROOT_A = os.environ.get(
    "EXP_ROOT_A",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-fixed-reference-clean",
)
PCD_SUBDIR  = os.environ.get("PCD_SUBDIR", "pcd")
N_TRIALS    = int(os.environ.get("N_TRIALS", "62"))
K           = int(os.environ.get("K_TEMPLATES", "5"))
KMEANS_ITER = 100
KMEANS_SEED = 1000
TRIAL_SEED  = 42

# A listed first by convention.
PIPELINES = [
    ("A_fixed_reference", EXP_ROOT_A, "raw_reference.ply"),
    ("B_consensus",       EXP_ROOT_B, "consensus_atlas.ply"),
]
PIPELINE_NAMES = [p[0] for p in PIPELINES]
PIPELINE_COLOURS = {
    "A_fixed_reference": "#7ab07a",
    "B_consensus":       "#5e8db4",
}

REPORT = os.path.join(EXP_ROOT_B, f"report_kmeans_stability_2way_n{N_TRIALS}_k{K}")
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


# ── Trial selection (use exp_NNN dirs present in BOTH trees) ──────────────
all_exps_B = set(d for d in os.listdir(EXP_ROOT_B) if d.startswith("exp_"))
all_exps_A = set(d for d in os.listdir(EXP_ROOT_A) if d.startswith("exp_"))
all_exps = sorted(all_exps_B & all_exps_A)
rng = np.random.default_rng(TRIAL_SEED)
chosen_idx = sorted(rng.choice(len(all_exps), N_TRIALS, replace=False).tolist())
trials = [all_exps[i] for i in chosen_idx]
print(f"Trial selection ({N_TRIALS}, seed={TRIAL_SEED}): {trials[:3]} ... {trials[-3:]}")


# ── Run k-means for each (trial, pipeline) ─────────────────────────────────
picks = {p: {} for p in PIPELINE_NAMES}
canonical_fns = None
for trial in trials:
    pair = {}
    for pname, root, _ in PIPELINES:
        pcd_dir = os.path.join(root, trial, PCD_SUBDIR)
        if not os.path.isdir(pcd_dir):
            print(f"WARN {pname} {trial}: {pcd_dir} missing — skipping")
            pair = None
            break
        cfgs, fns = load_pcd(pcd_dir)
        if canonical_fns is None:
            canonical_fns = fns
        if fns != canonical_fns:
            print(f"WARN {trial}/{subdir}: filenames differ from canonical — skipping")
            pair = None
            break
        pair[pname] = (cfgs, fns)
    if pair is None:
        continue
    for pname, (cfgs, fns) in pair.items():
        scores = pca_scores(gpa(cfgs))
        picks[pname][trial] = kmeans_pick(scores, K, fns)

# Keep only trials where both pipelines succeeded.
trials = sorted(set.intersection(*[set(picks[p].keys()) for p in PIPELINE_NAMES]))
print(f"Trials with both pipelines run: {len(trials)}")


# ── Manifest ───────────────────────────────────────────────────────────────
with open(os.path.join(REPORT, "manifest.json"), "w") as f:
    json.dump({
        "trial_seed": TRIAL_SEED,
        "kmeans_seed": KMEANS_SEED,
        "kmeans_iter": KMEANS_ITER,
        "K": K,
        "n_trials": len(trials),
        "exp_root_B": EXP_ROOT_B,
        "exp_root_A": EXP_ROOT_A,
        "pcd_subdir": PCD_SUBDIR,
        "pipelines": [{"name": n, "root": r, "template": t}
                      for n, r, t in PIPELINES],
        "trials": trials,
    }, f, indent=2)


# ── Picks table ────────────────────────────────────────────────────────────
with open(os.path.join(REPORT, "kmeans_picks_2way.csv"), "w", newline="") as f:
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

with open(os.path.join(REPORT, "jaccard_pairs_2way.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["trial_i", "trial_j"] + [f"jaccard_{p}" for p in PIPELINE_NAMES])
    for (ti, tj), ja, jb in zip(
        pair_labels, jaccards["A_fixed_reference"], jaccards["B_consensus"]
    ):
        w.writerow([ti, tj, f"{ja:.4f}", f"{jb:.4f}"])


# ── Per-specimen pick frequency ───────────────────────────────────────────
all_specs = sorted({s for p in PIPELINE_NAMES for tps in picks[p].values() for s in tps})
freq = {p: {s: 0 for s in all_specs} for p in PIPELINE_NAMES}
for p in PIPELINE_NAMES:
    for t in trials:
        for s in picks[p][t]:
            freq[p][s] += 1

with open(os.path.join(REPORT, "pick_frequency_2way.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["specimen"] + [f"freq_{p}" for p in PIPELINE_NAMES])
    for s in sorted(all_specs, key=lambda x: -sum(freq[p][x] for p in PIPELINE_NAMES)):
        w.writerow([s] + [freq[p][s] for p in PIPELINE_NAMES])


# ── Wilcoxon test: A vs B ─────────────────────────────────────────────────
jA, jB = jaccards["A_fixed_reference"], jaccards["B_consensus"]
stat_g, p_g = wilcoxon(jB, jA, alternative="greater")    # B > A?
stat_t, p_t = wilcoxon(jB, jA, alternative="two-sided")
n_B_gt_A = int((jB > jA).sum())
n_B_lt_A = int((jB < jA).sum())
n_eq     = int((jB == jA).sum())


# ── Summary text ──────────────────────────────────────────────────────────
lines = []
def log(s=""): print(s); lines.append(s)

log("2-way k-means stability test")
log("=" * 78)
log(f"K (templates per run)           : {K}")
log(f"N trial bootstrap-references    : {len(trials)}  (seed {TRIAL_SEED})")
log(f"K-means seed (every call)       : {KMEANS_SEED}")
log(f"K-means iter (scipy)            : {KMEANS_ITER}")
log("")
log("Per-pipeline summary:")
log(f"  {'pipeline':<22} {'med J':>8} {'mean J':>9} {'uniq':>6}/{len(all_specs):<3} {'entropy':>9}")
for p in PIPELINE_NAMES:
    nU = sum(1 for v in freq[p].values() if v > 0)
    H  = entropy_of(freq[p].values())
    medJ = float(np.median(jaccards[p]))
    meanJ = float(np.mean(jaccards[p]))
    log(f"  {p:<22} {medJ:>8.4f} {meanJ:>9.4f} {nU:>6}/{len(all_specs):<3} {H:>9.3f}")
log("")
log("Paired Wilcoxon (B = Consensus vs A = Fixed reference):")
log(f"  median Jaccard  : A = {float(np.median(jA)):.3f}   B = {float(np.median(jB)):.3f}")
log(f"  mean Jaccard    : A = {float(np.mean(jA)):.3f}   B = {float(np.mean(jB)):.3f}")
log(f"  pairs where B > A : {n_B_gt_A} / {len(pair_labels)}")
log(f"  pairs where A > B : {n_B_lt_A} / {len(pair_labels)}")
log(f"  pairs equal       : {n_eq} / {len(pair_labels)}")
log(f"  Wilcoxon two-sided   p = {p_t:.3g}   (statistic = {int(stat_t)})")
log(f"  Wilcoxon greater B>A p = {p_g:.3g}   (statistic = {int(stat_g)})")
log("")
log("Interpretation:")
log("  Lower 'uniq' / 'entropy' and higher 'med/mean J' = more consistent picks")
log("  across reference choices.")

with open(os.path.join(REPORT, "kmeans_stability_2way_stats.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")


# ── Figure ─────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Panel 1: 2-way Jaccard boxplot (A first, then B)
ax = axes[0]
data = [jaccards[p] for p in PIPELINE_NAMES]
labels = ["Fixed reference (A)", "Consensus (B)"]
bp = ax.boxplot(data, tick_labels=labels, patch_artist=True, showfliers=True)
for box, p in zip(bp["boxes"], PIPELINE_NAMES):
    box.set(facecolor=PIPELINE_COLOURS[p], alpha=0.85)
for i, p in enumerate(PIPELINE_NAMES):
    ax.scatter(np.full_like(jaccards[p], i + 1) + np.random.uniform(-0.12, 0.12, size=len(jaccards[p])),
               jaccards[p], s=3, alpha=0.18, color="k", zorder=3)
ax.set_ylim(-0.05, 1.05)
ax.set_ylabel(f"Pairwise Jaccard of K-means picks (K={K})")
ax.set_title(f"Pick consistency across {len(trials)} reference choices\n({len(pair_labels)} pairs each pipeline)")
ax.grid(alpha=0.3, axis="y")

# Panel 2: per-specimen pick frequencies, 2-bar grouped, A first
ax = axes[1]
order = sorted(all_specs, key=lambda s: -sum(freq[p][s] for p in PIPELINE_NAMES))
x = np.arange(len(order))
w = 0.4
for i, p in enumerate(PIPELINE_NAMES):
    vals = [freq[p][s] for s in order]
    ax.bar(x + (i - 0.5) * w, vals, width=w, label=labels[i],
           color=PIPELINE_COLOURS[p], alpha=0.9)
ax.set_xticks(x)
ax.set_xticklabels([s.replace(".ply", "") for s in order], rotation=80, fontsize=7)
ax.set_ylabel(f"# trials (out of {len(trials)}) that picked this specimen")
ax.set_title("Per-specimen k-means pick frequency  "
             f"(A uniq={sum(1 for v in freq['A_fixed_reference'].values() if v>0)},  "
             f"B uniq={sum(1 for v in freq['B_consensus'].values() if v>0)})")
ax.legend()
ax.grid(alpha=0.3, axis="y")

plt.suptitle(f"2-way K-means stability — Fixed reference (A) vs Consensus (B) — K={K}, n_trials={len(trials)}",
             fontsize=13.5, y=1.02)
plt.tight_layout()
out_png = os.path.join(REPORT, "kmeans_stability_2way.png")
plt.savefig(out_png, dpi=140, bbox_inches="tight")
plt.close()

print(f"\nReport in {REPORT}/")
