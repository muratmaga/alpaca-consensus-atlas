#!/usr/bin/env python3
"""K-means stability test for the consensus-vs-fixed-reference comparison.

Question:  If the consensus pipeline gives more reference-invariant
morphospaces (as C2 shows), then the downstream k-means template-selection
step should pick the same specimens more consistently across different
bootstrap-reference choices when run on consensus-derived PCDs (Pipeline B)
than when run on raw-reference-derived PCDs (Pipeline A).

Design:
  - Pick N_TRIAL = 20 mouse strains at random (seed = 42); these are the
    bootstrap-reference choices we will compare across.
  - For each chosen reference i:
      • Pipeline B (consensus): take the 62 PCDs from
            mouse-consensus-pipeline/exp_<i>/pcd/                  (consensus_atlas
                                                               as matchingPCD
                                                               template)
      • Pipeline A (raw/fixed-ref): take the 62 PCDs from
            mouse-consensus-pipeline/exp_<i>/pcd_raw/              (symlink to
                                                               mouse-fixed-reference/
                                                               exp_<i>/pcd/, i.e.
                                                               reference_smoothed.ply
                                                               as template)
      • Under each pipeline:
            – Generalised Procrustes alignment of the 62 PCDs
            – PCA on the GPA-aligned vectorised configurations (keep all
              N-1 = 61 PCs; matches ALPACA Templates module behaviour)
            – K-means on those PC scores (scipy.cluster.vq.kmeans,
              thresh=0, iter=100; np.random.seed(1000) before each call,
              same seed across all 40 runs)
            – Pick K = 5 specimens nearest each cluster centroid
  - Output per trial: pipeline B → 5-tuple of specimen filenames,
                     pipeline A → 5-tuple of specimen filenames.

  Two consistency measures over the 20 trials per pipeline:
    1. Jaccard similarity for all 190 pairs of trials  → paired Wilcoxon
       comparing B-Jaccards vs A-Jaccards (per trial-pair).
    2. Per-specimen pick frequency (how many of the 20 trials selected
       each of the 62 specimens) → entropy of the frequency distribution,
       and a side-by-side bar chart.

Outputs to <EXP_ROOT>/report_kmeans_stability/:
  manifest.json                 — the 20 chosen references + seed/K
  kmeans_picks.csv              — per (trial, pipeline) 5-tuple of picks
  pick_frequency.csv            — per (pipeline, specimen) count of selections
  jaccard_pairs.csv             — per (trial_i, trial_j, pipeline) Jaccard
  kmeans_stability_stats.txt    — Wilcoxon + entropy summary
  kmeans_stability.png          — Jaccard boxplots + pick-frequency bars
"""
import os, json, glob, csv
from itertools import combinations
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.vq import kmeans, vq
from scipy.stats import wilcoxon

EXP_ROOT       = os.environ.get(
    "EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline",
)

N_TRIALS       = int(os.environ.get("N_TRIALS", "20"))
K              = int(os.environ.get("K_TEMPLATES", "5"))
KMEANS_ITER    = 100
KMEANS_SEED    = 1000   # numpy random seed before each scipy.cluster.vq.kmeans
TRIAL_SEED     = 42     # seed for picking which N references to sample
# Output dir tagged with N_TRIALS and K so 20-sample and 62-sample runs coexist
REPORT         = os.path.join(EXP_ROOT, f"report_kmeans_stability_n{N_TRIALS}_k{K}")
os.makedirs(REPORT, exist_ok=True)


# ── PCD I/O ─────────────────────────────────────────────────────────────────
def load_pcd_set(pcd_dir):
    files = sorted(glob.glob(os.path.join(pcd_dir, "*.mrk.json")))
    blocks, fns = [], []
    for f in files:
        d = json.load(open(f))
        blocks.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
        fns.append(os.path.basename(f).replace(".mrk.json", ".ply"))
    return np.array(blocks, dtype=np.float64), fns


# ── GPA (full Procrustes — same as apes_compare_consensus_vs_raw.py) ─────────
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
    """Mirror the Templates-module pipeline: vectorise configs (N, P*3),
    centre across specimens, SVD, return N-1 PC scores."""
    N = aligned.shape[0]
    F = aligned.reshape(N, -1)              # (N, P*3)
    F = F - F.mean(axis=0, keepdims=True)   # specimen-centre
    U, S, Vt = np.linalg.svd(F, full_matrices=False)
    scores = U * S                          # (N, min(N, P*3))
    return scores[:, :N - 1]                # drop the trivial last component


def kmeans_pick(scores, K, fns):
    """Replicate Templates.templatesSelection: scipy kmeans, no convergence
    threshold, fixed iter count, pick specimen with min distance per cluster."""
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


# ── Trial selection ─────────────────────────────────────────────────────────
all_exps = sorted(d for d in os.listdir(EXP_ROOT) if d.startswith("exp_"))
rng = np.random.default_rng(TRIAL_SEED)
chosen_idx = sorted(rng.choice(len(all_exps), N_TRIALS, replace=False).tolist())
trials = [all_exps[i] for i in chosen_idx]
print(f"Chosen {N_TRIALS} trials (seed={TRIAL_SEED}): {trials}")


# ── Run k-means for each (trial, pipeline) ──────────────────────────────────
picks_B, picks_A = {}, {}
for trial in trials:
    exp_dir = os.path.join(EXP_ROOT, trial)
    pcd_B, fns_B = load_pcd_set(os.path.join(exp_dir, "pcd"))
    pcd_A, fns_A = load_pcd_set(os.path.join(exp_dir, "pcd_raw"))
    if fns_A != fns_B:
        print(f"WARN {trial}: specimen set differs between pipelines — skipping")
        continue
    scores_B = pca_scores(gpa(pcd_B))
    scores_A = pca_scores(gpa(pcd_A))
    picks_B[trial] = kmeans_pick(scores_B, K, fns_B)
    picks_A[trial] = kmeans_pick(scores_A, K, fns_A)

assert len(picks_B) == len(picks_A) == N_TRIALS, "some trials skipped"
trials = sorted(picks_B.keys())


# ── Manifest ────────────────────────────────────────────────────────────────
manifest = {
    "trial_seed": TRIAL_SEED,
    "kmeans_seed": KMEANS_SEED,
    "kmeans_iter": KMEANS_ITER,
    "K": K,
    "n_trials": N_TRIALS,
    "exp_root": EXP_ROOT,
    "trials": trials,
}
with open(os.path.join(REPORT, "manifest.json"), "w") as f:
    json.dump(manifest, f, indent=2)


# ── Save picks table ────────────────────────────────────────────────────────
with open(os.path.join(REPORT, "kmeans_picks.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["trial", "pipeline", "pick1", "pick2", "pick3", "pick4", "pick5"])
    for t in trials:
        for tag, picks in (("consensus_B", picks_B[t]), ("raw_A", picks_A[t])):
            w.writerow([t, tag] + list(picks) + [""] * (K - len(picks)))


# ── Pairwise Jaccard ────────────────────────────────────────────────────────
def jaccard(a, b):
    sa, sb = set(a), set(b)
    if not sa and not sb:
        return 1.0
    return len(sa & sb) / len(sa | sb)


jacc_B, jacc_A, pair_labels = [], [], []
for ti, tj in combinations(trials, 2):
    jb = jaccard(picks_B[ti], picks_B[tj])
    ja = jaccard(picks_A[ti], picks_A[tj])
    jacc_B.append(jb); jacc_A.append(ja); pair_labels.append((ti, tj))
jacc_B = np.array(jacc_B); jacc_A = np.array(jacc_A)

with open(os.path.join(REPORT, "jaccard_pairs.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["trial_i", "trial_j", "jaccard_consensus_B", "jaccard_raw_A", "delta_B_minus_A"])
    for (ti, tj), jb, ja in zip(pair_labels, jacc_B, jacc_A):
        w.writerow([ti, tj, f"{jb:.4f}", f"{ja:.4f}", f"{jb - ja:+.4f}"])


# ── Per-specimen pick frequency ─────────────────────────────────────────────
all_specs = sorted({s for picks in list(picks_B.values()) + list(picks_A.values()) for s in picks})
# (use the union of every picked specimen across trials; the 62 strain population
#  is the right denominator for fraction-picked but the union is enough for the plot.)
freq_B = {s: 0 for s in all_specs}
freq_A = {s: 0 for s in all_specs}
for t in trials:
    for s in picks_B[t]: freq_B[s] += 1
    for s in picks_A[t]: freq_A[s] += 1

with open(os.path.join(REPORT, "pick_frequency.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["specimen", "freq_consensus_B", "freq_raw_A"])
    for s in sorted(all_specs, key=lambda x: (-freq_B[x] - freq_A[x], x)):
        w.writerow([s, freq_B[s], freq_A[s]])


# ── Entropy of pick distribution ────────────────────────────────────────────
# Higher entropy = more spread out = less consistent across trials.
def entropy(counts):
    c = np.asarray(list(counts), dtype=np.float64)
    c = c[c > 0]
    p = c / c.sum()
    return float(-(p * np.log2(p)).sum())


# Compare entropies of the two pick distributions (over 62 strains).
# Use the full 62-strain support so unselected specimens contribute zeros
# (they don't change the entropy itself but make N_unique comparable).
# However entropy is computed only over positive-frequency bins by convention.
H_B = entropy(freq_B.values())
H_A = entropy(freq_A.values())
n_unique_B = sum(1 for c in freq_B.values() if c > 0)
n_unique_A = sum(1 for c in freq_A.values() if c > 0)


# ── Wilcoxon on paired Jaccards ─────────────────────────────────────────────
stat_g, p_greater = wilcoxon(jacc_B, jacc_A, alternative="greater")
stat_l, p_less    = wilcoxon(jacc_B, jacc_A, alternative="less")
stat_t, p_two     = wilcoxon(jacc_B, jacc_A, alternative="two-sided")
n_B_gt_A = int((jacc_B > jacc_A).sum())
n_tied   = int((jacc_B == jacc_A).sum())


lines = []
def log(s=""):
    print(s); lines.append(s)

log("K-means stability test — Pipeline B (consensus) vs Pipeline A (raw)")
log("=" * 70)
log(f"K (templates per run)        : {K}")
log(f"n trial bootstrap-references : {N_TRIALS}  (seed {TRIAL_SEED})")
log(f"k-means seed (every call)    : {KMEANS_SEED}")
log(f"k-means iter (scipy)         : {KMEANS_ITER}")
log("")
log(f"Jaccard similarity across the {len(jacc_B)} trial pairs:")
log(f"  median  J(consensus_B): {np.median(jacc_B):.4f}   mean: {np.mean(jacc_B):.4f}")
log(f"  median  J(raw_A)      : {np.median(jacc_A):.4f}   mean: {np.mean(jacc_A):.4f}")
log(f"  trial-pairs with J_B > J_A: {n_B_gt_A} / {len(jacc_B)}  (ties: {n_tied})")
log(f"  paired Wilcoxon (alt='greater' — consensus more consistent):")
log(f"      W = {stat_g:.0f}   p = {p_greater:.3g}")
log(f"  paired Wilcoxon (two-sided):    W = {stat_t:.0f}   p = {p_two:.3g}")
log("")
log(f"Per-specimen pick frequency (out of {N_TRIALS} trials):")
log(f"  Pipeline B (consensus): {n_unique_B} unique specimens ever picked   "
    f"entropy = {H_B:.3f} bits")
log(f"  Pipeline A (raw)      : {n_unique_A} unique specimens ever picked   "
    f"entropy = {H_A:.3f} bits")
log(f"  Lower entropy / fewer unique = more consistent.")
log("")
log("Interpretation:")
log("  If consensus morphospaces are more reference-invariant (C2),")
log("  the same k-means+PCA pipeline run on consensus PCDs should converge")
log("  on more similar pick sets across reference choices — i.e. higher")
log("  Jaccard, fewer unique specimens ever selected, lower pick entropy.")

with open(os.path.join(REPORT, "kmeans_stability_stats.txt"), "w") as f:
    f.write("\n".join(lines) + "\n")


# ── Figure: Jaccard boxplot + pick frequency bars ──────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(14, 5.4))

# Left: paired Jaccards
ax = axes[0]
bp = ax.boxplot([jacc_A, jacc_B], tick_labels=["raw / fixed (A)", "consensus (B)"],
                patch_artist=True, showfliers=True)
bp["boxes"][0].set_facecolor("#FFCDD2")
bp["boxes"][1].set_facecolor("#BBDEFB")
ax.scatter(np.full_like(jacc_A, 1) + np.random.uniform(-0.06, 0.06, size=len(jacc_A)),
           jacc_A, s=8, alpha=0.4, color="k", zorder=3)
ax.scatter(np.full_like(jacc_B, 2) + np.random.uniform(-0.06, 0.06, size=len(jacc_B)),
           jacc_B, s=8, alpha=0.4, color="k", zorder=3)
ax.set_ylim(-0.05, 1.05)
ax.set_ylabel(f"Jaccard similarity of k-means picks (K={K})")
ax.set_title(f"Pairwise Jaccard across {N_TRIALS} reference choices\n(higher = more consistent picks)")
ax.grid(alpha=0.3, axis="y")

# Right: pick frequency bars (sorted by total freq, then by name)
ax = axes[1]
order = sorted(all_specs, key=lambda s: (-(freq_B[s] + freq_A[s]), s))
fB = [freq_B[s] for s in order]
fA = [freq_A[s] for s in order]
x = np.arange(len(order))
ax.bar(x - 0.2, fB, width=0.4, label="consensus (B)", color="#5e8db4")
ax.bar(x + 0.2, fA, width=0.4, label="raw / fixed (A)", color="#c47474")
ax.set_xticks(x)
ax.set_xticklabels([s.replace(".ply", "") for s in order],
                   rotation=80, fontsize=7)
ax.set_ylabel(f"# trials (out of {N_TRIALS}) that picked this specimen")
ax.set_title(f"Per-specimen k-means pick frequency  (B unique={n_unique_B},  A unique={n_unique_A})")
ax.legend()
ax.grid(alpha=0.3, axis="y")

plt.tight_layout()
plt.savefig(os.path.join(REPORT, "kmeans_stability.png"), dpi=140, bbox_inches="tight")
plt.close()

print(f"\nReport in {REPORT}/")
