#!/usr/bin/env python3
"""Combined K-sweep figure for the mouse k-means stability experiment.

Reads per-K outputs already produced by mouse_kmeans_stability.py
(report_kmeans_stability_n<N>_k<K>/) and produces a single multi-panel
overview figure plus a tab-separated sweep summary table.

Outputs:
  <EXP_ROOT>/report_kmeans_stability_sweep/kmeans_sweep.png
  <EXP_ROOT>/report_kmeans_stability_sweep/kmeans_sweep_summary.tsv
"""
import os, re, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

EXP_ROOT = os.environ.get(
    "EXP_ROOT",
    "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline",
)
N_TRIALS = int(os.environ.get("N_TRIALS", "62"))
K_VALUES = [int(x) for x in os.environ.get("K_VALUES", "3,5,7,10").split(",")]

OUT_DIR = os.path.join(EXP_ROOT, "report_kmeans_stability_sweep")
os.makedirs(OUT_DIR, exist_ok=True)


def parse_stats(path):
    s = open(path).read()
    g = lambda p: re.search(p, s, re.S).group(1)
    return {
        "med_b":  float(g(r"median\s+J\(consensus_B\):\s+([\d.]+)")),
        "med_a":  float(g(r"median\s+J\(raw_A\)\s+:\s+([\d.]+)")),
        "mean_b": float(g(r"J\(consensus_B\):.*?mean:\s+([\d.]+)")),
        "mean_a": float(g(r"J\(raw_A\)\s+:.*?mean:\s+([\d.]+)")),
        "n_pairs": int(g(r"across the (\d+) trial pairs")),
        "uniq_b": int(g(r"Pipeline B \(consensus\):\s+(\d+) unique")),
        "uniq_a": int(g(r"Pipeline A \(raw\)\s+:\s+(\d+) unique")),
        "h_b":    float(g(r"Pipeline B \(consensus\):.*?entropy\s+=\s+([\d.]+)")),
        "h_a":    float(g(r"Pipeline A \(raw\)\s+:.*?entropy\s+=\s+([\d.]+)")),
        "p_greater": float(g(r"alt='greater'.*?p\s+=\s+(\S+)")),
    }


def load_jaccards(path):
    j_b, j_a = [], []
    with open(path) as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            j_b.append(float(row["jaccard_consensus_B"]))
            j_a.append(float(row["jaccard_raw_A"]))
    return np.array(j_b), np.array(j_a)


# ── Gather ───────────────────────────────────────────────────────────────────
stats = {}
jaccards = {}
for K in K_VALUES:
    rep = os.path.join(EXP_ROOT, f"report_kmeans_stability_n{N_TRIALS}_k{K}")
    if not os.path.isdir(rep):
        print(f"warning: missing {rep} — skipping K={K}")
        continue
    stats[K] = parse_stats(os.path.join(rep, "kmeans_stability_stats.txt"))
    jaccards[K] = load_jaccards(os.path.join(rep, "jaccard_pairs.csv"))

K_list = sorted(stats.keys())
print(f"Loaded K values: {K_list}")


# ── TSV summary table ────────────────────────────────────────────────────────
tsv_path = os.path.join(OUT_DIR, "kmeans_sweep_summary.tsv")
with open(tsv_path, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["K", "n_pairs", "med_J_B", "med_J_A", "mean_J_B", "mean_J_A",
                "uniq_B", "uniq_A", "entropy_B", "entropy_A", "p_B_greater_A"])
    for K in K_list:
        s = stats[K]
        w.writerow([K, s["n_pairs"], s["med_b"], s["med_a"], s["mean_b"], s["mean_a"],
                    s["uniq_b"], s["uniq_a"], s["h_b"], s["h_a"], s["p_greater"]])
print(f"wrote {tsv_path}")


# ── Figure: 2x2 layout ───────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Panel 1: Jaccard boxplots, A vs B side-by-side at each K
ax = axes[0, 0]
positions, labels = [], []
data, colours = [], []
for i, K in enumerate(K_list):
    jb, ja = jaccards[K]
    positions += [i * 3 + 1, i * 3 + 2]
    labels   += [f"K={K}\nA",  f"K={K}\nB"]
    data     += [ja, jb]
    colours  += ["#FFCDD2", "#BBDEFB"]
bp = ax.boxplot(data, positions=positions, widths=0.7, patch_artist=True,
                showfliers=True, tick_labels=labels)
for box, c in zip(bp["boxes"], colours):
    box.set(facecolor=c, alpha=0.85)
# Jitter dots underneath
for i, K in enumerate(K_list):
    jb, ja = jaccards[K]
    ax.scatter(np.full_like(ja, i * 3 + 1) + np.random.uniform(-0.18, 0.18, size=len(ja)),
               ja, s=3, alpha=0.18, color="k", zorder=3)
    ax.scatter(np.full_like(jb, i * 3 + 2) + np.random.uniform(-0.18, 0.18, size=len(jb)),
               jb, s=3, alpha=0.18, color="k", zorder=3)
ax.set_ylabel("Pairwise Jaccard of K-means picks")
ax.set_ylim(-0.05, 1.05)
ax.set_title(f"Pipeline A (red) vs Pipeline B (blue) Jaccard — {N_TRIALS} trials, {stats[K_list[0]]['n_pairs']} pairs each K")
ax.grid(alpha=0.3, axis="y")
ax.tick_params(axis="x", labelsize=9)

# Panel 2: unique specimens picked vs K
ax = axes[0, 1]
xs = np.array(K_list)
uB = [stats[K]["uniq_b"] for K in K_list]
uA = [stats[K]["uniq_a"] for K in K_list]
ax.plot(xs, uA, "o-", color="#c47474", lw=2, markersize=8, label="raw / fixed (A)")
ax.plot(xs, uB, "o-", color="#5e8db4", lw=2, markersize=8, label="consensus (B)")
ax.axhline(62, color="grey", linestyle="--", lw=1, label="population N=62")
for K, vA, vB in zip(xs, uA, uB):
    ax.annotate(str(vA), (K, vA), textcoords="offset points", xytext=(6, 4), fontsize=9, color="#a04040")
    ax.annotate(str(vB), (K, vB), textcoords="offset points", xytext=(6, -10), fontsize=9, color="#3e6d94")
ax.set_xlabel("K (templates per trial)")
ax.set_ylabel("Unique specimens ever picked across 62 trials")
ax.set_title("Unique-pick concentration\n(fewer = pipeline reuses the same specimens consistently)")
ax.set_xticks(xs)
ax.legend(loc="lower right")
ax.grid(alpha=0.3)

# Panel 3: entropy vs K
ax = axes[1, 0]
hB = [stats[K]["h_b"] for K in K_list]
hA = [stats[K]["h_a"] for K in K_list]
ax.plot(xs, hA, "o-", color="#c47474", lw=2, markersize=8, label="raw / fixed (A)")
ax.plot(xs, hB, "o-", color="#5e8db4", lw=2, markersize=8, label="consensus (B)")
for K, vA, vB in zip(xs, hA, hB):
    ax.annotate(f"{vA:.2f}", (K, vA), textcoords="offset points", xytext=(6, 4), fontsize=9, color="#a04040")
    ax.annotate(f"{vB:.2f}", (K, vB), textcoords="offset points", xytext=(6, -10), fontsize=9, color="#3e6d94")
ax.set_xlabel("K (templates per trial)")
ax.set_ylabel("Entropy of pick-frequency distribution (bits)")
ax.set_title("Entropy of pick distribution\n(lower = pipeline concentrates on fewer specimens)")
ax.set_xticks(xs)
ax.legend(loc="lower right")
ax.grid(alpha=0.3)

# Panel 4: mean Jaccard vs K + p-value text
ax = axes[1, 1]
mB = [stats[K]["mean_b"] for K in K_list]
mA = [stats[K]["mean_a"] for K in K_list]
ax.plot(xs, mA, "o-", color="#c47474", lw=2, markersize=8, label="raw / fixed (A)")
ax.plot(xs, mB, "o-", color="#5e8db4", lw=2, markersize=8, label="consensus (B)")
ax.fill_between(xs, mA, mB, where=[b > a for a, b in zip(mA, mB)],
                interpolate=True, alpha=0.15, color="#5e8db4", label="B > A")
for K, vA, vB in zip(xs, mA, mB):
    ax.annotate(f"{vA:.2f}", (K, vA), textcoords="offset points", xytext=(6, -12), fontsize=9, color="#a04040")
    ax.annotate(f"{vB:.2f}", (K, vB), textcoords="offset points", xytext=(6, 4), fontsize=9, color="#3e6d94")
# Annotate p-values above the B line
for K, vB in zip(xs, mB):
    p = stats[K]["p_greater"]
    ax.annotate(f"p={p:.1g}", (K, vB), textcoords="offset points", xytext=(0, 22),
                ha="center", fontsize=8.5, color="navy",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="lightyellow", alpha=0.85))
ax.set_xlabel("K (templates per trial)")
ax.set_ylabel("Mean pairwise Jaccard")
ax.set_title("Mean Jaccard with paired-Wilcoxon p (B > A)\n(higher = more consistent picks)")
ax.set_xticks(xs)
ax.legend(loc="upper left")
ax.grid(alpha=0.3)

plt.suptitle(
    "K-means template-selection stability across 62 reference choices — K sweep",
    fontsize=13.5, y=1.00,
)
plt.tight_layout()
out_png = os.path.join(OUT_DIR, "kmeans_sweep.png")
plt.savefig(out_png, dpi=150, bbox_inches="tight")
plt.close()
print(f"wrote {out_png}")
