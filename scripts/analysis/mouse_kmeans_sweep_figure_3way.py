#!/usr/bin/env python3
"""Combined K-sweep figure for the 3-way mouse k-means stability experiment.

Reads per-K outputs from mouse_kmeans_stability_3way.py
(report_kmeans_stability_3way_n<N>_k<K>/) and produces a single multi-panel
overview + a sweep summary TSV.

Outputs:
  <EXP_ROOT>/report_kmeans_stability_3way_sweep/kmeans_sweep_3way.png
  <EXP_ROOT>/report_kmeans_stability_3way_sweep/kmeans_sweep_3way_summary.tsv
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

PIPELINES = ["A_unsmoothed", "A_smoothed", "B_consensus"]
COLOURS = {
    "B_consensus":   "#5e8db4",
    "A_smoothed":    "#c47474",
    "A_unsmoothed":  "#7ab07a",
}

OUT_DIR = os.path.join(EXP_ROOT, "report_kmeans_stability_3way_sweep")
os.makedirs(OUT_DIR, exist_ok=True)


def parse_stats(path):
    s = open(path).read()
    block = re.search(r"Per-pipeline summary:.*?(?=\n\nPairwise)", s, re.S).group(0)
    rows = {}
    for line in block.splitlines():
        m = re.match(r"\s+(\S+)\s+([-\d.]+)\s+([-\d.]+)\s+(\d+)/(\d+)\s+([-\d.]+)", line)
        if m:
            p, mJ, meJ, nU, nAll, H = m.groups()
            rows[p] = {
                "med_J": float(mJ),
                "mean_J": float(meJ),
                "uniq": int(nU),
                "n_specs_picked_total": int(nAll),
                "entropy": float(H),
            }
    tests = {}
    for tm in re.finditer(
        r"(\S+)\s+vs\s+(\S+)\s+med\s+[\d.]+\s+vs\s+[\d.]+\s+mean\s+([\d.]+)\s+vs\s+([\d.]+).*?two-sided\s+p\s*=\s*(\S+)\s+\(Bonferroni × 3 = (\S+)\)",
        s, re.S
    ):
        p1, p2, m1, m2, p_two, p_bonf = tm.groups()
        tests[(p1, p2)] = {
            "mean_diff": float(m1) - float(m2),
            "p_two": float(p_two),
            "p_bonf": float(p_bonf),
        }
    return rows, tests


def load_jaccards(path):
    j = {p: [] for p in PIPELINES}
    with open(path) as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            for p in PIPELINES:
                j[p].append(float(row[f"jaccard_{p}"]))
    return {p: np.array(v) for p, v in j.items()}


# ── Gather ────────────────────────────────────────────────────────────────
stats, tests, jaccards = {}, {}, {}
for K in K_VALUES:
    rep = os.path.join(EXP_ROOT, f"report_kmeans_stability_3way_n{N_TRIALS}_k{K}")
    if not os.path.isdir(rep):
        print(f"warning: missing {rep} — skipping K={K}")
        continue
    s, t = parse_stats(os.path.join(rep, "kmeans_stability_3way_stats.txt"))
    stats[K] = s
    tests[K] = t
    jaccards[K] = load_jaccards(os.path.join(rep, "jaccard_pairs_3way.csv"))

K_list = sorted(stats.keys())
print(f"Loaded K values: {K_list}")


# ── TSV summary ───────────────────────────────────────────────────────────
tsv = os.path.join(OUT_DIR, "kmeans_sweep_3way_summary.tsv")
with open(tsv, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["K", "pipeline", "med_J", "mean_J", "uniq", "entropy"])
    for K in K_list:
        for p in PIPELINES:
            r = stats[K][p]
            w.writerow([K, p, r["med_J"], r["mean_J"], r["uniq"], r["entropy"]])
    w.writerow([])
    w.writerow(["K", "p1", "p2", "mean_diff", "p_two", "p_bonferroni"])
    for K in K_list:
        for (p1, p2), t in tests[K].items():
            w.writerow([K, p1, p2, t["mean_diff"], t["p_two"], t["p_bonf"]])
print(f"wrote {tsv}")


# ── Figure 2x2 ────────────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 2, figsize=(15, 10.5))

# Panel 1: Jaccard boxplots, three side-by-side per K
ax = axes[0, 0]
positions, labels, data, colours = [], [], [], []
group_w = 4
for i, K in enumerate(K_list):
    for j, p in enumerate(PIPELINES):
        positions.append(i * group_w + j + 1)
        labels.append(f"K={K}\n{p.split('_')[0]}\n{p.split('_')[1] if '_' in p else ''}")
        data.append(jaccards[K][p])
        colours.append(COLOURS[p])
bp = ax.boxplot(data, positions=positions, widths=0.7, patch_artist=True,
                showfliers=True, tick_labels=labels)
for box, c in zip(bp["boxes"], colours):
    box.set(facecolor=c, alpha=0.85)
ax.set_ylabel("Pairwise Jaccard of K-means picks")
ax.set_ylim(-0.05, 1.05)
ax.set_title(f"Jaccard distribution per pipeline × K — {N_TRIALS} trials")
ax.grid(alpha=0.3, axis="y")
ax.tick_params(axis="x", labelsize=7.5)

# Panel 2: unique specimens picked vs K
ax = axes[0, 1]
xs = np.array(K_list)
for p in PIPELINES:
    ys = [stats[K][p]["uniq"] for K in K_list]
    ax.plot(xs, ys, "o-", color=COLOURS[p], lw=2, markersize=8, label=p)
    for K, v in zip(xs, ys):
        ax.annotate(str(v), (K, v), textcoords="offset points", xytext=(6, 4), fontsize=8.5, color=COLOURS[p])
ax.axhline(62, color="grey", linestyle="--", lw=1, label="population N=62")
ax.set_xlabel("K (templates per trial)")
ax.set_ylabel("Unique specimens ever picked")
ax.set_title("Unique-pick concentration\n(fewer = pipeline reuses the same specimens)")
ax.set_xticks(xs)
ax.legend(loc="lower right")
ax.grid(alpha=0.3)

# Panel 3: entropy vs K
ax = axes[1, 0]
for p in PIPELINES:
    ys = [stats[K][p]["entropy"] for K in K_list]
    ax.plot(xs, ys, "o-", color=COLOURS[p], lw=2, markersize=8, label=p)
    for K, v in zip(xs, ys):
        ax.annotate(f"{v:.2f}", (K, v), textcoords="offset points", xytext=(6, 4), fontsize=8.5, color=COLOURS[p])
ax.set_xlabel("K (templates per trial)")
ax.set_ylabel("Entropy of pick-frequency distribution (bits)")
ax.set_title("Pick-distribution entropy\n(lower = more concentrated)")
ax.set_xticks(xs)
ax.legend(loc="lower right")
ax.grid(alpha=0.3)

# Panel 4: mean Jaccard vs K with pairwise Bonferroni p-values annotated
ax = axes[1, 1]
for p in PIPELINES:
    ys = [stats[K][p]["mean_J"] for K in K_list]
    ax.plot(xs, ys, "o-", color=COLOURS[p], lw=2, markersize=8, label=p)
    for K, v in zip(xs, ys):
        ax.annotate(f"{v:.3f}", (K, v), textcoords="offset points", xytext=(6, 4 if p == "B_consensus" else -12),
                    fontsize=8, color=COLOURS[p])
ax.set_xlabel("K (templates per trial)")
ax.set_ylabel("Mean pairwise Jaccard")
ax.set_title("Mean Jaccard per pipeline\n(annotations below show key pairwise tests)")
ax.set_xticks(xs)
ax.legend(loc="upper left")
ax.grid(alpha=0.3)

# Bonferroni p-values annotated as a small text block below the line
xtick_pos = list(xs)
ymin, ymax = ax.get_ylim()
ax.set_ylim(ymin - 0.10, ymax)
y_base = ymin - 0.025
def fmt_p(p):
    if p >= 0.01:
        return f"{p:.2f}"
    return f"{p:.0e}"
for i, K in enumerate(K_list):
    t_bvas = tests[K].get(("B_consensus", "A_smoothed"))
    t_bvau = tests[K].get(("B_consensus", "A_unsmoothed"))
    if t_bvas and t_bvau:
        ax.annotate(
            f"B vs A_sm: p={fmt_p(t_bvas['p_bonf'])}\nB vs A_unsm: p={fmt_p(t_bvau['p_bonf'])}",
            (K, y_base),
            ha="center", va="top", fontsize=7.5, color="navy",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="lightyellow", alpha=0.85),
        )

plt.suptitle(
    "Three-way K-means template-selection stability "
    "(B_consensus vs A_smoothed vs A_unsmoothed) — K sweep",
    fontsize=13.5, y=1.00,
)
plt.tight_layout()
out_png = os.path.join(OUT_DIR, "kmeans_sweep_3way.png")
plt.savefig(out_png, dpi=150, bbox_inches="tight")
plt.close()
print(f"wrote {out_png}")
