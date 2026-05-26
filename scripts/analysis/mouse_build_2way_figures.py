#!/usr/bin/env python3
"""Render 2-way (Fixed reference A_fixed_reference vs consensus B) versions of:
  - LOO fit figure (from report_loo_fit_3way/loo_fit_3way.csv)
  - K-means stability sweep figure (from per-K report_kmeans_stability_3way_n62_k*/)

Outputs:
  results/mouse-LOO/report_loo_fit_2way_unsmoothed/loo_fit_2way.png
  results/mouse-consensus-pipeline/report_kmeans_stability_2way_sweep/kmeans_sweep_2way.png
  results/mouse-consensus-pipeline/report_kmeans_stability_2way_sweep/kmeans_sweep_2way_summary.tsv

Pure CSV reads; no HPC compute.
"""
import os, re, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT_NS = "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-consensus-pipeline"
ROOT_LOO = "/home/maga/Desktop/gpa-experiments/Final_Set/results/mouse-LOO"

CB = "#5e8db4"   # consensus B
CA = "#7ab07a"   # A_fixed_reference (raw bootstrap PLY)


# ── LOO 2-way figure ───────────────────────────────────────────────────────
def build_loo_2way():
    csv_path = os.path.join(ROOT_LOO, "report_loo_fit_3way", "loo_fit_3way.csv")
    rows = list(csv.DictReader(open(csv_path)))
    a_mm = np.array([float(r["rms_A_unsmoothed_mm"]) for r in rows])
    b_mm = np.array([float(r["rms_B_consensus_mm"])  for r in rows])
    n = len(rows)
    out_dir = os.path.join(ROOT_LOO, "report_loo_fit_2way_unsmoothed")
    os.makedirs(out_dir, exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.6))

    # scatter
    ax = axes[0]
    mn, mx = min(a_mm.min(), b_mm.min()), max(a_mm.max(), b_mm.max())
    pad = 0.05 * (mx - mn)
    ax.plot([mn - pad, mx + pad], [mn - pad, mx + pad], "k--", lw=1, alpha=0.6, label="y = x")
    ax.scatter(a_mm, b_mm, s=22, alpha=0.75, color=CB)
    ax.set_xlim(mn - pad, mx + pad); ax.set_ylim(mn - pad, mx + pad); ax.set_aspect("equal")
    ax.set_xlabel("Held-out residual under Fixed reference (mm)")
    ax.set_ylabel("Held-out residual under consensus B (mm)")
    n_below = int((b_mm < a_mm).sum())
    ax.set_title(f"LOO out-of-sample fit ({n} held-out specimens)\n"
                 f"dots below y=x → consensus tighter  ({n_below}/{n})")
    ax.legend(); ax.grid(alpha=0.3)

    # boxplot
    ax = axes[1]
    bp = ax.boxplot([a_mm, b_mm], tick_labels=["Original Templates (A)", "Consensus (B)"],
                    patch_artist=True, showfliers=True)
    bp["boxes"][0].set(facecolor=CA, alpha=0.85)
    bp["boxes"][1].set(facecolor=CB, alpha=0.85)
    rng = np.random.default_rng(0)
    for i, vals in enumerate([a_mm, b_mm]):
        ax.scatter(np.full_like(vals, i + 1) + rng.uniform(-0.1, 0.1, size=len(vals)),
                   vals, s=10, alpha=0.5, color="k", zorder=3)
    ax.set_ylabel("Held-out Procrustes residual (mm)")
    ax.set_title("Distribution across held-out specimens")
    ax.grid(alpha=0.3, axis="y")

    plt.suptitle(f"LOO out-of-sample fit — Fixed reference (A) vs consensus (B) (mouse, n={n})",
                 fontsize=13.5, y=1.02)
    plt.tight_layout()
    out = os.path.join(out_dir, "loo_fit_2way.png")
    plt.savefig(out, dpi=140, bbox_inches="tight"); plt.close()
    print(f"wrote {out}")


# ── K-means sweep 2-way figure ─────────────────────────────────────────────
def parse_2way_stats(path):
    """Parse the mouse_kmeans_stability_2way.py stats file.

    Extracts per-pipeline summary (med_J, mean_J, uniq, entropy) and the
    paired Wilcoxon p (two-sided).
    """
    s = open(path).read()
    block = re.search(r"Per-pipeline summary:.*?(?=\n\nPaired Wilcoxon)", s, re.S).group(0)
    rows = {}
    for line in block.splitlines():
        m = re.match(r"\s+(\S+)\s+([-\d.]+)\s+([-\d.]+)\s+(\d+)/(\d+)\s+([-\d.]+)", line)
        if m:
            p, mJ, meJ, nU, _, H = m.groups()
            rows[p] = {"med_J": float(mJ), "mean_J": float(meJ),
                       "uniq": int(nU), "entropy": float(H)}
    # Wilcoxon two-sided p
    m = re.search(r"Wilcoxon two-sided\s+p\s*=\s*(\S+)", s)
    p_two = float(m.group(1)) if m else float("nan")
    return rows, {"p_two": p_two}


def build_kmeans_sweep_2way():
    K_LIST = [3, 5, 7, 10]
    # A first, B second (convention: Fixed reference = A, Consensus = B)
    PIPS = ["A_fixed_reference", "B_consensus"]
    stats, jaccards, pairs = {}, {}, {}
    for K in K_LIST:
        rep = os.path.join(ROOT_NS, f"report_kmeans_stability_2way_n62_k{K}")
        r, p = parse_2way_stats(os.path.join(rep, "kmeans_stability_2way_stats.txt"))
        stats[K] = r; pairs[K] = p
        # raw Jaccards
        with open(os.path.join(rep, "jaccard_pairs_2way.csv")) as fh:
            reader = csv.DictReader(fh)
            j = {p: [] for p in PIPS}
            for row in reader:
                for p in PIPS:
                    j[p].append(float(row[f"jaccard_{p}"]))
            jaccards[K] = {p: np.array(v) for p, v in j.items()}

    out_dir = os.path.join(ROOT_NS, "report_kmeans_stability_2way_sweep")
    os.makedirs(out_dir, exist_ok=True)

    def get_pair(K):
        return pairs[K]

    # TSV summary
    tsv = os.path.join(out_dir, "kmeans_sweep_2way_summary.tsv")
    with open(tsv, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["K", "pipeline", "med_J", "mean_J", "uniq", "entropy"])
        for K in K_LIST:
            for p in PIPS:
                r = stats[K][p]
                w.writerow([K, p, r["med_J"], r["mean_J"], r["uniq"], r["entropy"]])
        w.writerow([])
        w.writerow(["K", "comparison", "p_two (no MC needed — single test per K)"])
        for K in K_LIST:
            t = get_pair(K)
            w.writerow([K, "Fixed reference (A) vs Consensus (B)", t["p_two"]])
    print(f"wrote {tsv}")

    fig, axes = plt.subplots(2, 2, figsize=(15, 10.5))

    # P1: Jaccard boxplots, two side-by-side per K
    ax = axes[0, 0]
    positions, labels, data, colours = [], [], [], []
    for i, K in enumerate(K_LIST):
        for j, p in enumerate(PIPS):
            positions.append(i * 3 + j + 1)
            labels.append(f"K={K}\n{('fixed ref.' if p == 'A_fixed_reference' else 'consensus')}")
            data.append(jaccards[K][p])
            colours.append(CA if p == "A_fixed_reference" else CB)
    bp = ax.boxplot(data, positions=positions, widths=0.7, patch_artist=True,
                    showfliers=True, tick_labels=labels)
    for box, c in zip(bp["boxes"], colours):
        box.set(facecolor=c, alpha=0.85)
    ax.set_ylabel("Pairwise Jaccard of K-means picks")
    ax.set_ylim(-0.05, 1.05)
    ax.set_title("Jaccard distribution per pipeline × K — 62 trials")
    ax.grid(alpha=0.3, axis="y")
    ax.tick_params(axis="x", labelsize=8.5)

    # P2: unique specimens vs K
    ax = axes[0, 1]
    xs = np.array(K_LIST)
    for p in PIPS:
        ys = [stats[K][p]["uniq"] for K in K_LIST]
        ax.plot(xs, ys, "o-", color=CA if p == "A_fixed_reference" else CB, lw=2, markersize=8,
                label=("Fixed reference" if p == "A_fixed_reference" else "consensus"))
        for K, v in zip(xs, ys):
            ax.annotate(str(v), (K, v), textcoords="offset points", xytext=(6, 4), fontsize=9,
                        color=CA if p == "A_fixed_reference" else CB)
    ax.axhline(62, color="grey", linestyle="--", lw=1, label="population N=62")
    ax.set_xlabel("K (templates per trial)")
    ax.set_ylabel("Unique specimens ever picked")
    ax.set_title("Unique-pick concentration\n(fewer = pipeline reuses the same specimens)")
    ax.set_xticks(xs); ax.legend(loc="lower right"); ax.grid(alpha=0.3)

    # P3: entropy vs K
    ax = axes[1, 0]
    for p in PIPS:
        ys = [stats[K][p]["entropy"] for K in K_LIST]
        ax.plot(xs, ys, "o-", color=CA if p == "A_fixed_reference" else CB, lw=2, markersize=8,
                label=("Fixed reference" if p == "A_fixed_reference" else "consensus"))
        for K, v in zip(xs, ys):
            ax.annotate(f"{v:.2f}", (K, v), textcoords="offset points", xytext=(6, 4), fontsize=9,
                        color=CA if p == "A_fixed_reference" else CB)
    ax.set_xlabel("K (templates per trial)"); ax.set_ylabel("Entropy of pick distribution (bits)")
    ax.set_title("Pick-distribution entropy\n(lower = more concentrated)")
    ax.set_xticks(xs); ax.legend(loc="lower right"); ax.grid(alpha=0.3)

    # P4: mean Jaccard vs K with annotated p
    ax = axes[1, 1]
    for p in PIPS:
        ys = [stats[K][p]["mean_J"] for K in K_LIST]
        ax.plot(xs, ys, "o-", color=CA if p == "A_fixed_reference" else CB, lw=2, markersize=8,
                label=("Fixed reference" if p == "A_fixed_reference" else "consensus"))
    ymin, ymax = ax.get_ylim()
    ax.set_ylim(ymin - 0.10, ymax)
    def fmt_p(p): return f"{p:.2f}" if p >= 0.01 else f"{p:.0e}"
    for K in K_LIST:
        p_two = get_pair(K)["p_two"]
        ax.annotate(f"B vs A:\np={fmt_p(p_two)}", (K, ymin - 0.02), ha="center", va="top",
                    fontsize=8, color="navy",
                    bbox=dict(boxstyle="round,pad=0.25", facecolor="lightyellow", alpha=0.85))
    ax.set_xlabel("K (templates per trial)"); ax.set_ylabel("Mean pairwise Jaccard")
    ax.set_title("Mean Jaccard per pipeline (two-sided Wilcoxon p annotated)")
    ax.set_xticks(xs); ax.legend(loc="upper left"); ax.grid(alpha=0.3)

    plt.suptitle("K-means pick-set stability — Fixed reference (A) vs consensus (B) — K sweep",
                 fontsize=13.5, y=1.00)
    plt.tight_layout()
    out = os.path.join(out_dir, "kmeans_sweep_2way.png")
    plt.savefig(out, dpi=150, bbox_inches="tight"); plt.close()
    print(f"wrote {out}")


if __name__ == "__main__":
    # build_loo_2way was for the cyclic-next LOO design (mouse-LOO/) which has
    # been superseded by the full round-robin LOO (mouse-LOO-RR/). The
    # underlying data tree was removed; skipping that figure.
    build_kmeans_sweep_2way()
