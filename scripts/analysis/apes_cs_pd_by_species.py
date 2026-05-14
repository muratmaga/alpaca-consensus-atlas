#!/usr/bin/env python3
"""Quick per-species CS / PD consistency check using existing PCD data.

For each species (Gorilla, Pan, Pongo) independently:
  - Restrict to its own references AND its own specimens
  - Recompute centroid sizes and pairwise Procrustes distances per reference
  - Report per-specimen CS CV, per-pair PD CV, and cross-reference correlations

The motivation: the all-81 analysis mixes species, sex, and very large size
differences, so PD vectors look noisy across reference choices (r down to ~0.5).
This script asks: within a single species (no class imbalance, no cross-species
size confound), how consistent is the pipeline?

Usage:
    EXP_ROOT=/home2/.../Models/gpa_results python3 apes_cs_pd_by_species.py
"""
import os, json, glob
from itertools import combinations
import numpy as np
import csv

EXP_ROOT    = os.environ.get(
    "EXP_ROOT",
    "/home2/maga/box/PI_Maga/SI_great_ape/Models/gpa_results"
)
SPECIES_CSV = os.environ.get(
    "SPECIES_CSV",
    "/home2/maga/box/PI_Maga/SI_great_ape/Models/species_map.csv"
)

# fname (e.g. USNM013965.ply) → species
fname_to_sp = {row["filename"]: row["species"]
               for row in csv.DictReader(open(SPECIES_CSV))}

# exp_NNN → reference filename, species
exp_fname, exp_sp = {}, {}
for ref_txt in glob.glob(os.path.join(EXP_ROOT, "exp_*/reference.txt")):
    exp = os.path.basename(os.path.dirname(ref_txt))
    fn  = open(ref_txt).read().strip()
    exp_fname[exp] = fn
    exp_sp[exp]    = fname_to_sp.get(fn, "unknown")


def load_pcd(ref):
    """Returns (configs, specimen_fnames) where configs is (n,p,3)."""
    files = sorted(glob.glob(os.path.join(EXP_ROOT, ref, "pcd", "*.mrk.json")))
    cfgs, fns = [], []
    for f in files:
        d = json.load(open(f))
        cfgs.append([cp["position"] for cp in d["markups"][0]["controlPoints"]])
        # filename stem matches species_map keys (with .ply extension)
        fns.append(os.path.basename(f).replace(".mrk.json", ".ply"))
    return np.array(cfgs, dtype=np.float64), fns


def gpa(X, max_iter=200, tol=1e-10):
    X = X.copy()
    X -= X.mean(axis=1, keepdims=True)
    cs = np.sqrt((X**2).sum(axis=(1,2), keepdims=True))
    cs[cs == 0] = 1.0
    X /= cs
    mu = X.mean(axis=0); n = np.sqrt((mu**2).sum())
    if n > 0: mu /= n
    for _ in range(max_iter):
        mp = mu.copy()
        for i in range(len(X)):
            H = X[i].T @ mu
            U, _, Vt = np.linalg.svd(H)
            d = np.linalg.det(Vt.T @ U.T)
            R = Vt.T @ np.diag([1., 1., d]) @ U.T
            X[i] = X[i] @ R.T
        mu = X.mean(axis=0); n = np.sqrt((mu**2).sum())
        if n > 0: mu /= n
        if np.sqrt(((mu - mp)**2).sum()) < tol:
            break
    return X


def pairwise_pd(aligned):
    F = aligned.reshape(aligned.shape[0], -1)
    out = []
    for i, j in combinations(range(F.shape[0]), 2):
        out.append(np.sqrt(((F[i]-F[j])**2).sum()))
    return np.array(out)


def cv(arr):
    m = arr.mean()
    return arr.std() / m * 100 if m > 0 else float("nan")


def analyse_species(target_sp):
    refs_sp = sorted([e for e, s in exp_sp.items() if s == target_sp])
    if not refs_sp:
        print(f"[{target_sp}] no refs"); return

    # Use one ref's PCD listing to determine specimen → species filter; keep only same-species specimens
    _, all_fns = load_pcd(refs_sp[0])
    keep_mask = np.array([fname_to_sp.get(f) == target_sp for f in all_fns])
    keep_fns  = [f for f, k in zip(all_fns, keep_mask) if k]
    n_spec    = len(keep_fns)
    n_refs    = len(refs_sp)
    n_pairs   = n_spec * (n_spec - 1) // 2
    print(f"\n=== {target_sp}  ({n_refs} refs, {n_spec} specimens, {n_pairs} pairs) ===")

    cs_mat  = np.zeros((n_refs, n_spec))
    pd_mat  = np.zeros((n_refs, n_pairs))

    for ri, ref in enumerate(refs_sp):
        cfgs, fns = load_pcd(ref)
        idx = [i for i, f in enumerate(fns) if fname_to_sp.get(f) == target_sp]
        sub = cfgs[idx]
        if sub.shape[0] != n_spec:
            print(f"  WARN ref {ref}: specimen count {sub.shape[0]} != {n_spec} — skipping")
            continue
        # Raw CS (pre-GPA, scaled by landmark count to be comparable across refs of different
        # template sizes: divide by sqrt(n_landmarks) so CS magnitude is independent of p)
        p = sub.shape[1]
        cs_mat[ri] = np.sqrt(((sub - sub.mean(axis=1, keepdims=True))**2).sum(axis=(1,2)) / p)
        # PD after GPA — each configuration normalised to unit Frobenius norm, so PD ∈ [0,2]
        # regardless of landmark count.
        aligned = gpa(sub)
        pd_mat[ri] = pairwise_pd(aligned)

    # Per-specimen CV of CS across refs
    spec_cv = np.array([cv(cs_mat[:, i]) for i in range(n_spec)])
    # Per-pair CV of PD across refs
    pair_cv = np.array([cv(pd_mat[:, j]) for j in range(n_pairs)])

    # Cross-ref correlations
    cs_corr = np.corrcoef(cs_mat)
    pd_corr = np.corrcoef(pd_mat)
    off_cs  = cs_corr[np.triu_indices(n_refs, 1)]
    off_pd  = pd_corr[np.triu_indices(n_refs, 1)]

    print(f"  CS  — per-specimen CV across refs:  "
          f"min={spec_cv.min():.3f}%  med={np.median(spec_cv):.3f}%  "
          f"mean={spec_cv.mean():.3f}%  max={spec_cv.max():.3f}%")
    print(f"  PD  — per-pair CV across refs:      "
          f"min={pair_cv.min():.2f}%  med={np.median(pair_cv):.2f}%  "
          f"mean={pair_cv.mean():.2f}%  max={pair_cv.max():.2f}%")
    print(f"  Cross-ref CS correlation:           "
          f"min={off_cs.min():.4f}  med={np.median(off_cs):.4f}  "
          f"mean={off_cs.mean():.4f}  max={off_cs.max():.4f}")
    print(f"  Cross-ref PD correlation:           "
          f"min={off_pd.min():.4f}  med={np.median(off_pd):.4f}  "
          f"mean={off_pd.mean():.4f}  max={off_pd.max():.4f}")


print("Per-species CS / PD consistency (within-species refs and specimens)")
print("Source:", EXP_ROOT)
for sp in ("Gorilla", "Pan_troglodytes", "Pongo_pygmaeus"):
    analyse_species(sp)
