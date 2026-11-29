# Final Set — Iterative Consensus Atlas Construction

Self-contained archive of the data, code, and results for the consensus-atlas-vs-fixed-reference comparison on mouse (62 strains) and great-ape (3 species, 81 skulls) skull datasets. See [`Summary_report.md`](Summary_report.md) for the scientific writeup; this README is the authoritative index of what's where.

---

## Top-level layout

```
Final_Set/
├── README.md                       this file (kept current — single source of truth on layout)
├── Summary_report.md               scientific writeup (Problem · Methods · Claims C1, C2, C3, S1)
├── .gitignore                      excludes *.ply, pcd/, pcd_raw/, pcd_unsmoothed/, models_loo/
│
├── models/                         input data
│   ├── apes/
│   │   ├── Models_ds/              81 downsampled apes skull PLYs + apes_references.json
│   │   ├── Models_ds_fem/          (HPC-only) 21-spec FEM subset symlinks
│   │   ├── Models_ds_mix/          (HPC-only) 30-spec MIX subset symlinks
│   │   ├── Hominoidae.csv          NMNH metadata (sex/stage, locality, etc.)
│   │   └── species_map.csv         filename → species (Gorilla / Pan_troglodytes / Pongo_pygmaeus)
│   ├── apes_subsets/               manifests only — PLYs live in models/apes/Models_ds
│   │   ├── fem_references.json     21 specimens, zero-padded 3-digit keys "001"..."021"
│   │   ├── fem_species_map.csv
│   │   ├── mix_references.json     30 specimens, zero-padded 3-digit keys
│   │   └── mix_species_map.csv
│   └── mouse/
│       ├── Models/                 62 mouse strain PLYs
│       ├── strain_map.csv          filename → "Mouse" (single-species column)
│       └── mouse_references.json
│
├── scripts/
│   ├── pipeline/                   launchers + SLURM templates + per-task runner scripts
│   ├── analysis/                   GPA/PCA/Wilcoxon/k-means analysis — figures + summary text
│   ├── subset_generation/          rebuild FEM/MIX subsets from Hominoidae.csv (seed 42)
│   └── slicer_mock/                headless Slicer compatibility shim
│
├── alpaca_source/                  ALPACA module snapshot (SlicerMorph original-space-gpa @ 0bb7481)
│
└── results/                        HPC output trees, mirrored locally via rsync
    ├── apes-full-no-smoothing/     ← apes-redo-no-smoothing on HPC      (81 spec, Cond B + Cond A_smoothed)
    ├── apes-fem-no-smoothing/      ← apes-redo-fem-no-smoothing on HPC  (21 spec, Cond B only)
    ├── apes-mix-no-smoothing/      ← apes-redo-mix-no-smoothing on HPC  (30 spec, Cond B only)
    ├── mouse-consensus-pipeline/         ← mouse-consensus-pipeline on HPC     (62 strains, Cond B / A_smoothed / A_unsmoothed)
    ├── mouse-fixed-reference/      ← mouse-fixed-reference on HPC       (62 strains, Cond A_smoothed baseline tree)
    └── mouse-LOO/                  ← mouse-LOO on HPC                   (62 leave-one-out consensus builds)
```

Total tracked-in-git size: **~245 MB** (excludes ignored PLY + PCD trees; full local tree is much larger).

---

## What's inside each `results/<run>/` tree

```
results/<run>/
├── exp_NNN/                                one entry per reference choice (62 for mouse, 21–81 for apes)
│   ├── reference.txt                       basename of bootstrap reference specimen
│   ├── heldout.txt                         (mouse-LOO only) basename of held-out specimen
│   ├── gpa_atlas.log                       per-task atlas-build log
│   ├── run_gpa_atlas.py.snapshot           runner script as it was at submission time (traceability)
│   ├── consensus_atlas_iter{00..04}.ply    [git-ignored]  per-iteration atlases
│   ├── consensus_atlas.ply                 [git-ignored]  final consensus mesh
│   ├── reference_smoothed.ply              [git-ignored]  bootstrap reference after 20-iter Taubin smoothing
│   ├── analysis.json                       per-exp convergence + specimen-fit statistics
│   ├── atlas_pairwise.json                 (some runs)    NxN inter-atlas distance matrix
│   ├── pcd/                                [git-ignored]  62/81 PCDs vs consensus_atlas.ply       (Condition B)
│   ├── pcd_raw/                            [git-ignored]  same, vs reference_smoothed.ply         (Condition A_smoothed)
│   │                                                      In mouse-consensus-pipeline, this is a symlink
│   │                                                      to ../mouse-fixed-reference/exp_NNN/pcd/
│   └── pcd_unsmoothed/                     [git-ignored]  same, vs the raw unsmoothed bootstrap PLY (Condition A_unsmoothed,
│                                                          mouse-consensus-pipeline only — matches the actual geomorphTab behaviour)
│
├── atlas_pairwise_downsampled.json         NxN aligned-mesh distance matrix (all references)
├── flags/                                  HPC done-flags (small — keep for run traceability)
├── slurm_logs/                             per-task SLURM stdout/stderr
├── slurm_logs_unsmoothed/                  per-task logs for the pcd_unsmoothed PCD rerun (mouse-consensus-pipeline only)
└── report*/                                analysis outputs (see table below)
```

### `report*/` subdirectories — analysis outputs per run

| Directory | Produced by | Contents | Present in |
|---|---|---|---|
| `report/` | `apes_report.py` / `mouse_report.py` + `*_rv_analysis.py` + `*_cs_pd_analysis.py` + `apes_heatmaps_by_species.py` (apes only) | `convergence.png`, `atlas_pca[_no_outliers].png`, `pairwise_rowmeans.png`, `specimen_fit.png`, `summary_stats.txt`, `rv_heatmap.png`, `rv_pca.png`, `rv_centrality.png`, `rv_summary.txt`, `cs_corr_heatmap.png`, `pd_corr_heatmap.png`, `cs_spread.png`, `pd_spread.png`, `cs_pd_mean_corr.png`, `cs_pd_summary.txt`, plus `*_by_species.png` (apes only) | all 5 runs |
| `report_consensus_vs_raw/` | `apes_compare_consensus_vs_raw.py` | Paired Wilcoxon σ_consensus vs σ_fixed (C1/C3 evidence): `paired_variance.csv`, `paired_variance_stats.txt`, `paired_variance_combined.csv` (dim + mm), `paired_variance_combined.txt`, `paired_variance.png`, `scatter_sigma_A_vs_B.png` | `mouse-consensus-pipeline`, `apes-full-no-smoothing` |
| `report_paired_fit_rms/` | `apes_paired_fit_rms.py` | Per-reference fit-RMS paired test: `paired_fit_rms.csv`, `paired_fit_rms_stats.txt`, `paired_fit_rms.png` | `mouse-consensus-pipeline`, `apes-full-no-smoothing` |
| `report_loo_fit/` | `mouse_loo_paired_fit.py` | LOO out-of-sample fit (Procrustes-distance from held-out PCD to training GPA mean): `loo_fit.csv`, `loo_fit_stats.txt`, `loo_fit.png` | `mouse-LOO` |
| `report_kmeans_stability/` | `mouse_kmeans_stability.py` (original 20-trial K=5 run) | Manifest, `kmeans_picks.csv`, `pick_frequency.csv`, `jaccard_pairs.csv`, `kmeans_stability_stats.txt`, `kmeans_stability.png` | `mouse-consensus-pipeline` |
| `report_kmeans_stability_n<N>_k<K>/` | `mouse_kmeans_stability.py` with `N_TRIALS=<N> K_TEMPLATES=<K>` | Same five files as above, tagged per (N, K). Currently populated: `n62_k3`, `n62_k5`, `n62_k7`, `n62_k10`. | `mouse-consensus-pipeline` |
| `report_kmeans_stability_sweep/` | `mouse_kmeans_sweep_figure.py` | Combined K-sweep figure `kmeans_sweep.png` + `kmeans_sweep_summary.tsv` | `mouse-consensus-pipeline` |

### Why PCDs and PLYs are git-ignored

- PLY meshes (~28.7 GB across the project) are too big for GitHub and are easily regenerable from HPC inputs.
- PCD `*.mrk.json` directories (`pcd/`, `pcd_raw/`, `pcd_unsmoothed/`) are derived data (~6 GB across the project) — regenerable by re-running `apes_run_pcd.py` against the PLYs.

The `report*/` directories are kept in git so the figures and summary stats — the actual deliverable — travel with the repo.

---

## Getting the model data (`scripts/download/`)

Because PLY meshes are git-ignored, a fresh clone of this repo will have empty `models/mouse/Models/` and `models/apes/Models_ds/` directories. Three small shell scripts under `scripts/download/` fetch the PLYs from public sources.

| Script | Source | Target | Size |
|---|---|---|---|
| `fetch_mouse_models.sh` | https://github.com/SlicerMorph/Mouse_Models (public, no LFS) | `models/mouse/Models/` (62 PLYs) | ~210 MB |
| `fetch_apes_models.sh` | https://app.box.com/s/m2mj3xbpdb672ju954lb8ih0xa6lqxn2 (public Box share, single `Models_ds.zip`) | `models/apes/Models_ds/` (81 PLYs) | ~1.08 GB |
| `fetch_all.sh` | both of the above | both targets | ~1.3 GB total |

All three scripts are **idempotent**: they verify expected filenames against `mouse_references.json` / `apes_references.json` and skip the download if the target is already complete. Otherwise they do the fetch, unpack, and verify the resulting filename set.

Usage from a fresh clone:
```bash
cd Final_Set
bash scripts/download/fetch_all.sh
```

Requirements: `bash`, `curl`, `unzip`, `git`, and `python3` (only stdlib `json` / `os` are used). No Box account, no auth tokens — the Box archive is served anonymously via the legacy `box_download_shared_file` endpoint.

The mouse fetch uses `git clone --depth 1` to a tempdir and copies `Models/*.ply` into place. The apes fetch streams `Models_ds.zip` to a tempdir, unpacks, and moves PLYs (flattening any subdirectory wrapping in the zip).

---

## Pipeline overview

The pipeline runs in two stages, both submitted as SLURM array jobs on `amaga@hpc`:

**Stage 1 — atlas construction** (one task per reference specimen):
1. `apes_run_gpa_atlas.py` (works for both apes and mouse via env vars `MODELS_DIR`, `REFS_FILE`, etc.) → builds a consensus atlas via `ALPACA.Templates.buildConsensusAtlas`.
2. Writes `consensus_atlas_iter{00..04}.ply`, `consensus_atlas.ply`, `reference_smoothed.ply`, `gpa_atlas.log` per exp dir.

**Stage 2 — PCD extraction + comparison** (driven by watchers):
3. `apes_submit_watcher1.slurm` polls `flags/*.done` and fires off `apes_run_pcd.py` per finished atlas to extract per-specimen sparse correspondences (PCDs).
4. `apes_submit_watcher2.slurm` polls PCD completion, then triggers `apes_compare_atlases_downsampled.py` and the analysis stage.

All runs in this archive disable the final Taubin post-smoothing (`SMOOTHING_ITERATIONS=0`) — see the rationale section below.

---

## scripts/pipeline/ — what runs the experiments

### Per-task runner scripts (called by SLURM job templates)

| File | Purpose |
|---|---|
| `apes_run_gpa_atlas.py` | Build one consensus atlas for the reference named in `apes_references.json[$EXPERIMENT_ID]`. Reads `SMOOTHING_ITERATIONS` (default 100; 0 in all `launch_*_no_smoothing.sh`). Used by both apes and mouse pipelines via env vars `MODELS_DIR`, `REFS_FILE`, etc. |
| `apes_run_pcd.py` | Extract per-specimen sparse PCDs against a given template. Reads `TEMPLATE_FILE` / `PCD_SUBDIR` / `FLAG_SUFFIX` env vars so the same script can write `pcd/`, `pcd_raw/`, or `pcd_unsmoothed/`. |
| `mouse_run_loo_atlas.py` | Build a leave-one-out consensus atlas for the held-out specimen named by `EXPERIMENT_ID`. Creates a 61-specimen symlink farm under `exp_NNN/models_loo/` so `buildConsensusAtlas` never sees the held-out specimen. Bootstrap reference = cyclic next specimen. |

### SLURM job templates

| File | Purpose |
|---|---|
| `apes_submit_gpa_atlas.slurm` | Atlas-build array template. Default `--partition=cpu-core --account=cdbrm`. |
| `apes_submit_pcd.slurm` | PCD-extraction array template. |
| `apes_submit_watcher1.slurm` | Polls atlas `*.done` flags and fires off PCD + atlas-compare + watcher2. |
| `apes_submit_watcher2.slurm` | Polls PCD + compare completion; fires analyze + report. |
| `apes_submit_analyze.slurm` | Per-experiment analysis array (`apes_analyze.py`). |
| `apes_submit_report.slurm` | Final report generation. Parametrised via `REPORT_PREFIX` env var so the same template dispatches to `apes_report.py` *or* `mouse_report.py` based on which pipeline submitted. |
| `apes_submit_compare_atlases.slurm` | Pairwise atlas comparison (FPFH+RANSAC+ICP). |
| `apes_submit_compare_atlases_downsampled.slurm` | Same on downsampled atlases (faster). |
| `mouse_submit_loo_atlas.slurm` | LOO atlas array template (62 tasks, one per held-out specimen). |
| `mouse_submit_loo_watcher.slurm` | LOO watcher: after all 62 LOO atlases done, fires two PCD arrays (`pcd/` vs consensus, `pcd_raw/` vs reference_smoothed). |

### Launchers (canonical entry points)

| Launcher | Pipeline | HPC EXP_ROOT |
|---|---|---|
| **`launch_apes_redo_no_smoothing.sh`** | Full 81-spec apes consensus (cpu-core, smoothing=0) | `apes-redo-no-smoothing/` |
| **`launch_apes_redo_fem_no_smoothing.sh`** | FEM subset 21-spec (cpu-cdbrm, smoothing=0) | `apes-redo-fem-no-smoothing/` |
| **`launch_apes_redo_mix_no_smoothing.sh`** | MIX subset 30-spec (cpu-cdbrm, smoothing=0) | `apes-redo-mix-no-smoothing/` |
| `launch_apes_condition_a_no_smoothing.sh` | Apes Condition A PCD-only rerun (uses existing `reference_smoothed.ply`; writes `apes-redo-no-smoothing/exp_*/pcd_raw/`) | `apes-redo-no-smoothing/` |
| **`launch_mouse_redo_no_smoothing.sh`** | Mouse 62-strain consensus (smoothing=0) | `mouse-consensus-pipeline/` |
| `launch_mouse_fixed_reference.sh` | Mouse fixed-reference baseline (Condition A_smoothed) | `mouse-fixed-reference/` |
| `launch_mouse_loo.sh` | Mouse leave-one-out (62 LOO atlases + 2×62 PCD arrays) on cpu-core | `mouse-LOO/` |
| `launch_mouse_pcd_unsmoothed.sh` | Mouse Condition A_unsmoothed PCD rerun (raw PLY as matchingPCD template) | `mouse-consensus-pipeline/` (adds `exp_*/pcd_unsmoothed/`) |
| `launch_apes_pipeline.sh`, `launch_apes_pcd_raw.sh`, `launch_mouse_redo.sh` | Earlier (with-smoothing) launchers — superseded but kept for traceability | various |

Launchers in **bold** are the canonical no-smoothing runs that produced the headline results.

---

## scripts/analysis/ — what produces the report figures

All scripts respect the `EXP_ROOT` env var so they can be retargeted at any of the `results/*/` subdirs. Most also accept `SPECIES_CSV` for the species/strain map.

### Per-experiment report (writes to `<EXP_ROOT>/report/`)

| File | Outputs |
|---|---|
| `apes_report.py` / `mouse_report.py` | `convergence.png`, `atlas_pca[_no_outliers].png`, `pairwise_rowmeans.png`, `specimen_fit.png`, `summary_stats.txt`. Apes version colour-codes by species; mouse version uses single-species "Mouse" labels and shows strain names on the PCA. |
| `apes_rv_analysis.py` / `mouse_rv_analysis.py` | `rv_heatmap.png`, `rv_pca[_no_outliers].png`, `rv_centrality.png`, `rv_summary.txt` — morphospace consistency (RV) across reference choices. |
| `apes_cs_pd_analysis.py` / `mouse_cs_pd_analysis.py` | `cs_corr_heatmap.png`, `pd_corr_heatmap.png`, `cs_spread.png`, `pd_spread.png`, `cs_pd_mean_corr.png`, `cs_pd_summary.txt` — centroid-size and pairwise-PD cross-reference correlations. |
| `apes_heatmaps_by_species.py` | `rv_heatmap_by_species.png`, `cs_corr_heatmap_by_species.png`, `pd_corr_heatmap_by_species.png` — RV / CS / PD matrices sorted into Gorilla / Pan / Pongo blocks. Apes only. |
| `apes_cs_pd_by_species.py` | Per-species variants of the CS/PD spread + correlation figures. Apes only. |
| `apes_analyze.py` | `analysis.json` per experiment — convergence chain + per-specimen pairwise distances. Called per-task by the HPC analyze SLURM array. |

### Atlas-to-atlas comparison (writes to `<EXP_ROOT>/`)

| File | Outputs |
|---|---|
| `apes_compare_atlases.py` | `atlas_pairwise.json` — full-mesh NxN inter-atlas FPFH+RANSAC+ICP distances. |
| `apes_compare_atlases_downsampled.py` | `atlas_pairwise_downsampled.json` — faster variant on downsampled atlases. |
| `plot_convergence_to_mean.py` | `convergence_to_mean.png` — mean specimen→atlas distance vs iteration, one line per reference. |

### Paired-comparison and stability tests

| File | Writes to | Outputs |
|---|---|---|
| `apes_compare_consensus_vs_raw.py` | `<EXP_ROOT>/report_consensus_vs_raw/` | C1/C3 paired Wilcoxon σ_consensus vs σ_fixed: `paired_variance.csv`, `paired_variance_stats.txt`, `paired_variance_combined.{csv,txt}` (dim + mm), `paired_variance.png`, `scatter_sigma_A_vs_B.png`. |
| `apes_paired_fit_rms.py` | `<EXP_ROOT>/report_paired_fit_rms/` | Per-reference fit-RMS paired test (Procrustes residual to GPA mean): `paired_fit_rms.csv`, `paired_fit_rms_stats.txt`, `paired_fit_rms.png`. |
| `mouse_loo_paired_fit.py` | `<EXP_ROOT>/report_loo_fit/` | LOO out-of-sample fit (held-out specimen never in consensus build): `loo_fit.csv`, `loo_fit_stats.txt`, `loo_fit.png`. Expects `mouse-LOO/exp_*/heldout.txt`. |
| `mouse_kmeans_stability.py` | `<EXP_ROOT>/report_kmeans_stability_n<N>_k<K>/` | K-means template-selection consistency across N reference choices: `manifest.json`, `kmeans_picks.csv`, `pick_frequency.csv`, `jaccard_pairs.csv`, `kmeans_stability_stats.txt`, `kmeans_stability.png`. Env vars `N_TRIALS` (default 20), `K_TEMPLATES` (default 5), `TRIAL_SEED`. Replicates `Templates.templatesSelection` exactly (PCA on all N-1 PCs, `scipy.cluster.vq.kmeans` seeded). |
| `mouse_kmeans_sweep_figure.py` | `<EXP_ROOT>/report_kmeans_stability_sweep/` | Combined K-sweep figure: `kmeans_sweep.png` + `kmeans_sweep_summary.tsv`. Reads the per-K outputs above. Env var `K_VALUES` (default "3,5,7,10"). |

---

## scripts/subset_generation/

| File | Purpose |
|---|---|
| `apes_downsample_models.py` | Quadric-decimate the 81 raw apes models (e.g. 50% face reduction) → `Models_ds/`. Re-run once when adding/removing specimens. |
| `generate_subsets.py` | Build `Models_ds_fem/` (7F per species) and `Models_ds_mix/` (5M+5F per species) by symlinking from `Models_ds/`, joining `species_map.csv` against `Hominoidae.csv`. **Random seed 42** for reproducibility. |
| `pick_references.py` | Generate `apes_references.json` (1-indexed reference rotation list). |
| `apes_references.json` | The canonical 81-specimen rotation order. |
| `species_map.csv` | Filename → species for the 81 apes. |

---

## scripts/slicer_mock/

| File | Purpose |
|---|---|
| `slicer_mock.py` | Lightweight Slicer-compatibility shim so `ALPACA.py` can be imported on a plain-Python HPC node (no Slicer GUI). Stubs `slicer`, `vtkMRMLScene`, `loadModel`, etc. |
| `atlas_mock_extension.py` | Patches in a working `hardenTransform` so `buildConsensusAtlas`'s mid-iteration alignment actually mutates each specimen's polydata. Without this patch the consensus iteration produces wrong results in headless mode. |

Every `*_run_*.py` script calls `from slicer_mock import install` then `atlas_mock_extension.patch()` before importing ALPACA.

---

## alpaca_source/

Snapshot of `ALPACA/` taken from the SlicerMorph repo on branch **`original-space-gpa`** at commit **`0bb7481`** — the version used by all `*_no_smoothing` runs in this archive.

Key change in this snapshot vs. upstream `geomorphTab`: `Templates.buildConsensusAtlas` defaults to `smoothingIterations=0` (final post-smoothing disabled). See `COMMIT.txt` for the exact hash.

---

## results/ — where HPC output lands

Populated by pulling from HPC after each job finishes. The HPC EXP_ROOTs are:

| Local target | HPC source |
|---|---|
| `results/apes-full-no-smoothing/` | `amaga@hpc:/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes-redo-no-smoothing/` |
| `results/apes-fem-no-smoothing/` | `amaga@hpc:/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes-redo-fem-no-smoothing/` |
| `results/apes-mix-no-smoothing/` | `amaga@hpc:/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes-redo-mix-no-smoothing/` |
| `results/mouse-consensus-pipeline/` | `amaga@hpc:/data/hps/home/amaga/magalab/user/amaga/ALPACA/mouse-consensus-pipeline/` |
| `results/mouse-fixed-reference/` | `amaga@hpc:/data/hps/home/amaga/magalab/user/amaga/ALPACA/mouse-fixed-reference/` |

Pull command (rsync — resume-safe, never scp):
```bash
rsync -av amaga@hpc:/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes-redo-no-smoothing/ \
         /home/maga/Desktop/gpa-experiments/Final_Set/results/apes-full-no-smoothing/
```

Each populated `results/*/` will contain:
- `exp_NNN/` per reference (1 per row in the corresponding `apes_references.json` / `mouse_references.json`)
  - `consensus_atlas_iter{00..04}.ply` — atlas at end of each iteration
  - `consensus_atlas.ply` — final
  - `reference_smoothed.ply` — bootstrap reference (after the initial Taubin smoothing)
  - `gpa_atlas.log` — per-run log
  - `pcd/` — per-specimen sparse correspondences (after Stage 2)
  - `analysis.json` — convergence + specimen-fit statistics
- `atlas_pairwise.json` / `atlas_pairwise_downsampled.json` — NxN inter-atlas distance matrix
- `report/` — figures and `summary_stats.txt`, `rv_summary.txt`, `cs_pd_summary.txt`

---

## Why smoothing was disabled

A late-stage diagnostic on the mouse dataset (May 2026) showed that the final Taubin smoothing applied to the consensus atlas was reversing the per-vertex displacements produced by the final RBF warp. Median `cos(warp_displacement, smoothing_displacement) ≈ −0.98` across mouse experiments — i.e. the smoothing was undoing 85–95% of the final warp's anatomical update.

The convergence plots from the smoothed runs showed a characteristic "convergence-then-bump-at-final-step" pattern that turned out to be the smoothing artefact, not real geometric oscillation. Disabling final smoothing yields monotonic convergence and tighter consensus atlases (see report §5.0).

The fix is committed at `0bb7481` (new defaults `smoothingIterations=0` in `Templates.buildConsensusAtlas` + matching UI). All `launch_*_no_smoothing.sh` scripts set `SMOOTHING_ITERATIONS=0` as a belt-and-suspenders override.

The *initial* reference-smoothing step (`smoothReferenceIterations`, applied once to the bootstrap reference) is unchanged — it suppresses high-frequency suture noise without affecting the iterative warp.

---

## Reproducing a run from scratch

On `amaga@hpc`:
```bash
cd /data/hps/home/amaga/magalab/user/amaga/ALPACA/apes
./launch_apes_redo_no_smoothing.sh        # full 81-spec, cpu-core
./launch_apes_redo_fem_no_smoothing.sh    # 21-spec subset, cpu-cdbrm
./launch_apes_redo_mix_no_smoothing.sh    # 30-spec subset, cpu-cdbrm
```

The subsets are rebuilt deterministically by `generate_subsets.py` (seed=42) from `Models_ds` + `Hominoidae.csv`.

To regenerate from this archive after pulling models back to HPC, see `scripts/subset_generation/generate_subsets.py`.

---

## Quick orientation

- **"What was the result?"** → `apes_summary_report.md` (§5, §6, §7)
- **"How was X computed?"** → `scripts/analysis/<x>.py` (each script has a docstring)
- **"How do I rerun?"** → `scripts/pipeline/launch_*.sh`
- **"Where are the figures?"** → `results/<experiment>/report/`
- **"Which specimens are in the fem/mix subsets?"** → `models/apes_subsets/{fem,mix}_references.json`
- **"Which ALPACA code was used?"** → `alpaca_source/COMMIT.txt`
