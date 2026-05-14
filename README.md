# Final Set — Iterative Consensus Atlas Construction

Self-contained archive of the data, code, and results for the consensus-atlas-vs-fixed-reference comparison on mouse (62 strains) and great-ape (3 species, 81 skulls) skull datasets. See [`apes_summary_report.md`](apes_summary_report.md) for the scientific writeup; this README describes what's where.

---

## Folder layout

```
Final_Set/
├── README.md                       this file
├── apes_summary_report.md          scientific report (Methods + Claims C1, C2, C3, S1)
│
├── models/                         input data — what the pipelines were run on
│   ├── apes/
│   │   ├── Models_ds/              81 downsampled apes skull PLYs + species subdirs
│   │   ├── Hominoidae.csv          NMNH metadata (sex/stage, locality, etc.)
│   │   └── species_map.csv         filename → species (Gorilla / Pan / Pongo)
│   ├── apes_subsets/               manifests only — PLYs live in models/apes/Models_ds
│   │   ├── fem_references.json     21 specimens (7 F × 3 species)
│   │   ├── fem_species_map.csv
│   │   ├── mix_references.json     30 specimens (5 M + 5 F × 3 species)
│   │   └── mix_species_map.csv
│   └── mouse/
│       ├── Models/                 62 mouse strain PLYs
│       ├── strain_map.csv          filename → strain
│       └── mouse_references.json
│
├── scripts/                        all analytical and pipeline code
│   ├── pipeline/                   run the experiments
│   ├── analysis/                   compute statistics + generate figures
│   ├── subset_generation/          rebuild the fem/mix subsets from Hominoidae.csv
│   └── slicer_mock/                headless Slicer mock + atlas-extension patch
│
├── alpaca_source/                  snapshot of the ALPACA module used for these runs
│                                   (SlicerMorph branch original-space-gpa @ 0bb7481)
│
└── results/                        HPC output (populated as jobs complete)
    ├── apes-full-no-smoothing/     ← apes-redo-no-smoothing on HPC
    ├── apes-fem-no-smoothing/      ← apes-redo-fem-no-smoothing on HPC
    ├── apes-mix-no-smoothing/      ← apes-redo-mix-no-smoothing on HPC
    ├── mouse-no-smoothing/         ← mouse-redo-no-smoothing on HPC
    └── mouse-fixed-reference/      ← mouse-fixed-reference (Condition A baseline)
```

Total size: **~4.1 GB** (mostly `models/apes/`).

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

| File | Purpose |
|---|---|
| `apes_run_gpa_atlas.py` | Build one consensus atlas for the reference specimen named in `apes_references.json[$EXPERIMENT_ID]`. Reads `SMOOTHING_ITERATIONS` env var (default 100 in this script; 0 in all `launch_*_no_smoothing.sh`). |
| `apes_run_pcd.py` | Extract per-specimen sparse PCDs against a given atlas. |
| `apes_submit_gpa_atlas.slurm` | SLURM template for the atlas array job. Default partition `cpu-core`. |
| `apes_submit_pcd.slurm` | PCD-extraction array job. |
| `apes_submit_watcher1.slurm` | Polls flag files and fires off PCD work as each atlas finishes. |
| `apes_submit_watcher2.slurm` | Polls PCD completion and fires the comparison/analyze stage. |
| `apes_submit_analyze.slurm` | Runs the per-experiment analysis. |
| `apes_submit_report.slurm` | Generates the final report. |
| `apes_submit_compare_atlases.slurm` | Pairwise atlas comparison (FPFH+RANSAC+ICP). |
| `apes_submit_compare_atlases_downsampled.slurm` | Same on downsampled atlases. |
| `launch_apes_pipeline.sh` | Original full-pipeline launcher (with smoothing — superseded). |
| **`launch_apes_redo_no_smoothing.sh`** | **Full 81-spec apes, cpu-core, smoothing=0.** |
| **`launch_apes_redo_fem_no_smoothing.sh`** | **FEM subset (21 spec, 7F×3sp), cpu-cdbrm, smoothing=0.** |
| **`launch_apes_redo_mix_no_smoothing.sh`** | **MIX subset (30 spec, 5M+5F×3sp), cpu-cdbrm, smoothing=0.** |
| **`launch_mouse_redo_no_smoothing.sh`** | **Mouse 62-strain consensus, cpu-cdbrm, smoothing=0.** |
| `launch_mouse_fixed_reference.sh` | Mouse fixed-reference baseline (Condition A). |
| `launch_apes_pcd_raw.sh` | Apes raw-reference PCD extraction (Condition A). |

The launchers in **bold** are the canonical no-smoothing runs that produced the results in this archive.

---

## scripts/analysis/ — what produces the report figures

| File | Outputs | Notes |
|---|---|---|
| `apes_report.py` | `convergence.png`, `atlas_pca.png`, `pairwise_rowmeans.png`, `specimen_fit.png`, `summary_stats.txt` | Main per-experiment report (3-species color coding). |
| `mouse_report.py` | Same set | Mouse variant (single-species, strain-name labels). |
| `apes_rv_analysis.py` / `mouse_rv_analysis.py` | `rv_heatmap.png`, `rv_pca.png`, `rv_summary.txt` | Morphospace consistency (RV coefficient) across reference choices. |
| `apes_cs_pd_analysis.py` / `mouse_cs_pd_analysis.py` | `cs_corr_heatmap.png`, `pd_corr_heatmap.png`, `cs_pd_summary.txt` | Centroid-size and Procrustes-distance cross-reference correlations. |
| `apes_cs_pd_by_species.py` | `*_by_species.png` | Same heatmaps sorted into species blocks. |
| `apes_heatmaps_by_species.py` | RV/CS/PD heatmaps blocked by species. |
| `apes_compare_atlases.py` | `atlas_pairwise.json` | Atlas-to-atlas FPFH+RANSAC+ICP comparison (NxN). |
| `apes_compare_atlases_downsampled.py` | `atlas_pairwise_downsampled.json` | Faster variant on downsampled atlases. |
| `apes_compare_consensus_vs_raw.py` | `paired_variance.csv`, `paired_variance_stats.txt`, `paired_variance.png`, `scatter_sigma_A_vs_B.png` | Paired Wilcoxon σ_consensus vs σ_fixed (C1/C3 evidence). |
| `apes_analyze.py` | `analysis.json` per experiment | Per-exp convergence + pairwise specimen distances. |
| `plot_convergence_to_mean.py` | `convergence_to_mean.png` | Mean specimen-to-atlas distance vs iteration (all references on one plot). |

All scripts respect `EXP_ROOT` env var so they can be retargeted at any of the `results/*/` subdirs.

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
| `results/mouse-no-smoothing/` | `amaga@hpc:/data/hps/home/amaga/magalab/user/amaga/ALPACA/mouse-redo-no-smoothing/` |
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
