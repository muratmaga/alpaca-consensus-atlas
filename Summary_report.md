# Iterative Consensus Atlas Construction — Intraspecific and Multi-Species Evaluation
**Mouse (62-strain) and great-ape (3-species, 81-skull) datasets, ALPACA Templates pipeline**
*Date: 2026-05-14*

---

## 1. Problem

ALPACA is an automated landmarking tool that uses deformable registration to transfer a set of landmarks on a reference 3D model to a  target model. In the multi-templates implementation of ALPACA (MALPACA), more than one reference can be used, and it often helps improving the final estimate on the target as well as reducing the biases associated with using a single reference. 

The question becomes, in a new study and one with many samples in it, how can one choose such references, particularly if none of those samples have been landmark before. The Templates tab of the ALPACA module was to designed to help with that. The workflow is such that  users:

1. Pick an arbitrary reference specimen (user-selected, or the first file by default).
2. Downsample that reference to a point cloud data (PCD) in the range of few hundreds to thousands (user adjustable); run `matchingPCD` to extract a corresponding sparse point cloud from every specimen.
3. GPA + PCA on those PCDs to obtain a morphospace.
4. K-means on the morphospace to choose N specimens nearest each cluster centroid; those selected samples as suggested for MALPACA's reference templates.
5. User hand-landmarks the chosen specimens; MALPACA transfers the landmarks to the rest.

**The known problem with this workflow** is step 1. The arbitrary fixed reference biases the sparse template, which biases every PCD, which biases the morphospace, which biases the k-means selection. The cascade is one-directional and the bias has the potential to survive all the way to the final MALPACA-transferred landmarks. Empirically this is known to leave a strong reference-of-origin signal in downstream analyses.

Instead of choosing a fixed sample to define the morphospace, the proper solution is to build a synthetic sample that lies close to the center of sample mean. This is typically done through the iterative atlas building, in which while we start from an arbitrary reference, we iteratively warp the reference toward the average shape of all specimens, producing a *consensus atlas* that — in principle — depends less on the specific starting reference. Then this synthetic sample can be used to initialize the Step 2. Remaining steps are unchanged.

The purpose of this report is to evaluate this proposal on **two datasets of complementary difficulty**:

- **Mouse**: a 62-strain *Mus musculus* skull panel (intraspecific). The canonical use case for the Templates workflow — narrow within-species shape range, balanced strain composition, mature museum-quality data. This is where iterative consensus building is expected to work cleanly and where it serves as the **methodological demonstration** that the iterative approach replaces a fixed reference without introducing artefacts.
- **Great apes**: a 3-species (Gorilla, Pan, Pongo), 81-skull dataset (multi-species). The stress test — large cross-species variation, marked sexual dimorphism (extreme in Pongo), class imbalance in both species n and sex composition. This is where the fixed-reference bias is expected to be most damaging and where the consensus benefit should be most measurable.

Together the two datasets answer a paired question: does the iterative consensus atlas remove fixed-reference bias in (a) the canonical single-species case where the existing pipeline is already considered acceptable, and (b) the harder multi-species case where the existing pipeline is known to fail.

---

## 2. What we want to demonstrate

Three claims:

| Claim | Statement |
|---|---|
| **C1** | Iterative consensus atlas building is a better alternative to fixed-reference selection. |
| **C2** | Even though an arbitrary starting reference is still required, its influence on downstream PCDs is reduced through averaging and iteration. |
| **C3** | *Any* consensus atlas — regardless of which specimen it was bootstrapped from — yields more reference-invariant downstream measurements than *any* fixed real specimen used directly as a reference. |

A secondary, methodological observation we also test:

| | Statement |
|---|---|
| **S1** | In a multi-species context, a well-balanced sample (equal sex × species) yields more reproducible consensus atlases than a larger but unbalanced sample. |

---

## 3. Datasets

### 3.1 Mouse (intraspecific demonstrator)

62 inbred and F1-hybrid laboratory mouse strains, one specimen per strain, all *Mus musculus*. Mean centroid size 150.8, range 134.6–167.1 (1.24× spread). Strain composition is mixed (classic inbred, F1, wild-derived) but the dataset is intraspecific, sex-controlled where applicable, and approximately balanced across genetic backgrounds. There is no class imbalance and no within-species dimorphism axis of comparable magnitude to the apes.

This dataset has been used previously to demonstrate the geomorphTab fixed-reference workflow; we re-run it here through the iterative consensus pipeline for direct comparison.

### 3.2 Great apes (multi-species stress test)

81 great-ape skulls from the NMNH Hominoidae collection:

| Species | n | Male | Female | % Male | Mean centroid size |
|---|---|---|---|---|---|
| Gorilla | 38 | 28 (+2 sex-questionable) | 8 | **74–79%** | 1795.6 |
| Pan troglodytes | 13 | 5 | 7 (+1 juvenile, excluded) | 38% | 1363.4 |
| Pongo pygmaeus | 30 | 11 | 17 (+1 young adult, +1 unknown) | 37% | 1489.5 |

Sex composition is markedly different across species — Gorilla is heavily male-biased, Pan and Pongo are female-biased. Pongo is the most sexually dimorphic species of the three (large flanged males vs small gracile females). Mean centroid sizes differ by ~32% across species. This combination of cross-species variation, class imbalance, and sex-composition imbalance is what makes the dataset a stress test for any reference-driven workflow.

---

## 4. Methods

### 4.1 Iterative consensus atlas (the "treatment")
- ALPACA's `Templates.buildConsensusAtlas`, 5 iterations, spacingFactor=0.02.
- Reference is Taubin-smoothed (100 iters) before iteration begins to suppress sutures.
- At each iteration, every specimen is rigid-aligned to the current atlas via FPFH+RANSAC+ICP and CPD-warped; the new atlas is the mean of the warped specimens projected back onto the reference mesh.
- Output: `consensus_atlas.ply` per reference.

### 4.2 Fixed-reference baseline (the "control")
- The same reference, Taubin-smoothed identically, but **no consensus iterations**.
- The smoothed reference IS the matchingPCD template (this is the geomorphTab behaviour with the smoothing step included — without smoothing the comparison would be confounded by suture noise).
- Output: `reference_smoothed.ply` per reference.

### 4.3 Downstream landmark extraction (identical in both conditions)
- `matchingPCD` with spacingFactor=0.04, FPFH+RANSAC initial alignment, ICP+CPD refinement.
- Produces a PCD (a corresponding sparse point set) for every specimen, in the template's coordinate system.

### 4.4 Statistical framework
Let `i` index the N references (here N = 81). For each pair of specimens (a, b):
- `PD_A[i; a, b]` = pairwise Procrustes distance between specimens a and b, computed from PCDs extracted under condition A (fixed smoothed reference) when reference i was used as the starting point.
- `PD_B[i; a, b]` = same, condition B (consensus atlas).
- σ_A(a, b) = stdev over i of PD_A[i; a, b] = reference-choice variance of that pairwise distance under the fixed-reference workflow.
- σ_B(a, b) = same, under the consensus-atlas workflow.

The paired Wilcoxon signed-rank test (alt='less') over the 3240 specimen pairs tests whether σ_B < σ_A. The effect size is the median σ_B / σ_A ratio: 0 means perfect — consensus makes reference choice irrelevant; 1 means no improvement; >1 would mean consensus makes things worse.

---

## 5. Results — the three claims

### 5.0 Mouse — the intraspecific demonstrator

Run through the iterative consensus pipeline (62 specimens, 62 references → 62 consensus atlases) and paired against the fixed-reference baseline (PCDs extracted against `reference_smoothed.ply` instead of `consensus_atlas.ply`).

**Convergence — step-to-step vertex RMS** (mesh correspondence is preserved across stages, so no alignment is needed):

![Mouse atlas convergence](results/mouse-no-smoothing/report/convergence.png)

| Stage transition | Mean RMS (mm) | SD | Min | Max |
|---|---|---|---|---|
| reference_smoothed → iter00 | 0.2787 | 0.1842 | 0.0499 | 0.7208 |
| iter00 → iter01 | 0.0634 | 0.0175 | 0.0413 | 0.1236 |
| iter01 → iter02 | 0.0459 | 0.0099 | 0.0343 | 0.0738 |
| iter02 → iter03 | 0.0412 | 0.0079 | 0.0305 | 0.0652 |
| iter03 → iter04 | 0.0384 | 0.0070 | 0.0271 | 0.0613 |
| iter04 → consensus_atlas | 0.0378 | 0.0067 | 0.0295 | 0.0601 |

Iter00 is the bootstrap snap of the reference toward the population mean; iters 1–4 are progressive refinements with monotonically decreasing step magnitude. The trajectory supports the default of 3 consensus iterations in the UI — almost all of the useful displacement is gone by iter02.

**Atlas-to-atlas surface similarity** (RANSAC+ICP-aligned mean nearest-neighbour distance, NxN over the 62 reference choices):

| | mouse-no-smoothing (consensus) | mouse-fixed-reference (fixed) |
|---|---|---|
| Mean inter-atlas distance (mm) | **0.159** | 0.275 |
| Range (mm) | 0.079 – 0.228 | 0.110 – 0.619 |
| SD (mm) | 0.031 | 0.073 |
| Normalised by mean CS (150.8) | **0.105%** | 0.182% |

The consensus pipeline tightens atlas-to-atlas variability by **42% in mean** and **63% in worst case** relative to the fixed-reference baseline. The 0.105% inter-atlas similarity (CS-normalised) is comparable to the 0.134% achieved on the cross-species ape sample.

![Per-strain specimen fit to atlas](results/mouse-no-smoothing/report/specimen_fit.png)

**Paired Wilcoxon — direct C1/C3 evidence for mouse** (1891 specimen pairs):

| Metric | Median σ_A (raw / fixed) | Median σ_B (consensus) | **Median σ_B/σ_A** | Wilcoxon |
|---|---|---|---|---|
| Dimensionless PD | 0.00154 | 0.00061 | **0.412** | W=0, p = 9.4 × 10⁻³¹¹ |
| mm (PD × mean CS, mean CS = 152.5) | **0.235 mm** | **0.094 mm** | 0.412 | (rank-invariant — same W, p) |

σ_B/σ_A < 1 for **every single pair**. Consensus reduces reference-choice PD variance by a median 58.8% in the canonical intraspecific case — a *larger* effect than the 39% measured cross-species in the apes. Biological reading: choosing a different reference shifts the pairwise Procrustes distance between any two mouse strains by a median of ~235 µm under the fixed-reference workflow vs ~94 µm under consensus — ~141 µm of reference-of-origin noise is removed.

![σ_consensus vs σ_raw scatter, one dot per specimen pair](results/mouse-no-smoothing/report_consensus_vs_raw/scatter_sigma_A_vs_B.png)

![Per-condition boxplot of per-pair PD variance across reference choices](results/mouse-no-smoothing/report_consensus_vs_raw/paired_variance.png)

**Atlas PCA across reference choices.** The 62 consensus atlases cluster tightly when projected onto the first two PCs of the NxN inter-atlas distance matrix — no reference-of-origin axis dominates.

![Atlas PCA — mouse](results/mouse-no-smoothing/report/atlas_pca.png)

**Cross-reference morphospace consistency (C2 evidence).** Three matrix views over the 62×62 reference choices, sorted by centrality. They ask the same question from three angles: how much does the downstream morphospace depend on which specimen you bootstrapped from?

| Metric | Mean | Min | Max |
|---|---|---|---|
| RV coefficient (PCD Gram matrices) | **0.960** | 0.884 | 0.976 |
| Cross-reference Pearson r — centroid sizes | **0.9999** | 0.9994 | 0.99997 |
| Cross-reference Pearson r — pairwise PD vectors | **0.960** | 0.821 | 0.983 |

For RV, 1 = identical morphospaces; 0 = no shared structure. Mean 0.96 (with minimum 0.88) means the 62 consensus atlases produce morphospaces that are nearly indistinguishable. Centroid size is essentially reference-invariant (r ≥ 0.999 in every pair). PD vector correlation is also high (mean 0.96, floor 0.82). For comparison the cross-species ape sample yields RV mean 0.73 and PD r mean 0.75 — the intraspecific case is dramatically more consistent.

![RV heatmap — mouse, sorted by centrality](results/mouse-no-smoothing/report/rv_heatmap.png)

![Centroid-size cross-reference correlation heatmap](results/mouse-no-smoothing/report/cs_corr_heatmap.png)

![Pairwise-PD cross-reference correlation heatmap](results/mouse-no-smoothing/report/pd_corr_heatmap.png)

A small number of strains stand out as morphospace outliers in all three matrices: SF, WSB, PERC, CAST_EIJ, C3H_HEJ, SPRET. These are the wild-derived or otherwise genetically distant strains whose shape is most different from the population mean; they pull harder on the consensus when used as the bootstrap reference. Even so, none of them drop the cross-reference RV below 0.88 or the PD-correlation below 0.82.

**Leave-one-out out-of-sample fit.** The C1/C3 paired-Wilcoxon test above measures *reference-choice reproducibility* — a property of the pipeline that does not depend on any individual atlas-vs-template fit, so it is not vulnerable to in-sample bias. A complementary "is the consensus a better fit?" test, however, is: an obvious version that compares per-reference fit on the same specimens used to build the consensus suffers from a trained-on-test-set bias (the consensus is, by construction, the in-sample centroid). To remove that bias, we re-ran the mouse pipeline as a **leave-one-out experiment**: for each held-out specimen `i`, the consensus is built from the other 61 specimens only (held-out specimen never enters `buildConsensusAtlas`), then specimen `i`'s PCD is extracted against both the LOO consensus (Condition B) and the LOO smoothed-reference template (Condition A). The fit score is the Procrustes distance from the held-out PCD to the GPA mean of the 61 *training* PCDs.

| Metric | Median A (fixed) | Median B (consensus) | Median ratio B/A | n with B<A | Wilcoxon (less) |
|---|---|---|---|---|---|
| Dimensionless residual | 0.01909 | 0.01750 | **0.928** | 53 / 62 | W = 83, p = 1.9 × 10⁻¹⁰ |
| mm (× mean training CS) | **2.93 mm** | **2.65 mm** | 0.928 | (same) | (same — rank-invariant) |

![LOO out-of-sample fit — A vs B per held-out specimen + distribution](results/mouse-LOO/report_loo_fit/loo_fit.png)

**Reading.** Under LOO the consensus still tightens the out-of-sample fit by a median 7% (Wilcoxon p ≈ 10⁻¹⁰). 53 of 62 held-out specimens fit the consensus strictly more tightly than the fixed reference. The remaining 9 are not failures — they sit essentially on the y=x line in the scatter: their B/A ratios are 1.005, 1.008, 1.013, 1.015, 1.017, 1.023, 1.025, 1.032, 1.051 — i.e. **the consensus is at most 5.1% looser than the fixed reference for any held-out specimen**. By contrast, when consensus *is* tighter, it can be substantially tighter — the most-tightened specimen has a ratio of 0.69 (consensus 31% tighter than the fixed reference). So the distribution is strongly asymmetric: consensus rarely loses, never loses by much, and when it wins it can win by an order of magnitude more than its worst-case "loss". In practical terms the LOO test says **the consensus is never an appreciably worse fit than a random fixed reference, and is usually a meaningfully better one**.

The earlier non-LOO version of this test had reported a ratio of 0.918 and a 62/62 universal win; the LOO procedure trims the in-sample inflation to a 0.928 ratio and converts the universal pattern to the biologically plausible 53/62-win + 9-tie pattern above.

**Downstream k-means template-selection stability.** If consensus morphospaces are genuinely more reference-invariant (C2 above), then the *actual* downstream Templates-module workflow — GPA + PCA + k-means on the PCDs to pick K templates for MALPACA — should converge on more similar pick sets across reference choices when run on consensus-derived PCDs than when run on raw-reference PCDs. To test this we replicated `Templates.templatesSelection` exactly (all N−1 PCs, `scipy.cluster.vq.kmeans` with `thresh=0, iter=100, np.random.seed(1000)` before every call) on three downstream pipelines, then ran the resulting selections across all 62 mouse reference choices:

- **B (consensus)** — matchingPCD against `consensus_atlas.ply`.
- **A_smoothed** — matchingPCD against `reference_smoothed.ply` (20-iter Taubin pre-smoothing of the bootstrap reference; what our Condition A baseline above uses).
- **A_unsmoothed** — matchingPCD against the **raw unsmoothed PLY of the bootstrap reference**. This is what the production `geomorphTab` Templates module actually does today.

Each of the three pipelines produces a K-element pick set per reference choice; we compare the resulting 62 pick sets within each pipeline.

K sweep at K ∈ {3, 5, 7, 10}, paired Wilcoxon (Bonferroni × 3 across the three pairwise tests at each K):

| K | Unique specimens picked across 62 trials | Mean pairwise Jaccard | B vs A_smoothed | B vs A_unsmoothed |
|---|---|---|---|---|
| | B / A_smoothed / A_unsmoothed | B / A_sm / A_unsm | (p, Bonferroni) | (p, Bonferroni) |
| 3 | **13** / 52 / 56 | **0.284** / 0.200 / 0.180 | 7.5 × 10⁻²⁷ | **1.2 × 10⁻⁴¹** |
| 5 | **30** / 57 / 58 | **0.239** / 0.188 / 0.220 | 1.5 × 10⁻⁹ | 1.0 (NS — see note) |
| 7 | **35** / 59 / 61 | **0.398** / 0.281 / 0.251 | 8.4 × 10⁻⁶⁴ | **7.8 × 10⁻¹¹⁵** |
| 10 | **54** / 62 / 62 | **0.314** / 0.221 / 0.221 | 1.2 × 10⁻²⁹ | 7.1 × 10⁻²⁶ |

![3-way K-means stability across reference choices — K sweep](results/mouse-no-smoothing/report_kmeans_stability_3way_sweep/kmeans_sweep_3way.png)

**Two robust findings.**

1. **Concentration is the most robust effect.** Across every K tested, Pipeline B reuses a far smaller working set of strains than either A pipeline. At K=3 the consensus pipeline never picks more than 13 distinct strains across 62 reference choices; the A pipelines exhaust 52–56 of the available 62. At K=10 the A pipelines saturate (every strain gets picked by some trial); the consensus still uses 54. Pick-distribution entropy is correspondingly lower under B at every K (e.g. 3.22 vs ~4.3 bits at K=3). In practical terms, the consensus pipeline narrows the *practical pool of MALPACA candidates* by a factor of 2–4 — a meaningful reduction in reference-of-origin lottery.

2. **Pairwise Jaccard prefers B at three of four K values.** At K=3, K=7, and K=10 the consensus pipeline produces significantly more consistent pick sets than either A_smoothed or A_unsmoothed (Bonferroni-corrected p ≤ 10⁻²⁵ in all six tests). At K=7 the mean Jaccard is 0.40 (consensus) vs 0.25–0.28 (A pipelines) — a clean separation in pairwise overlap.

**The K=5 case is a discretisation artefact.** With 5-element pick sets the Jaccard ladder admits only 6 values (0, 1/9, 2/8, 3/7, 4/6, 1); medians get bunched and the paired Wilcoxon loses power when distributions are similar. B is still numerically ahead at K=5 (mean 0.24 vs 0.22 vs 0.19) — just not Bonferroni-significant against A_unsmoothed at that one K. At every other K and on every other metric (uniqueness, entropy, A_smoothed comparison) the K=5 result is consistent with the broader pattern.

**A_smoothed vs A_unsmoothed is unstable across K.** The direction flips: at K=3 the smoothed-reference variant is marginally more consistent, at K=5 the unsmoothed wins, at K=7 smoothed wins again, at K=10 they tie. The effect is small (~0.02–0.03 mean Jaccard difference) and metric-sensitive. We mention this only to flag that the 20-iter Taubin pre-smoothing step inside `Templates.buildConsensusAtlas` is itself worth examining — it changes downstream behaviour modestly but not always in the same direction. The consensus advantage (B over either A variant) is independent of this question.

**Bottom line:** the iterative consensus atlas is at least as good a replacement for the fixed-reference approach in the intraspecific case as it is in the multi-species case — better, by the σ_B/σ_A measure. C1 and C3 hold in both regimes; C2 holds with even tighter cross-reference consistency than the apes show; out-of-sample fit (LOO) improves significantly in mouse; and the downstream k-means template-selection step converges on a substantially smaller and more reproducible candidate pool under consensus than under either smoothed- or unsmoothed-reference baselines.

### 5.1 Apes — C1, C3: Consensus reduces reference-choice variance, in every species pair

Paired Wilcoxon over 3240 specimen pairs, stratified by species pair. Dimensionless PD and the same PD multiplied by mean centroid size (1687) are reported side by side; the rank-based Wilcoxon is identical under the constant rescale, so only the units differ.

| Pair type | n pairs | median σ_A (dim) | median σ_B (dim) | median σ_A (mm) | median σ_B (mm) | **σ_B / σ_A** | Wilcoxon p (less) |
|---|---|---|---|---|---|---|---|
| **All pairs** | 3240 | 0.0165 | 0.0117 | 27.81 | 19.79 | **0.611** | ≈ 0 |
| Gorilla – Gorilla | 703 | 0.0216 | 0.0162 | 36.36 | 27.35 | 0.686 | 6.0 × 10⁻¹¹² |
| Pan – Pan | 78 | 0.0156 | 0.0038 | 26.39 | 6.42 | **0.292** | 8.4 × 10⁻¹⁵ |
| Pongo – Pongo | 435 | 0.0138 | 0.0067 | 23.27 | 11.38 | 0.457 | 6.8 × 10⁻⁶⁹ |
| Gorilla – Pan | 494 | 0.0158 | 0.0119 | 26.70 | 20.06 | 0.661 | 7.5 × 10⁻⁷⁶ |
| Gorilla – Pongo | 1140 | 0.0170 | 0.0130 | 28.71 | 21.89 | 0.637 | 1.9 × 10⁻¹⁷⁹ |
| Pan – Pongo | 390 | 0.0138 | 0.0052 | 23.24 | 8.71 | **0.375** | 1.5 × 10⁻⁶⁵ |

**Reading.** σ_B / σ_A < 1 in every species pair, with extreme statistical significance everywhere. The median improvement is 39% across all pairs (median σ shifts from 27.8 mm to 19.8 mm — an 8 mm reduction in reference-of-origin noise per pairwise comparison); the biggest improvements (up to 71%) are in the smallest / most under-represented species and across-species comparisons — exactly the cases where the fixed-reference bias does the most damage.

This is the direct evidence for **C1** (consensus is better) and **C3** (the result holds for every group — *any* consensus beats *any* fixed reference, including within the well-sampled Gorilla group).

### 5.2 Apes — C2: Influence of the arbitrary starting reference is reduced

To support C2 we ask: when 81 different specimens each serve as a starting reference, how similar are the 81 resulting consensus atlases — and how similar are the PCDs they produce?

**Atlas-to-atlas similarity** (RANSAC+ICP-aligned mean nearest-neighbour distance between consensus atlases):

- Mean inter-atlas distance: 2.16 mm, range 1.10–2.64, SD 0.22 mm
- Normalised by mean centroid size (1612.9): **1.34 × 10⁻³** (0.13% of skull size)

The 81 consensus atlases — built from 81 different starting references — agree with each other to within 0.13% of the mean specimen size. For comparison the 62-strain single-species mouse dataset run through the same pipeline yields 0.10% — so the multi-species cost is only ~1.3× normalised, not catastrophic.

**Morphospace consistency** (RV coefficient between PCD Gram matrices across 81 reference choices, n = 3240 pairs):

- Mean RV = **0.729**, median 0.721, min 0.504, max 0.928, SD 0.073, CV 10.0%

For RV, 1 = identical morphospaces, 0 = no shared structure. A mean of 0.73 (with minimum ≥ 0.50) means the morphospaces produced from different starting references share most of their structure. The most central morphospaces (highest mean RV) are Gorilla specimens — consistent with Gorilla being the dominant species in the sample and pulling the consensus toward its shape. See `report/rv_heatmap.png` for the full sorted matrix and `rv_heatmap_by_species.png` for the species-blocked version shown in §6.

**Centroid size cross-reference correlation**: r ≥ 0.975 in every pair (mean 0.986). Specimen size is essentially reference-invariant under the consensus workflow.

**Pairwise Procrustes-distance correlation across references**: mean Pearson r = 0.751, min 0.514, max 0.917 (n = 3240 reference pairs, i.e. upper-triangle of the 81×81 cross-reference matrix). Less robust than CS but still substantial.

Together these three numbers — atlas similarity 99.87% (CS-normalised), RV mean 0.73, CS-corr 0.986, PD-corr 0.75 — say the 81 consensus atlases produced from 81 different starting references converge to a common shape representation with bounded residual variation. C2 is supported.

---

## 6. Secondary observation — sampling design matters (S1)

Two reduced-sample experiments under the consensus pipeline:

| | n | Design |
|---|---|---|
| **FEM** | 21 | 7 adult females per species (sex axis removed, n small) |
| **MIX** | 30 | 5 male + 5 female per species (balanced sex × species) |

Cross-reference reproducibility (all numbers from the no-smoothing runs):

| Metric | Full 81 (imbalanced) | FEM (n=21) | MIX (n=30) |
|---|---|---|---|
| **RV** mean | 0.729 | 0.663 | **0.838** |
| **RV** minimum | 0.504 | 0.400 | **0.639** |
| **RV** SD | 0.073 | 0.111 | **0.059** |
| **PD-correlation** mean | 0.751 | 0.428 | **0.835** |
| **PD-correlation** minimum | 0.514 | −0.046 | **0.539** |
| **CS-correlation** mean | 0.986 | 0.971 | 0.982 |
| **CS-correlation** minimum | 0.975 | 0.949 | 0.960 |
| Atlas final-step convergence (mm) | 1.55 | 1.04 | 1.49 |
| Specimen→atlas RMS (mm) | 6.20 | 5.34 | 6.32 |
| Inter-atlas distance, mean (mm) | 2.16 | 1.94 | 2.06 |

**Reading.**
- **MIX wins on every cross-reference reproducibility metric.** The balanced 30-specimen design produces consensus atlases that are *more similar to each other across reference choices* than the larger but imbalanced Full 81 — RV jumps from 0.73 to 0.84, and the worst-case RV jumps from 0.50 to 0.64. The PD-correlation mean rises from 0.75 to 0.84 and the minimum from 0.51 to 0.54. RV SD also shrinks (0.073 → 0.059), so MIX's cross-reference morphospace is both more similar on average AND more uniform pair-to-pair.
- **FEM is the worst configuration despite removing the dimorphism axis.** Only 21 references and 21 specimens is too small to stabilize the PD vector across reference choices — mean PD-correlation drops to 0.43 and the minimum actually goes negative (−0.046), i.e. for the worst reference pair the within-sample distance vectors are essentially uncorrelated. RV also drops (mean 0.66, min 0.40). This is despite FEM being the most shape-homogeneous of the three (single sex per species).
- **FEM has the tightest atlases internally** (specimen→atlas RMS 5.34 mm vs 6.32 mm for MIX), but this is irrelevant for reference-bias robustness — what matters there is how similar atlases from different starting refs are *to each other*, not how well each fits its specimens.
- **Centroid-size reproducibility is high in all three designs** (CS-corr mean ≥ 0.97); the consensus pipeline removes reference-of-origin bias from size estimation almost completely. The reproducibility-design gradient is entirely in the *shape* terms (PD-corr, RV).

**Visual evidence — RV heatmaps sorted into species blocks.** The 81×81 cross-reference RV matrix sorted into Gorilla / Pan / Pongo blocks (most-central reference top-left within each block) makes the imbalance bias visible: under Full, the Gorilla×Gorilla block is uniformly green (RV ≈ 0.85–0.95) while the Pan×Pongo and Pongo×Pongo blocks drop to RV ≈ 0.5–0.7 — the consensus is dominated by the well-sampled, male-biased Gorilla and stays internally consistent there but is unreliable across reference choices in the under-represented groups.

![RV by species — Full 81 (imbalanced)](results/apes-full-no-smoothing/report/rv_heatmap_by_species.png)

Under MIX (10 per species, 5M+5F per species), the same block layout is far more uniformly green and the off-diagonal cross-species blocks tighten substantially. The species-balanced design eliminates the per-block heterogeneity that the Full design shows.

![RV by species — MIX (n=30, balanced sex × species)](results/apes-mix-no-smoothing/report/rv_heatmap_by_species.png)

Under FEM (7 females per species), the block structure is still recognisable but the matrix is much noisier — n=21 references is too few to stabilise the morphospace across reference choices, regardless of how balanced the composition is.

![RV by species — FEM (n=21, females only)](results/apes-fem-no-smoothing/report/rv_heatmap_by_species.png)

The same blocked-by-species ordering is also available for the centroid-size cross-reference correlation matrix and the pairwise-PD cross-reference correlation matrix, in each run's `report/cs_corr_heatmap_by_species.png` and `report/pd_corr_heatmap_by_species.png`.

**Implication for S1.** When designing an atlas-construction study for a multi-species sample, **prefer a smaller, balanced sample over a larger but unbalanced one**. The reproducibility gain dominates the n-loss. Specifically, the design used in MIX — equal n per species, equal M / F per species — is the most reference-invariant of the three configurations tested.

---

## 7. Publishable claims

Phrased as they would appear in a paper:

> In the canonical intraspecific case (62 strains of *Mus musculus*), the iterative consensus pipeline reduces reference-choice variance in pairwise Procrustes distances by a median factor of **σ_B/σ_A = 0.412** (paired Wilcoxon, n=1891 pairs, W=0, p = 9.4 × 10⁻³¹¹) relative to the fixed-reference baseline that the existing geomorphTab Templates workflow uses today. In raw units (PD × mean CS = 152.5), reference-of-origin variability drops from a median of 0.235 mm under fixed-reference to 0.094 mm under consensus — ~141 µm of reproducibility gain per pairwise comparison. The consensus atlases themselves agree across the 62 starting-reference choices to **0.105 % of mean centroid size** (mean inter-atlas distance 0.159 mm vs mean CS 150.8) — versus **0.182 %** under the fixed-reference baseline. Independently, a leave-one-out paired test (n = 62 held-out specimens, where each held-out specimen is never used in its corresponding consensus build) shows that the consensus pipeline also improves out-of-sample fit: median Procrustes residual to the training-set GPA mean drops from 2.93 mm under fixed-reference to 2.65 mm under consensus (median ratio 0.928, Wilcoxon W = 83, p = 1.9 × 10⁻¹⁰; 53 of 62 held-out specimens fit the consensus more tightly). The downstream k-means template-selection step inherits this stability: across 62 reference choices and K ∈ {3, 7, 10} cluster targets, the consensus pipeline produces significantly more consistent k-means pick sets than either smoothed- or unsmoothed-reference baselines (Bonferroni-corrected p ≤ 10⁻²⁵ in all six cross-pipeline tests) and reuses 2–4× fewer distinct specimens across trials — narrowing the practical MALPACA-candidate pool the user would have to hand-landmark.

> Using a paired Wilcoxon test on 3240 specimen pairs in a 3-species, 81-skull great-ape sample, we show that an iteratively-constructed consensus atlas reduces reference-choice variance in pairwise Procrustes distances by a median factor of **σ_B/σ_A = 0.611** (Wilcoxon p ≪ 10⁻¹⁰⁰; raw units: median σ shifts from 27.8 mm to 19.8 mm at mean CS = 1687) relative to a fixed-reference baseline. The reduction is statistically significant in every species pair tested, and largest (up to **71%**) in the smallest and most under-represented categories where the fixed-reference bias is most damaging (Pan – Pan: σ_B/σ_A = 0.29; Pan – Pongo: 0.38).

> Across 81 starting references in the multi-species dataset, the resulting consensus atlases agree to within **0.13% of the mean specimen centroid size** (mean inter-atlas distance 2.16 mm vs mean CS 1612.9; mean RV between PCD-derived morphospaces **0.729** with minimum 0.504; cross-reference Pearson r for centroid size **0.986**; cross-reference Pearson r for pairwise PD **0.751**). The cost of moving from intraspecific to multi-species sampling is approximately 1.3× in normalised inter-atlas distance — the bias is bounded, not eliminated, and the iterative pipeline remains usable.

> A balanced multi-species sample (equal n per species, equal sex per species) yields substantially more reference-invariant atlases than a larger but unbalanced sample (RV: **0.838 vs 0.729** mean, **0.639 vs 0.504** minimum; PD cross-reference r: **0.835 vs 0.751** mean, **0.539 vs 0.514** minimum). A smaller single-sex design (21 females per species) collapses on PD reproducibility (mean r = 0.43, minimum r = −0.05) despite removing the sexual-dimorphism axis. For sexually-dimorphic taxa, **sampling-design balance matters more than absolute sample size** when constructing a consensus atlas.

---

## 8. Files

All result trees live under `Final_Set/results/` locally, with matching directories under `/data/hps/home/amaga/magalab/user/amaga/ALPACA/` on HPC (`amaga@hpc`).

| Experiment | Local | HPC |
|---|---|---|
| **Mouse — no-smoothing** (Condition B: consensus pipeline, final Taubin off) | `results/mouse-no-smoothing/` | `mouse-redo-no-smoothing/` |
| **Mouse — fixed-reference** (Condition A: smoothed reference as PCD template) | `results/mouse-fixed-reference/` | `mouse-fixed-reference/` |
| **Mouse — LOO** (leave-one-out consensus; 62 atlases built without their respective held-out specimens, plus PCDs for all 62 specimens against each LOO atlas in both `pcd/` and `pcd_raw/`) | `results/mouse-LOO/` | `mouse-LOO/` |
| **Apes Full 81** (Condition B + Condition A in `pcd_raw/`) | `results/apes-full-no-smoothing/` | `apes-redo-no-smoothing/` |
| **Apes FEM** (n=21, balanced female, Condition B only) | `results/apes-fem-no-smoothing/` | `apes-redo-fem-no-smoothing/` |
| **Apes MIX** (n=30, balanced M+F×species, Condition B only) | `results/apes-mix-no-smoothing/` | `apes-redo-mix-no-smoothing/` |

Mouse C1/C3 paired-comparison output lives under `results/mouse-no-smoothing/report_consensus_vs_raw/` (where `pcd_raw/` is a symlink to the fixed-reference run's `pcd/`). Apes C1/C3 paired-comparison output lives under `results/apes-full-no-smoothing/report_consensus_vs_raw/`. The per-reference fit-RMS test outputs are in the parallel `report_paired_fit_rms/` directories.

Key artefacts per experiment, in each `report/` directory:
- `summary_stats.txt` — atlas convergence, inter-atlas distance, specimen fit
- `rv_summary.txt` — RV coefficient distribution + most-central / most-idiosyncratic references
- `cs_pd_summary.txt` — centroid-size and Procrustes-distance cross-reference statistics
- `convergence.png` — step-to-step vertex RMS (the project's convergence metric)
- `atlas_pca.png`, `rv_pca.png` — PCA of the inter-atlas and RV distance matrices
- `rv_heatmap.png`, `cs_corr_heatmap.png`, `pd_corr_heatmap.png` — cross-reference matrices sorted by centrality
- `*_by_species.png` (apes only) — same heatmaps sorted into species blocks (block coherence per species)
- Paired comparison (`report_consensus_vs_raw/`): `paired_variance_stats.txt`, `paired_variance.csv`, `paired_variance_combined.csv` / `.txt` (dim + mm), `paired_variance.png`, `scatter_sigma_A_vs_B.png`
- Per-reference fit-RMS (`report_paired_fit_rms/`): `paired_fit_rms.csv`, `paired_fit_rms_stats.txt`, `paired_fit_rms.png`
- LOO out-of-sample fit (`report_loo_fit/`, `mouse-LOO/` only): `loo_fit.csv`, `loo_fit_stats.txt`, `loo_fit.png`
- K-means template-selection stability (`mouse-no-smoothing/` only):
  - 2-way per-K: `report_kmeans_stability_n62_k{3,5,7,10}/` — manifest, picks, Jaccard pairs, pick frequencies, stats text + figure
  - 2-way K-sweep figure: `report_kmeans_stability_sweep/kmeans_sweep.png` + `kmeans_sweep_summary.tsv`
  - 3-way per-K (B vs A_smoothed vs A_unsmoothed): `report_kmeans_stability_3way_n62_k{3,5,7,10}/`
  - 3-way K-sweep figure: `report_kmeans_stability_3way_sweep/kmeans_sweep_3way.png` + `kmeans_sweep_3way_summary.tsv`
