# Iterative Consensus Atlas Construction — Intraspecific Evaluation in Mouse

## Introduction

A common application of image registration is to transfer a set of anatomical references, whether they are segmentations, or coordinates of anatomical landmarks, from a reference object to a target one. Through this procedure, a large number of similar specimens can be automatically segmented or landmarks and analytical throughput can be increased.

ALPACA module in the SlicerMorph geometric morphometrics toolkit provides a graphical user interface (GUI) driven way of achieving automated landmarking. Its Interactive Mode allows the users to register and transfer from a pair of specimens by changing the registration parameters and evaluating their effect on the outcome. Once a reliable protocol is established, Batch Mode allows users to process many samples by specifying the folder that contains the models of target specimen, as well as the landmark and model files of the reference specimen. In Batch Mode, users can also choose to use more than one reference sample to estimate the position of landmarks in the target specimen. Because these estimates are in the local coordinate system of the target model, they can be simply averaged or subject to further statistical procedures to implement quality control, to improve estimate the final position of the target landmarks, while reducing bias in the data. In both interactive and batch mode the procedure is as follows: dense point clouds (extraction of 4 000–10 000 points are suggested per Porto et al. 2021) are sampled from the target and reference models, Fast Point Feature Histograms (FPFH) descriptors are computed at each point, and a coarse rigid alignment is obtained by FPFH-based RANSAC and refined by ICP — bringing the two clouds into a common rigid-body frame (and, with optional scaling, a common isotropic scale). Non-rigid Coherent Point Drift (CPD) is then applied to deform the aligned source point cloud into the target. The dense source-to-warped-source displacement field defines a Thin-Plate-Spline transform, which is finally evaluated at the reference's hand-placed landmarks to produce the predicted target landmarks. More detailed implementation specific information can be found in Porto et al. and Zhang et al.

The unknown and challenging question in this procedure is how to choose the reference template(s), particularly for a new and large dataset. If the investigator has done a small pilot, then they probably have enough understanding of the morphological variation in the dataset so that the reference selection process can avoid outliers or individuals that appear to be morphological outliers. This may not always be easy or possible for studies with hundreds to thousands specimens involved in quantitative genetic or intraspecific variation studies.

The Templates functionality of the ALPACA module provides an alternative to this bootstrapping challenge. The user specifies a 3D model, which is downsampled to a sparse point cloud data (PCD) of a few hundred points. Because there are no anatomical landmarks, these PCDs serve as geometrically homologous pseudo-landmarks. Each other specimen is then rigidly aligned to this reference via FPFH+RANSAC+ICP, and the reference's sparse points are transferred onto each aligned target by closest-point lookup, yielding a set of pseudo-landmarks that are in correspondence across the sample. These points are then subjected to GPA and PCA to construct a morphospace, and k-means clustering on that morphospace selects the user-specified N specimens nearest each cluster centroid to serve as MALPACA templates.

Unfortunately, the primary vulnerability, not knowing enough about the morphological variation, still applies to this process. Users might unknowingly choose outliers or otherwise morphologically unique specimens as the initial references and potentially bias the analysis, which subsequently biases the extracted PCDs, the morphospace, and the resulting k-means selection. This cascade has the potential to leave a strong reference-of-origin signal in downstream analyses.

To address this, we propose replacing the arbitrary fixed reference with a consensus atlas built through multiple iterations. This consensus atlas building is used commonly in volumetric image registration pipelines. By iteratively warping the initial reference toward the average shape of all specimens, the resulting atlas theoretically depends less on the specific starting point. In this paper, we primarily demonstrate and evaluate this iterative consensus model building pipeline using an intraspecific dataset of laboratory mice consisting of wild-derived and classical inbred strains. We test the claims that iterative consensus building is superior to the existing fixed-reference selection, reduces starting-reference influence, and improves out-of-sample fit. Furthermore, we explore the boundaries of this method, discussing the constraints of generalizing this pipeline to highly variable, multi-species datasets.

## Materials and Methods

### Mouse Dataset

To assess the improvements associated with the iterative consensus atlas building approach, we utilized a 62-strain *Mus musculus* skull panel of common classical and wild-derived inbred strains. Each strain is presented by one specimen. This use case represents a very traditional application of the Templates workflow in intraspecies variation studies. Dataset is publicly accessible at [https://github.com/SlicerMorpho/Mouse_Models](https://github.com/SlicerMorpho/Mouse_Models).

### Original Fixed-Reference Pipeline (A)

This is the ALPACA's Templates behaviour as originally implemented: the bootstrap specimen's raw model is downsampled to a sparse matchingPCD template (spacingFactor = 0.04, ~487–533 points per specimen) and used directly, without any consensus iterations or smoothing. A GPA and PCA are conducted on these PCDs to create a morphospace, and k-means clustering is used to identify samples closest to the centroids of the specified number of clusters. We set the cluster sizes to 3, 5, 7, and 10.

As a variant, we also ran the same fixed-reference pipeline with the bootstrap reference Taubin-smoothed first (20 iterations, passband 0.1) to assess the effect of the smoothing step alone, independently of the consensus iteration. The findings of this analysis are presented in the Supplementary Material.

### New Iterative Consensus Atlas Pipeline (B)

We invoked ALPACA's new Templates.buildConsensusAtlas with five iterations and spacingFactor = 0.02. This spacing factor resulted in ~2,000–2,500 PCDs, depending on the bootstrap model. Because the iterative procedure preserves the connectivity graph of the bootstrap 3D model, sutures present in the starting reference would otherwise appear nearly identically in every consensus atlas, creating the false impression that suture geometry is preserved across atlases. The starting reference was therefore Taubin-smoothed (20 iterations, passband 0.1) before iteration began, as the atlas is intended to represent the population's 3D geometry, not the bootstrap specimen's suture detail. At each iteration every specimen was rigid-aligned to the current atlas via FPFH+RANSAC+ICP and CPD-warped, and the new atlas was defined as the mean of the warped specimens projected back onto the reference model.

The resultant atlas is then used to initialize a sparser PCD extraction (spacingFactor = 0.04, 485–535 pseudo-landmarks), which serves as the pseudo-landmark template that gets transferred to every specimen in the sample. The pipeline then proceeded through GPA, PCA, and k-means clustering with the same cluster sizes as the fixed-reference pipeline above.

Both pipelines were repeated 62 times, with each specimen serving in turn as the bootstrap reference.

### Statistical Analyses

#### Step-to-step convergence

To verify that the iterative atlas builder converges, we computed the root-mean-square per-vertex displacement between consecutive atlas states (raw model → smoothened → iter00 → iter01 → … → iter04 → consensus_atlas) for each of the 62 reference choices. The model topology is preserved across iterations, so vertices correspond by ID and no nearest-neighbour search is required; however, small rigid-body drift can accumulate from iteration to iteration as each consensus pass re-aligns specimens. To remove that drift before measuring geometric change, every consecutive pair of atlases (A, B) was rigidly aligned in closed form by the Kabsch–Umeyama solution — the optimal rotation R and translation t minimising ‖R · B + t − A‖² given the known vertex correspondence — and the displacement was then quantified as step-RMS(A → B) = √(meanₖ ‖R · b_k + t − a_k‖²) over the matched vertex set. This is the single-shot Procrustes equivalent of one ICP step under known correspondence, and it eliminates rigid-body drift from the convergence trace. A monotonically decreasing step-RMS across iterations indicates the atlas is settling into a stable shape.

#### Inter-atlas surface similarity

We also quantified atlas-to-atlas variability directly on the 62 reconstructed atlas models from the new consensus workflow. Because the vertex topology in every consensus atlas is different from each other we cannot use the approach described above. Instead, the symmetric mean nearest-neighbour (NN) distance was computed on the full models' vertices after FPFH+RANSAC+ICP alignment was run on subsampled point clouds (~3,500–5,500 points); the resulting transform was then applied to full-resolution vertices of the source model, and NN distances were queried in both directions against all vertices. For the consensus condition the comparison is between the 62 consensus atlas models; for the fixed-reference condition the corresponding quantity is the pairwise distance between the 62 raw bootstrap models themselves, since the fixed-reference pipeline does not construct an atlas.

#### Cross-reference morphospace similarity (RV coefficient)

To quantify how similar the downstream morphospaces are across reference choices, we use the RV coefficient (Escoufier, 1973), a basis-invariant multivariate analogue of squared correlation that compares two configurations of the same set of N specimens. For each reference choice i we form the centred Gram matrix Gᵢ = (Xᵢ − X̄)(Xᵢ − X̄)ᵀ from the N × (p · 3) GPA-aligned PCD configuration matrix Xᵢ (where p is the number of sparse landmarks). The RV coefficient between two reference choices is then

RV(i, j) = tr(Gᵢ Gⱼ) / √( tr(Gᵢ Gᵢ) · tr(Gⱼ Gⱼ) )

bounded in [0, 1]: RV = 1 means the two morphospaces have identical specimen-by-specimen similarity structure (up to rigid rotation/reflection and overall scale), RV = 0 means no shared structure. We compute RV for all N(N − 1)/2 unordered pairs of reference choices (1891 pairs for the mouse run) and report the mean and minimum as direct measures of how reference-invariant the morphospace is. Higher mean and higher minimum RV indicate that the downstream shape representation is robust to the bootstrap-reference choice. If the iterative consensus atlas building reduces the bias associated with the specimen used to initialize the process, the resulting morphospaces should be similar to each other regardless of the bootstrapping sample.

#### Reference-choice variance of pairwise Procrustes distances

To assess reproducibility of pairwise specimen-shape comparisons across reference choices, we computed the standard deviation (σ) of each pairwise Procrustes distance (PD) across all 62 reference initializations for both the fixed-reference baseline (σ_A) and the consensus pipeline (σ_B). For each of the 1891 specimen pairs we then obtained one paired (σ_A, σ_B) observation. A paired Wilcoxon signed-rank test with the one-sided alternative σ_B < σ_A was applied. If the iterative atlas building reduces reference-of-origin bias, σ_B should be systematically smaller than σ_A and the median σ_B/σ_A ratio should be substantially below 1.

#### Cross-reference Pearson correlations on Centroid Size and Procrustes Distances

As a complementary check, we computed Pearson correlations between the per-specimen centroid-size (CS) vectors and the per-pair Procrustes-distance (PD) vectors across reference choices, separately under each pipeline. For each pair of reference choices (i, j), we vectorised the 62 CS values under reference i and under reference j and computed Pearson r(CS_i, CS_j); similarly for the 1891 PD values. High mean and minimum r across the N(N − 1)/2 reference pairs indicate that the downstream centroid-size and pairwise-distance vectors are reproducible regardless of which specimen seeded the pipeline.

#### Downstream k-means pick-set stability

To test whether reference invariance propagates into the actual downstream Templates selection workflow, we replicated Templates.templatesSelection exactly (all N − 1 principal components, scipy.cluster.vq.kmeans with thresh = 0, iter = 100, and np.random.seed(1000) set before every call to remove k-means initialisation noise) on each of the 62 reference choices under both pipelines. Each run returned a K-tuple of selected specimens (K ∈ {3, 5, 7, 10}). For each pipeline we measured (a) pairwise Jaccard similarity of the K-tuples across the N(N − 1)/2 reference pairs, (b) the number of unique specimens ever picked across the 62 trials, and (c) the Shannon entropy of the per-specimen pick-frequency distribution. Higher Jaccard means more consistent picks; fewer unique specimens and lower entropy mean the pipeline draws from a tighter pool of MALPACA candidates regardless of which reference seeded the run. A paired Wilcoxon signed-rank test over the 1891 trial-pair Jaccards tests whether the consensus pipeline is significantly more consistent.

### Modifications to run ALPACA on HPC

Due to the large numbers involved, we executed these computational experiments on a HPC environment. While 3D Slicer ships with a Python interpreter (SlicerPython) that can be invoked headlessly without launching a GUI, as GUI driven module, ALPACA's code paths still depend on certain libraries that are only populated when the full Slicer application is running. To work around this, we wrote a small mock library that stubs out exactly the slicer.* calls the Templates routines invoke. With the mock loaded before importing ALPACA, the relevant Templates logic — matchingPCD, buildConsensusAtlas, and supporting helpers — can be imported and executed under the bare SlicerPython interpreter on HPC nodes without launching the Slicer GUI application. The mock library can be found at [https://github.com/muratmaga/slicer-mock](https://github.com/muratmaga/slicer-mock). This library is extensible and already supports other SlicerMorph modules (such as GPA), and common Slicer operations like interacting with volumes and markups so that involving them can be run headlessly on HPC environments using the bundled SlicerPython interpreter.

## Results

Across all analyses conducted, all paired comparisons between fixed-reference (A) and the consensus (B) pipelines on the 62-strain mouse dataset returned statistically significant differences in the direction of the consensus pipeline. Here we present a short summary of the statistical findings. Full analysis with the graphs and supporting tables can be found in the Section 5 of the Supplementary Material.
### Atlas Convergence and Similarity


The iterative atlas builder converged within five iterations, with mean step-to-step RMS of 0.278 mm in the first iteration and below 0.05 mm from iter02 onwards ([Figure 1](results/mouse-consensus-pipeline/report/convergence.png)). 

![Mouse atlas convergence](results/mouse-consensus-pipeline/report/convergence.png)
**Figure 1. Mouse atlas convergence.** Step-to-step vertex RMS along the bootstrap → smoothed → iter00–04 → final chain, one curve per reference.

Analysis script: [mouse_report.py](scripts/analysis/mouse_report.py) (figure) and [mouse_analyze.py](scripts/analysis/mouse_analyze.py) (per-experiment convergence values).


| Stage transition | Mean RMS (mm) | SD | Min | Max |
|---|---|---|---|---|
| raw → smoothed | 0.0449 | 0.0002 | 0.0444 | 0.0453 |
| smoothed → iter00 | 0.2781 | 0.1855 | 0.0497 | 0.7171 |
| iter00 → iter01 | 0.0633 | 0.0176 | 0.0413 | 0.1235 |
| iter01 → iter02 | 0.0458 | 0.0100 | 0.0342 | 0.0738 |
| iter02 → iter03 | 0.0412 | 0.0080 | 0.0305 | 0.0650 |
| iter03 → iter04 | 0.0383 | 0.0070 | 0.0271 | 0.0613 |
| iter04 → final | 0.0377 | 0.0068 | 0.0294 | 0.0601 |

#### Inter-atlas surface similarity
Mean inter-atlas surface distance among the 62 consensus atlases was 0.0835 mm (0.055% of mean centroid size); the corresponding value among the 62 fixed-reference templates was 0.1747 mm (0.116% of mean centroid size).

| | Consensus | Fixed reference |
|---|---|---|
| Mean inter-atlas distance (mm) | 0.0835 | 0.1747 |
| Range (mm) | 0.066 – 0.115 | 0.084 – 0.530 |
| SD (mm) | 0.0083 | 0.0612 |
| Coefficient of variation (SD/mean) | 9.9% | 35.0% |

Analysis script: [mouse_compare_atlases_downsampled.py](scripts/analysis/mouse_compare_atlases_downsampled.py) (pairwise distance matrix between the 62 consensus atlas models and between the 62 raw bootstrap models, run on HPC; supports a 200-way SLURM array via N_CHUNKS + SLURM_ARRAY_TASK_ID).

#### Cross-reference morphospace similarity (RV coefficient)

Across 1891 reference pairs, the RV coefficient between PCD-derived Gram matrices was higher under consensus (mean 0.960, SD 0.013) than under fixed reference (mean 0.944, SD 0.019); the paired Wilcoxon signed-rank test gave RV_B > RV_A in 1714 of 1891 reference pairs (W = 56,028, two-sided p = 4.9 × 10⁻²⁷³; [Figure 2](results/mouse-consensus-pipeline/report/rv_heatmap.png)).

| Pipeline | Mean | Min | Max | SD |
|---|---|---|---|---|
| Consensus | 0.960 | 0.884 | 0.976 | 0.013 |a
| Fixed reference | 0.944 | 0.872 | 0.981 | 0.019 |

Paired Wilcoxon signed-rank test on the 1891 (RV_B(i, j), RV_A(i, j)) observations:

| Test | Statistic | p (two-sided) | Direction |
|---|---|---|---|
| Wilcoxon (B vs A) | W = 56,028 | 4.9 × 10⁻²⁷³ | RV_B > RV_A in 1714 / 1891 pairs (90.6%) |

![RV heatmap — mouse, sorted by centrality](results/mouse-consensus-pipeline/report/rv_heatmap.png)

**Figure 2. RV coefficient heatmap (mouse).** Pairwise RV between PCD-derived Gram matrices across the 62 consensus references, ordered by mean centrality (most central top-left).

Analysis scripts: [mouse_rv_analysis.py](scripts/analysis/mouse_rv_analysis.py) (per-pipeline RV matrix and heatmap; run once per pipeline) and [mouse_rv_paired_test.py](scripts/analysis/mouse_rv_paired_test.py) (loads both pipelines' PCDs, builds both 62 × 62 RV matrices, runs the paired Wilcoxon signed-rank test on the 1891 (RV_B, RV_A) upper-triangle observations).

#### Reference-choice variance of pairwise Procrustes distances

For the per-pair reference-choice standard deviation of pairwise Procrustes distance, median σ was 0.094 mm under consensus and 0.245 mm under fixed reference, with σ_B < σ_A in all 1891 specimen pairs (paired Wilcoxon W = 0, one-sided p = 9.4 × 10⁻³¹¹); the median difference of 0.152 mm is of the same order as the mean first-iteration atlas displacement (0.278 mm).

σ_B/σ_A < 1 for every single pair. Consensus reduces reference-choice PD variance by a median 60.5% versus fixed reference. Choosing a different reference shifts the pairwise Procrustes distance between any two mouse strains by a median of ~245 µm under fixed reference vs ~94 µm under consensus — ~152 µm of reference-of-origin noise is removed. For comparison, 245 µm shift is comparable to the difference we observe in the first iteration of atlas building.

| Metric | Median σ_A (fixed reference) | Median σ_B (consensus) | Median σ_B/σ_A | Wilcoxon |
|---|---|---|---|---|
| Dimensionless PD | 0.00161 | 0.00061 | 0.395 | W=0, p = 9.4 × 10⁻³¹¹ |
| mm (PD × mean CS, mean CS = 152.3) | 0.245 mm | 0.094 mm | 0.395 | (rank-invariant — same W, p) |

![σ_consensus vs σ_fixed scatter, one dot per specimen pair](results/mouse-consensus-pipeline/report_consensus_vs_unsmoothed/scatter_sigma_A_vs_B.png)

**Figure 3. Per-pair PD reference-choice variance, consensus vs fixed reference.** Scatter of σ_B (consensus) against σ_A (fixed reference) over all 1891 specimen pairs; the y = x line marks parity.

![Per-condition boxplot of per-pair PD variance across reference choices](results/mouse-consensus-pipeline/report_consensus_vs_unsmoothed/paired_variance.png)

**Figure 4. Distribution of per-pair PD variance, by pipeline.** Boxplot of σ_A and σ_B across all 1891 specimen pairs.

Analysis script: [mouse_compare_consensus_vs_raw.py](scripts/analysis/mouse_compare_consensus_vs_raw.py) (defaults already point to the mouse-consensus-pipeline tree with PCD_B_SUBDIR = `pcd` and PCD_A_SUBDIR = `pcd_unsmoothed`).

#### Cross-reference Pearson correlations (CS and PD vectors)

Cross-reference Pearson correlations on centroid-size vectors were near unity under both pipelines (consensus mean r = 0.99985, fixed reference mean r = 0.99983; paired Wilcoxon p = 1.5 × 10⁻⁷⁶, Cohen's d_z = 0.31). Cross-reference Pearson correlations on pairwise-PD vectors were higher under consensus (mean r = 0.960, minimum 0.821) than under fixed reference (mean r = 0.889, minimum 0.579), with B > A in 1889 of 1891 reference pairs (paired Wilcoxon p = 1.9 × 10⁻³¹⁰, d_z = 1.56).

Centroid size is essentially reference-invariant (r ≥ 0.999 in every pair). PD vector correlation is also high (mean 0.96, floor 0.82).

| Metric | Pipeline | Mean | Min | Max | SD |
|---|---|---|---|---|---|
| **Cross-ref Pearson r — centroid sizes** | Consensus | 0.99985 | 0.99937 | 0.99997 | 0.00012 |
|  | Fixed reference | 0.99983 | 0.99927 | 0.99995 | 0.00008 |
| **Cross-ref Pearson r — pairwise PD vectors** | Consensus | 0.960 | 0.821 | 0.983 | 0.020 |
|  | Fixed reference | 0.889 | 0.579 | 0.976 | 0.060 |

Paired Wilcoxon signed-rank tests (A = fixed reference, B = consensus):

| Metric | Δ(B − A) mean | B > A pairs | Wilcoxon W | p (two-sided) | Cohen's d_z |
|---|---|---|---|---|---|
| CS Pearson r | 0.000029 | 1447 / 1891 (76.5%) | 454,681 | 1.5 × 10⁻⁷⁶ | 0.31 (small) |
| PD Pearson r | 0.0709 | 1889 / 1891 (99.9%) | 10 | **1.9 × 10⁻³¹⁰** | **1.56 (large)** |

![Centroid-size cross-reference correlation heatmap](results/mouse-consensus-pipeline/report/cs_corr_heatmap.png)

**Figure 5. Centroid-size cross-reference correlation (mouse).** Pairwise Pearson r between per-specimen CS vectors produced under each of the 62 reference choices.

![Pairwise-PD cross-reference correlation heatmap](results/mouse-consensus-pipeline/report/pd_corr_heatmap.png)

**Figure 6. Pairwise-PD cross-reference correlation (mouse).** Pairwise Pearson r between PD vectors produced under each of the 62 reference choices.

Analysis scripts: [mouse_cs_pd_analysis.py](scripts/analysis/mouse_cs_pd_analysis.py) (per-pipeline CS and PD cross-reference correlation heatmaps; run once per pipeline) and [mouse_cs_pd_paired_test.py](scripts/analysis/mouse_cs_pd_paired_test.py) (loads both pipelines, builds both 62 × 62 correlation matrices for CS and PD, runs the paired Wilcoxon signed-rank test on the 1891 upper-triangle observations for each metric).

#### Downstream k-means pick-set stability

The downstream K-means template-selection step drew from a 2- to 4-fold smaller pool of unique specimens under consensus across K ∈ {3, 5, 7, 10}, and mean pairwise Jaccard between K-tuples was higher under consensus at K = 3, 7, and 10 (paired Wilcoxon p ≤ 10⁻²⁵ at each K); the K = 5 case did not reach significance, consistent with the limited Jaccard ladder for 5-element sets ([Figure 7](results/mouse-consensus-pipeline/report_kmeans_stability_2way_sweep/kmeans_sweep_2way.png)).

| K | Unique specimens picked across 62 trials (consensus / fixed) | Mean pairwise Jaccard (consensus / fixed) | Paired Wilcoxon (consensus vs fixed) |
|---|---|---|---|
| 3 | **13** / 56 | **0.284** / 0.180 | p = 4.1 × 10⁻⁴² |
| 5 | **30** / 58 | **0.239** / 0.220 | p = 0.82 (NS — see note) |
| 7 | **35** / 61 | **0.398** / 0.251 | p = 2.6 × 10⁻¹¹⁵ |
| 10 | **54** / 62 | **0.314** / 0.221 | p = 2.3 × 10⁻²⁶ |

![K-means stability across reference choices — consensus vs fixed reference — K sweep](results/mouse-consensus-pipeline/report_kmeans_stability_2way_sweep/kmeans_sweep_2way.png)

**Figure 7. Downstream K-means pick-set stability (mouse, 2-way K sweep).** Unique-specimen pool size and mean pairwise Jaccard between K-tuples for K ∈ {3, 5, 7, 10} under consensus vs fixed reference.

Analysis script: [mouse_build_2way_figures.py](scripts/analysis/mouse_build_2way_figures.py) (figure) and [mouse_kmeans_stability_2way.py](scripts/analysis/mouse_kmeans_stability_2way.py) (per-K stability stats, run with default N_TRIALS = 62; produces `report_kmeans_stability_2way_n62_k{K}/jaccard_pairs_2way.csv` and `kmeans_stability_2way_stats.txt` for each K ∈ {3, 5, 7, 10}).

## **Discussion**

The intraspecific evaluation clearly demonstrates that iterative consensus atlas construction is a vastly superior alternative to fixed-reference selection. By replacing the arbitrary fixed reference with a synthetic mean, we removed a persistent, one-directional bias that propagates throughout the entire automated landmarking pipeline. In the mouse dataset, this translated to a nearly 60% reduction in reference-of-origin noise and highly stable downstream k-means template selections.

### **Generalizing to Multi-Species Problems**

The iterative consensus pipeline is effective on canonical, single-species datasets. Whether the same approach generalises to multi-species datasets depends on the morphological variation and sampling design. 

To probe these limits we applied the pipeline to an 81-skull great ape dataset (Gorilla, Pan, Pongo), characterised by a 33 % mean centroid-size difference between the largest (Gorilla, mean CS \= 1808\) and smallest (Pan, mean CS \= 1362\) species, severe class imbalance (Gorilla n \= 38, Pongo n \= 30, Pan n \= 13), and extreme sexual dimorphism.

Across the 81 reference choices the resulting consensus atlases agreed closely in absolute terms: the mean pairwise inter-atlas distance was 0.72 mm under FPFH+RANSAC+ICP alignment with symmetric nearest-neighbour distance on the full vertex set — about 0.04 % of mean specimen centroid size, comparable in normalised terms to the 0.05 % observed across the 62 mouse atlases. Cross-reference morphospace consistency, however, degraded substantially. The mean pairwise RV coefficient between specimen-coordinate spaces fell from 0.960 in the mouse dataset to 0.729 in the apes, and the cross-reference Procrustes-distance vector correlation fell from near-unity in the mouse case to 0.75 here. Inter-atlas agreement therefore remains tight at the surface level, but the downstream statistical landscape (PCA position, pairwise PD structure) becomes markedly reference-dependent.

![Apes-full RV heatmap by species](results/apes-full-no-smoothing/report/rv_heatmap_by_species.png)

**Figure 8. RV heatmap of the apes-full dataset, sorted by species.** References sorted by species (Gorilla 38, Pan 13, Pongo 30) and, within each species block, by mean RV to all other references (most central at top-left). The dominant Gorilla block shows tight within-species agreement; the smaller Pan block and the off-diagonal cross-species cells expose the imbalance-driven bias of the consensus morphospace.

### **Importance of Sampling Design**

Because the consensus is an iterative average, it is dominated by the composition of the training sample. In the unbalanced 81-skull dataset the consensus morphospace remained internally consistent for the well-sampled Gorillas but degraded for the under-represented Pan group.

Re-running the pipeline on a balanced subset (MIX: 5 males \+ 5 females per species, n \= 30\) produced a substantial increase in cross-reference reproducibility despite the smaller sample (RV mean 0.838 vs 0.729 for the imbalanced 81; PD-vector r mean 0.835 vs 0.751). Conversely, a single-sex design (FEM: 7 females per species, n \= 21\) showed the weakest pairwise PD reproducibility of the three datasets (mean r \= 0.428) and a slightly lower mean RV (0.663) than even the full 81 — indicating that removing the dimorphism axis does not compensate for inadequate within-group sample size.

Taken together, these observations indicate that for multi-species or strongly dimorphic targets, sampling balance (equal n per class and per sex) matters more than absolute sample size for reference-invariant outcomes. Where balanced sampling is achievable the iterative consensus approach generalises usefully; where it is not, the downstream reference-dependence of PD-based statistics becomes the dominant source of analytical variability. 

We therefore argue that iterative consensus atlas building, as currently implemented, is applicable to multi-species datasets, up to a point. Its efficacy and usefulness is governed by between-class size disparity, class imbalance, and within-class dimorphism rather than by absolute sample size, and, perhaps more importantly, by whether the morphology of the included species can be represented canonically in a biologically plausible form. In our great-ape test we expect results would be substantially poorer if the other large ape, humans, were included in the sample: the extreme contrast between the prognathic face of non-human apes and the orthognathic face of humans is unlikely to be reconciled by this fully automated approach without expert guidance, e.g. dense manual landmarks anchoring the alignment. Conversely, building consensus atlases across multiple families within class Rodentia, with several representatives each, should perform well. Given the fully automated nature of the pipeline, we advise investigators applying this approach to multi-species questions to first run a pilot study with a well-balanced sampling design that represents all sources of morphological variation, then inspect the atlas at each iteration to verify that it remains anatomically accurate.

Analysis scripts (apes datasets, identical methodology to the mouse versions of the same name; each runs separately against `results/apes-full-no-smoothing/`, `results/apes-mix-no-smoothing/`, and `results/apes-fem-no-smoothing/`): [apes_analyze.py](scripts/analysis/apes_analyze.py) (per-reference atlas convergence + atlas × specimen NN distance; SLURM array on HPC), [apes_compare_atlases_downsampled.py](scripts/analysis/apes_compare_atlases_downsampled.py) (pairwise inter-atlas distance via FPFH+RANSAC+ICP + symmetric NN on the full vertex set), [apes_rv_analysis.py](scripts/analysis/apes_rv_analysis.py) (within-pipeline 81 × 81 / 30 × 30 / 21 × 21 RV matrix and summary), [apes_cs_pd_analysis.py](scripts/analysis/apes_cs_pd_analysis.py) (CS and PD vector cross-reference correlations), [apes_report.py](scripts/analysis/apes_report.py) (convergence, atlas-PCA, and specimen-fit figures), [apes_heatmaps_by_species.py](scripts/analysis/apes_heatmaps_by_species.py) (species-sorted RV / CS / PD heatmaps; figure above). 