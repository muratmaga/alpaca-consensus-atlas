# Supplementary note: smoothed vs unsmoothed fixed reference

## To smooth or not to smooth

The fixed-reference (A) workflow can be run with either the raw bootstrap PLY or its Taubin-smoothed counterpart (20 iterations, passband 0.1) as the `matchingPCD` template. The main paper reports the raw (unsmoothed) variant because it corresponds to the existing Templates production behaviour. We did not separately report the smoothed-fixed-reference variant because three observations show the smoothing step has a negligible effect on the outcome of the fixed-reference pipeline.

**1. The smoothing displacement is much smaller than inter-specimen variation.** Across the 62 mouse models, Taubin smoothing with the stated parameters produces a mean per-vertex displacement of 0.045 mm (SD 0.0002 mm; CV 0.4%). This is a near-constant high-frequency surface correction on the order of 45 µm. The pairwise inter-specimen geometric distance under FPFH+RANSAC+ICP alignment between the 62 raw bootstrap models is 0.084–0.530 mm with mean 0.175 mm — roughly four times the smoothing scale, with the model-to-model differences spanning the full mm range.

**2. The downstream sparse template operates at a much coarser scale.** PCD extraction uses spacingFactor = 0.04, yielding ~500 points per specimen with mean inter-point spacing roughly two orders of magnitude larger than the smoothing displacement. FPFH descriptors are computed with a 5 mm search radius. The high-frequency surface noise that Taubin removes is well below the spatial resolution at which the matching operates and therefore does not enter the geometry that drives the registration.

**3. The empirical numbers are nearly identical.** A direct comparison of the two variants on the same metrics reported in §Results gives:

| Metric | Unsmoothed (raw) fixed reference | Smoothed fixed reference |
|---|---|---|
| Mean RV across reference pairs | 0.944 | 0.944 |
| Mean cross-ref Pearson r — CS | 0.99983 | 0.99983 |
| Mean cross-ref Pearson r — PD | 0.889 | 0.905 |
| Median σ_A (pairwise PD, mm) | 0.245 | (within rounding of unsmoothed) |

The two variants agree on RV and CS correlation. The PD correlation is marginally higher under smoothing (~2% absolute), as expected — removing high-frequency surface noise from the template makes the projected pseudo-landmarks slightly more reproducible. But the smoothed-variant value (0.905) remains far below the consensus value (0.960), so the consensus-vs-fixed-reference contrast is unchanged in direction or order of magnitude regardless of which variant of A is used.

In short: Taubin smoothing removes a ~45 µm surface signal from a procedure whose effective resolution is on the order of millimetres. The smoothed and unsmoothed fixed-reference pipelines therefore behave nearly identically, and the conclusions of the main paper are insensitive to that choice.
