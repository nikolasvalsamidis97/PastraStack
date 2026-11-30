# Core-size-dependent centroid windows — 2026-11-30

**An adaptive rule improved motion recovery modestly beyond signed radius 8,
but did not consistently improve the reconstructed images.** Production code is
unchanged. No plots were generated. The complete numerical evidence is in
[adaptive-centroid-report.json](adaptive-centroid-report.json).

## Rules, inputs and separation of tuning from evaluation

The three existing moderate-atmosphere simulations each contain 1,000 128×128
exposures and four selected bright anchors. They are the original pattern, double
galaxy and ring/filament scenes from the previous reference trial. Calibrated
input images, star detections, photometric rankings, and Mean/Drizzle parameters
are unchanged. Drizzle uses pixfrac 0.8 and output scale 0.5.

For each detected star in each exposure, fit the core shape in a radius-7 window
and measure the circularized FWHM diameter:

`W = sqrt(major_axis_FWHM * minor_axis_FWHM)`

The fitted Gaussian centre is **not** used for alignment. Alignment still uses
the signed, background-subtracted centre of light in a square window. Its radius
`r` means a `(2r + 1) × (2r + 1)` window, not the output pixel scale or a display
marker. Negative background-subtracted samples are retained, as in the previous
signed-radius-8 prototype.

Each scene uses these fixed splits:

- Frames 0–99: establish the single common coordinate transform for scoring.
- Frames 100–299: tune coefficients (200 exposures).
- Frames 300–999: evaluate frozen coefficients (700 exposures).

All-stack comparisons use those 700 evaluation exposures. Lucky comparisons use
the same top 35 of those exposures in every method. Consequently these numbers
differ from the previous 900-frame motion scores and 1,000/50-frame image scores.

Synthetic motions enter scoring only. The aperture rule sees only measured
widths and image geometry. Parameter screening reuses the original measured
star correspondences and vectorized rigid fits. The selected rules are then run
through the full production matcher on all 1,000 exposures: maximum matrix
difference from screening is below 1.5e-13. All selected variants accept 1,000/1,000
frames. No core-width fits fail for the selected held-out anchors.

The implementation falls back to radius 8 if a width fit fails, clips radius to
3–16 pixels and the distance from the rounded centre to the image edge, and
rejects a centroid refinement moving more than 2 pixels. The fallback was not
needed for the reported anchor measurements. Gaussian shape fitting is a width
diagnostic; the atmospheric PSFs are not assumed exactly Gaussian.

## Radius convergence and alignment-tuned equation

The first search minimizes pooled tuning-frame motion RMS, equally weighting the
three scenes. Fixed signed radii 3–16 were examined. Tuning RMS in native pixels:

| Radius | Pooled tuning RMS |
|---:|---:|
| 3 | 0.20258 |
| 4 | 0.15783 |
| 5 | 0.12423 |
| 6 | 0.10318 |
| **7** | **0.09440** |
| 8 | 0.09895 |
| 9 | 0.11058 |
| 10 | 0.12822 |
| 11 | 0.15199 |
| 12 | 0.17969 |
| 13 | 0.21379 |
| 14 | 0.25355 |

Radii 15 and 16 fail the screening requirement that every designated tuning
anchor have a valid centroid. They are not treated as successful high-error
measurements. The tested minimum is clearly internal to the radius range.

The adaptive family is `r = round(a * W + b)`. Coarse search uses `a = 0.5…4.0`
in steps of 0.25, with `b = −2, 0, 2`. It selects `a = 1.5, b = 0`, with pooled
tuning RMS 0.095279. Local refinement uses coefficient steps of 0.025 and offset
steps of 0.25. It selects:

**`r = clip(floor(1.45 * W + 0.25 + 0.5), 3, min(16, edge_distance))`**

Its pooled tuning RMS is 0.095225, only 0.056% below the coarse rule. The extra
decimal precision is therefore not evidence of a universal physical optimum.
There are 59 coarse candidates including fixed radii and 105 local fine-grid
evaluations. The search is frozen to JSON before held-out motion/image scoring.

Observed held-out FWHM diameters span approximately 3.49–6.76 pixels. Selected
radii span 5–10 pixels; median radius is 7, with the 10th–90th percentiles 6–8
in each scene. Example radii for W = 4, 5, 6 pixels are 6, 8, 9 pixels.

### Held-out alignment results

| Scene | Current production | Signed radius 8 | Signed radius 7 | Adaptive | Adaptive gain vs radius 8 |
|---|---:|---:|---:|---:|---:|
| Original | 0.13488 | 0.09555 | 0.09446 | **0.09357** | 2.07% |
| Double galaxy | 0.13312 | 0.09693 | 0.09464 | **0.09311** | 3.93% |
| Ring/filament | 0.14110 | 0.09806 | 0.09763 | **0.09669** | 1.40% |

Pooled across 2,100 evaluation exposures: current 0.13641, radius 8 0.09685,
adaptive 0.09447 pixels. That is **30.74% less motion error than production**, but
only **2.46% less than signed radius 8**. The pooled paired bootstrap 95% interval
for the latter improvement is 1.08–3.76%. Per-scene intervals are −0.56–4.52%,
1.93–5.97%, and −0.74–3.69%. This supports a small pooled gain, not a firm gain
in every individual scene or a guarantee for other observations.

## Does the final image improve?

Each result is compared with a stack of the same noisy atmospheric exposures
using their exact injected movements. Every variant is directly resampled once
onto the common output grid. The same coordinate gauge estimated from frames
0–99 is retained for scoring the 700 evaluation frames. This measures error in
that fixed coordinate system, not image sharpness alone. Atmospheric blur is
present in the comparator; these are alignment-related errors, not total error
relative to the pre-atmosphere scene.

Percent reduction in relative L2 image error compared with signed radius 8;
**negative numbers mean worse**:

| Scene | Mean all | Mean lucky | Drizzle all | Drizzle lucky |
|---|---:|---:|---:|---:|
| Original | −13.10% | +6.32% | −14.43% | +19.15% |
| Double galaxy | −3.28% | −5.40% | −5.22% | +1.96% |
| Ring/filament | −14.94% | −40.92% | −13.46% | +0.50% |

Only 4 of 12 image comparisons improve. The geometric mean of error ratios is
1.060: approximately 6.0% worse relative to radius 8 on this measure. These are
changes in a small residual, not large losses of the object's brightness. For
example the ring/filament Mean lucky error changes from **0.699% to 0.985%** of
the known-motion image norm. Original lucky Drizzle improves from **1.449% to
1.171%**. Smaller motion RMS is not sufficient to establish better final images.

## Secondary search: choose the radius by actual stack error

To test whether the choice of objective caused the mixed result, a follow-up
search minimizes the geometric mean of tuning-stack error ratios to radius 8,
equally weighting the three scenes, two methods and all/lucky groups. It uses
only frames 100–299 and their top 10. This follow-up was motivated by the first
evaluation results, so it is an exploratory extension, not a second independent
blind experiment. Its coefficients are still fitted only to the tuning frames.

The coarse search tests 26 candidates: fixed radii 5–12 and adaptive slopes
1.0–2.25 in steps of 0.25 with offsets −2, 0, 2. Eight additional local candidates
refine the best adaptive rule with slope steps of 0.125 and offset steps of 0.5.
The selected rule is **`r = round(W + 2.5)`**, with the same clipping. It improves
the tuning objective by 12.42%. This is the best rule within this local search,
not proof of a global optimum over all equations.

Held-out motion RMS remains good: 0.09301, 0.09332, 0.09651 pixels for the three
scenes. But held-out stack-error reductions relative to radius 8 are:

| Scene | Mean all | Mean lucky | Drizzle all | Drizzle lucky |
|---|---:|---:|---:|---:|
| Original | −4.10% | +15.61% | −4.88% | +13.79% |
| Double galaxy | +5.72% | −22.07% | +0.08% | −4.66% |
| Ring/filament | −22.74% | −40.11% | −13.39% | +0.81% |

Five of 12 improve; the geometric-mean error ratio is 1.0526, or 5.26% worse.
Choosing by tuning-stack quality did not produce a consistent final-image gain.
Neither adaptive equation qualifies as an across-the-board improvement over
signed radius 8 on these simulations.

## Timing, scope and decision

Core-width measurements for 1,000 exposures take **5.88, 5.81 and 6.27 seconds**
on the M1 for the three scenes. This is additional Gaussian-shape fitting work,
not the full pipeline time. Computing all 14 signed-radius centroid candidates
takes 1.54–1.62 seconds; only one would be needed by a frozen rule. The vectorized
alignment-parameter search itself takes 0.52 seconds using those measurements.
The 26-candidate stack-objective round takes 56.46 seconds; its eight additional
candidates take 20.76 seconds. Tuning is an offline experiment, not
a proposed step to repeat for every user stack.

The adaptive idea is supported for a **small improvement in motion recovery**,
but this implementation has substantial width-estimation overhead and mixed
final-image accuracy. Do not promote it to the default from these results.
The coefficient rule was calibrated to three scenes with a narrow range of
bright-star widths and the same atmospheric model. It is not established as an
optimal equation for faint/crowded fields, other PSF shapes or other sampling.

No production files were modified. Five new analytic/prototype tests plus the
30 preceding targeted checks pass (35 total). They cover Gaussian core width,
vectorized versus individual rigid fits, aperture scaling/clipping/fallback and
the removal of a common coordinate offset without erasing exposure errors.

## Reproduction

The local numerical results and cached measurements are under
`Test_scripts/Quality_investigation/20261130_adaptive_centroid/`. Generated FITS
or plots are not needed. From the repository, with the checkout installed (or
`PYTHONPATH=src`), run:

```sh
python validation/adaptive_centroid_trial.py --trial ../Test_scripts/Reference_comparison/20261130_three_scenes --original ../Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000 --output ../Test_scripts/Quality_investigation/new_adaptive_run
python validation/adaptive_stack_objective_trial.py --trial ../Test_scripts/Reference_comparison/20261130_three_scenes --original ../Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000 --output ../Test_scripts/Quality_investigation/new_adaptive_run
```

The second script uses the first script's measured-width and centroid caches.
For fresh timings, choose a new output directory and run without other CPU-heavy
jobs. Source simulation generation is documented in the preceding reference trial.
