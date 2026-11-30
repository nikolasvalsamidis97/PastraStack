# Image quality and processing-time investigation — 2026-11-30

The worthwhile speed opportunity is eliminating repeated work: the combined
prototypes reduced runtime by 23–30% while preserving the checked outputs exactly.
A wider signed centroid reduced alignment error by 27–30%, but the visual changes
are small and it did not pass every predeclared image-error criterion. The
multiple-exposure reference produced no meaningful sharpness, contrast or noise
benefit in these simulations. **Production code and defaults remain unchanged.**

![Measured summary](quality-optimization-summary.png)

Full measurements, timings and equivalence flags are in
[quality-optimization-report.json](quality-optimization-report.json).

## Experiment and comparison controls

Three scenes (original complex pattern, double galaxy, ring/filament), each with
1,000 128×128 exposures, use the moderate atmospheric simulation documented in
[the previous trial](MULTIFRAME_REFERENCE_TRIAL.md). Seeds are 20261130–20261132.
All have four designated bright anchors, variable atmospheric PSFs, small rotations
and translations, photon/read noise, and known detector calibration.

Tests cover Mean at native sampling and Drizzle with pixfrac 0.8/output scale 0.5,
both all 1,000 frames and the fixed best 50 (5%). Frame selections, detection
settings and source flux measurements are held fixed across centroid comparisons.
No exposure was rejected by any tested estimator.

The first 100 exposures determine a single nuisance coordinate transformation;
motion accuracy is scored on the remaining 900. This removes the arbitrary
reference-frame origin/orientation without fitting away individual frame errors.
Known motions enter evaluation only. Each stack is resampled once directly from
the same calibrated exposures onto a common grid. The comparator uses the exact
injected motions, the same exposure selection and the same resampling algorithm.
It retains atmosphere and noise; it is not the sharp pre-atmosphere truth.

Display stretches are fixed within each comparison. Measurements use physical
coordinates and counts per native-pixel area. Gaussian widths are descriptive
fits, not a claim that atmospheric PSFs are Gaussian. Background texture is
measured after removing a plane in four fixed patches; faint residual scene signal
can contribute, so it is not a pure detector-noise measurement.

## Multiple-exposure reference: local quality

Across 12 stack comparisons and 48 measured stars, the maximum single-versus-multi
change was:

| Measurement | Maximum absolute change |
|---|---:|
| Moment-based star FWHM | 0.0011% |
| Ellipticity | 0.00000164 |
| Sampled star peak | 0.0017% |
| Ring/filament/arm contrast | 0.00013% |
| Detrended background RMS | 0.0019% |
| Background lag correlation | 0.000021 |

These differences do not support a meaningful contrast or sharpness improvement.
An additional 32-frame reference build plus rematching all exposures costs
1.73–2.48 s if catalogues are retained, or 3.60–4.35 s if sources are detected again.
Those are measured extra-pass costs, not an integrated production benchmark.
The reference coadd itself takes approximately 0.033 s.

## Centroid alternatives

The current estimator clips negative background-subtracted values in its 5-pixel
radius window. Alternatives keep signed values at radius 5 or 8, or fit an
elliptical Gaussian in a radius-7 window. Signed values avoid treating negative
noise fluctuations differently from positive ones. Wider windows also include
more of an asymmetric PSF, but can admit neighbouring sources and background.

Held-out alignment RMS, in native pixels (lower is better):

| Scene | Current | Signed radius 5 | Signed radius 8 | Gaussian |
|---|---:|---:|---:|---:|
| Original | 0.1361 | 0.1229 | **0.0959** | 0.1790 |
| Double galaxy | 0.1325 | 0.1210 | **0.0973** | 0.1696 |
| Ring/filament | 0.1413 | 0.1287 | **0.0987** | 0.1829 |

Signed radius 8 improves alignment RMS by 29.5%, 26.5% and 30.2%. Paired 95%
bootstrap intervals are respectively 26.3–32.5%, 23.3–29.8% and 27.0–33.2%.
These intervals quantify variation within these simulated sequences, not
uncertainty across real instruments or observing conditions.

Individual star-position RMS also improves: 0.1623→0.1506, 0.1638→0.1507 and
0.1679→0.1539 pixels, respectively (3,600 held-out star measurements per scene,
none missing). This is a different statistic from the fitted frame alignment.

The narrower signed estimator improves motion RMS by only 9–10% and has mixed
stack-error results. Gaussian fitting worsens motion RMS by 28–32%, despite
slightly narrower fitted cores in the final image.

### How much does the image improve?

Relative L2 error against the known-motion stack, expressed as percentages;
each entry is current → signed radius 8:

| Scene | Mean, all | Mean, lucky | Drizzle, all | Drizzle, lucky |
|---|---:|---:|---:|---:|
| Original | 0.453→0.208 | 0.726→0.597 | 0.772→0.366 | 1.260→1.162 |
| Double galaxy | 0.430→0.162 | 0.684→0.534 | 0.639→0.328 | 1.131→1.083 |
| Ring/filament | 0.917→0.278 | 1.469→0.578 | 1.085→0.416 | 1.888→1.209 |

The alignment-related image-error reduction is 4–70% depending on scene and group.
This reduces an already small component of total error; it does **not** mean
4–70% removal of atmospheric blur or a comparably dramatic visual improvement.

For all-frame stacks, scene-median Gaussian core widths increase by 0.23–0.31%
and sampled peaks decrease by 0.62–0.72%. Moment widths increase by about 0.08–0.09%.
Feature contrast changes by −0.71% to −0.02%, while moving closer to the known-motion
contrast. The largest absolute aperture-flux discrepancy versus known-motion
stars is below 0.06% for signed radius 8 across these all-frame comparisons.
Thus the accuracy gain is not an increase in apparent contrast.

Background RMS changes by −1.79% to +2.11% in all-frame stacks, and one-native-pixel
lag correlation changes by at most 0.0069. There is no consistent noise-reduction
benefit. Mean and half-scale Drizzle have different noise sampling, so their raw
pixel RMS values should not be read as a direct signal-to-noise ranking.

Before the full run, promotion required at least 10% motion-RMS improvement,
a positive paired confidence interval, no additional rejections, and at least 5%
stack-error reduction for all four combinations in all three scenes. Signed
radius 8 passes the original and ring scenes, but the double-galaxy lucky Drizzle
gain is **4.17%**, below the 5% gate. Therefore it does not pass the full promotion
criterion. None of the alternatives is promoted to the default.

## Processing time and optimization

Measured on Apple M1, 8 GB RAM, native arm64 Python 3.13. Runs were sequential
with warm OS file caches. Full pipeline timings include calibration, reference,
alignment/ranking, resampling, writing the aligned cache and saved 5%/100% stacks.
Simulation generation and plotting are excluded. These are small 128×128 frames,
not a promise for large detector cubes.

Two validation-only optimizations were tested:

1. Reuse rigid-fit refinement results when ordered matched-star pairs recur.
   This preserves the input and floating-point summation order. It reduces repeated
   fitting, rather than skipping possible matches.
2. Reuse background/noise statistics already calculated during source detection
   when measuring each accepted exposure's core quality. The current path computes
   those statistics again.

Combined full pipeline seconds per 1,000 exposures:

| Scene | Mean current → prototype | Reduction | Drizzle current → prototype | Reduction |
|---|---:|---:|---:|---:|
| Original | 7.56→5.57 | 26.2% | 9.47→7.14 | 24.6% |
| Double galaxy | 6.81→4.78 | 29.9% | 8.37→6.44 | 23.1% |
| Ring/filament | 7.50→5.56 | 25.9% | 9.53→7.21 | 24.3% |

These are single paired warm-cache measurements except ring Drizzle, for which
the table uses medians of three samples. Its first baseline was unusually slow
(10.92 s); the two extra baselines were 9.53 and 9.16 s. Every sample is retained
in the JSON. Timing variability remains; do not interpret hundredths of a second
as stable differences.

All checked accepted flags, ranked indices, transformation matrices, all/lucky
image pixels, output origin and all-stack weights are bit-for-bit identical.
Matcher-only checks additionally cover all 3,000 catalogues, plus randomized
missing-source/outlier cases. Header timestamps and every metadata field are not
part of the equivalence claim. A separate rejected-exposure test checks that
background reuse stays associated with the correct frames.

Matcher memoization alone saves approximately 4–9% of full pipeline time in this
trial. A separate profile finds 60,000 rigid-fit calls and 2,034 sigma-clipped
statistics calls for one 1,000-frame Mean run. Roughly 6 s of an ordinary baseline
run is alignment/quality work; resampling and cache writing cost approximately
1.3–1.4 s for Mean or 3 s for Drizzle. Profile-instrumented wall times are excluded
from the timing table.

The wider signed centroid itself costs about 0.10 s per 1,000 already-detected
catalogues. Actual `stack()` baseline/candidate pairs have broadly similar runtime
(differences within about 0.3 s). Gaussian centroid fitting alone costs 5.8 s
per 1,000 catalogues and worsens accuracy here, so it is not a good candidate.
The combined speed prototype was evaluated with the current estimator; no
combined wide-centroid-plus-speedup benchmark is claimed.

## Recommendation and limits

Prioritize the two result-preserving optimizations for a subsequent production
change, with broader integration coverage. They show a substantial speed benefit.
Keep the wider signed centroid experimental until faint stars, close companions,
background gradients, image edges and real observations have been checked.
Do not adopt the multiframe reference or Gaussian centroid from these results.

There is no independent AstraLux/on-sky reference here. All accuracy conclusions
are limited to three simulated scenes with the same atmospheric model and bright
selected anchors. The experimental monkeypatches are process-local and restore
the original functions; they are not thread-safe production implementations.

## Viewing and reproduction

Open `Test_scripts/plot_quality_investigation.py` in VS Code and use **Run Python
File**. Previous/Next cycles through the summary and 12 image comparisons; the
Matplotlib toolbar provides pan and zoom. It loads existing FITS results and does
not rerun stacking. The local results are under
`Test_scripts/Quality_investigation/20261130_three_scenes/`, with exported figures
in `plots/`. Raw simulation cubes and generated FITS are not committed.

From the repository, using the existing three-scene inputs, rerun with a new
output path (the first command requires it not to exist):

```sh
python validation/quality_centroid_trial.py --trial ../Test_scripts/Reference_comparison/20261130_three_scenes --original ../Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000 --output ../Test_scripts/Quality_investigation/new_run
python validation/processing_time_trial.py --trial ../Test_scripts/Reference_comparison/20261130_three_scenes --original ../Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000 --output ../Test_scripts/Quality_investigation/new_run
python validation/combined_optimization_trial.py --trial ../Test_scripts/Reference_comparison/20261130_three_scenes --original ../Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000 --output ../Test_scripts/Quality_investigation/new_run
python validation/centroid_pipeline_time_trial.py --trial ../Test_scripts/Reference_comparison/20261130_three_scenes --original ../Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000 --output ../Test_scripts/Quality_investigation/new_run
python validation/quality_investigation_plots.py --output ../Test_scripts/Quality_investigation/new_run --show
```

Use a Python environment with this checkout installed, or set `PYTHONPATH=src`.
Run timings without other CPU-heavy jobs. The optional repeated timing samples
and supplementary multireference overhead measurement are retained in the report;
the commands produce the main benchmark set.

Validation: 30 targeted tests pass (quality/optimization prototypes, error audit,
multiframe reference and photon benchmark). Production `src/pastrastack` is unchanged.
