# Complex-scene photon reconstruction

This benchmark constructs a 128×128 scene with four bright guide stars, faint
stars, diffuse elliptical emission, a spiral, broken ring, filament and narrow
bars. A 4× finer truth grid holds **25,917,570 integer photons**, randomly
partitioned among **1,000 exposures per case**. Stars are bright in the original
scene; cores are never filled in after scattering. The weakest guide-star core
still contains at least 2,332 photons in every exposure.

Photon coordinates are translated/rotated before detector binning. The generator
uses no PastraStack alignment/resampling functions. True transforms are used only
for evaluation. Each Mean/Drizzle pair receives exactly the same input cube.
The sum of the unmoved photon partitions matches the original integer image
exactly, with zero escaped photons in the recorded run.

## Run and inspect in VS Code

- Run `Test_scripts/test_synthetic_reconstruction.py` to generate and process a
  new experiment, then open its comparison window. The launcher now defaults to
  the moderate atmospheric case: 1,000 exposures and 65% of the original photon
  budget, about 1 GB. Edit `CASES` and `PHOTON_SCALE` for the original controls
  (all five original cases need approximately 4–5 GB).
- Run `Test_scripts/plot_synthetic_reconstruction.py` to open the latest saved
  run **without regenerating or restacking**. Previous/Next changes cases;
  the Matplotlib toolbar provides pan and zoom. The Raw exposure slider browses
  all input frames. Final views show the best 5% of accepted frames. `RUN` can point to a particular saved run.

In the local research workspace these launchers also exist in the sibling
`Markus_project/Test_scripts` folder. Each new run has its own directory under
`Test_scripts/Synthetic_reconstruction/`; previous runs are retained.

From a checkout with PastraStack and its plot/drizzle dependencies installed:

```sh
python validation/photon_reconstruction.py --output new_run --frames 1000
python validation/photon_reconstruction.py --output new_run --plot-only --show
```

For a quick smoke run use `--frames 80`. `--cases partition rotation` selects
particular cases. `--reanalyse` recomputes metrics from saved caches without
rerunning alignment or resampling. It replaces the benchmark comparison FITS,
report and PNGs, but leaves inputs and stacking caches unchanged.

## Cases and results

[Machine-readable results](photon-1000-report.json), seed 20261130. All cases use
four designated reference stars, equivalent to selecting anchors in the GUI.
PastraStack measures their centroids and estimates the motions itself. No true
per-frame shift/rotation is supplied to the pipeline. Drizzle uses `pixfrac=0.8`
and output pixel width `0.5`; Mean uses native pixels. All 1,000 frames were
accepted in every case.

| Case | Alignment error, 95th percentile | Mean image error | Drizzle image error |
|---|---:|---:|---:|
| Photon partition only | 0.0363 px | 0.84% | 0.00084% |
| Translations up to ±2.5 pixels | 0.0358 px | 6.61% | 5.53% |
| Translations + rotations up to ±3° | 0.0365 px | 6.73% | 5.69% |
| Above + bias, flat response, defects, read noise | 0.0358 px | 6.72% | 5.67% |
| Above + variable Gaussian seeing | 0.0528 px | 27.87% | 27.23% |

Image error here is **relative L2 at native pixel size**:
`sqrt(sum((reconstruction − truth)²) / sum(truth²))`.
Whole Drizzle pixels are summed to native-size pixels, and truth is integrated
onto that identical grid. This number is not a percentage of “correct pixels”.
The JSON additionally records error at each method's actual output resolution,
errors of the faint extended pattern alone, aperture fluxes, centroid errors,
PSF widths, warnings, rejection reasons and selection statistics.

For the rotation case, the faint-pattern error at native size is **6.50% for
Mean and 5.58% for Drizzle**. Maximum absolute anchor aperture-flux error remains
below **0.15% across the five all-frame cases**. The residual image error is
therefore largely redistribution/smoothing of signal, not loss of total flux.
Mean and Drizzle estimate identical alignment matrices and select the same ranks.

Seeing varies from 0 to 1.7 native pixels of added Gaussian sigma. It physically
removes fine structure, so its all-frame image is not required to match the sharp
truth. Quality ranking correlates with injected sharpness at **Spearman 0.984**.
The top 5% reduces median injected blur from **0.879 to 0.138 pixels**, and the
median moment-equivalent star FWHM is **17% narrower with Mean and 17.4% narrower
with Drizzle** than the all-frame stack. This tests the lucky-image selection
mechanism, not an absolute Strehl calibration.

![Translation and rotation reconstruction](photon-reconstruction-example.png)

## Important findings and scope

- With no subpixel dithering, a finer Drizzle grid has no additional independent
  detector samples. Its fine-grid error is **18.8%**, despite recovering native
  integrated counts very closely. That error is retained in the report; the
  no-motion acceptance criterion uses native-scale recovery.
- The initial 80-frame exploratory run used a six-source automatic reference
  catalogue. Faint/nonstellar features biased fits: alignment p95 reached about
  **0.47 pixels**. Explicitly selecting the four bright guide stars reduced the
  corresponding 80-frame errors below 0.05 pixels. The full run therefore tests
  designated-anchor alignment, **not automatic anchor-selection robustness**.
  The exploratory evidence is retained in [this JSON](photon-exploratory-80.json).
- The initial fine-grid no-motion threshold was also inappropriate because it
  required subpixel information absent from the exposures. It was replaced with
  a native-size integration criterion before the 1,000-frame run; no measured
  fine-grid errors were suppressed. See the threshold dictionary in the script.
- Detector corrections use exact supplied masters: known bias, a normalized
  multiplicative response, four masked hot pixels and 2-count Gaussian read
  noise. This does not test uncertain master calibration or photon-QE thinning.
- Ranking uses the documented `peak_fraction` fallback, not absolute Strehl.
  Gaussian blur is not a simulated atmospheric phase screen.
- All saved science stacks retain the full union canvas. Display panels zoom to
  the scene; scalar image comparisons use the common interior and ≥95% coverage.
- One seed and one scene do not establish universal performance or observational
  equivalence to AstraLux. The separate external comparison remains deferred.

## Saved layout

`truth.fits` contains total native counts plus a `HIRES` truth extension;
`partition_sum.fits` verifies exact count conservation. `known_movements.npz`
records all physical transforms and seeing values. `detector_masters/` holds the
supplied correction images. Each case contains its raw exposure cube, complete
Mean/Drizzle result folders, and comparison FITS with `TRUTH`, `RESIDUAL` and
`COMPARE_MASK` extensions. PNG comparisons are in `plots/`; `REPORT.md` and
`report.json` summarize the experiment. These generated large files stay local.


## Strong atmospheric stress test

A separate 1,000-frame experiment now adds actual random wavefront phase screens
instead of merely increasing Gaussian blur. The original results above remain
unchanged. [Atmosphere results](atmosphere-1000-report.json) record the failures
as well as the successful reconstructions.

- A finite **von Karman-shaped phase spectrum**, residual pupil RMS 1.5–4.5 rad,
  distorts a circular complex pupil. Squared Fourier amplitudes give a normalized
  PSF with asymmetric speckles and a halo. Approximately 12% of frames have
  lower phase RMS (0.25–0.8 rad); the reference has zero aberration.
- Each source photon is displaced by a sample from that frame's PSF, then by a
  centered, randomly oriented 1–5 pixel exposure trail (0–0.5 pixels for the
  better exposures). This models an additional shake during the exposure.
- Frame wander is up to ±5 pixels per axis, rotation up to ±3 degrees.
- The source budget is **35% of the original**, with **4-count read noise**,
  plus the existing bias, flat response and hot pixels. Bright cores are not
  restored artificially. Source counts are conserved before optical scattering;
  photons moved off the detector are counted separately (12,207 / 9,068,480,
  approximately 0.135% in this run).

The phase-spectrum construction follows the finite-screen approach documented by
[AOtools](https://aotools.readthedocs.io/en/latest/turbulence.html). The generator
is independent NumPy code; it does not add a production package dependency.
Amplitude is specified by residual phase RMS, **not a calibrated physical r0**.
One PSF applies to the whole field. This does not simulate scintillation,
field-dependent distortions, broadband light or temporal wind evolution.
The finite 128×128 PSF support is sampled at 0.4 native pixels; its diffraction
and blur are additional to the original source scene. Stacking cannot reverse
all of that information loss.

The alignment/detection settings and original check tolerances are unchanged.
**165 of 1,000 frames were accepted**; 835 lacked three detected anchors.
The all-accepted image has output-grid relative L2 error 0.410 (Mean) and 0.413
(Drizzle), alignment p95 0.471 pixels, and up to 8.2% loss from the fixed
7-pixel-radius star apertures. Aperture losses include light redistributed into
halos, rather than measuring only off-detector losses. The original baseline
acceptance, alignment and aperture-flux checks therefore **fail**.

The best 5% uses **9 of the 165 accepted exposures**, not 50 of all 1,000 inputs.
Quality versus inverse PSF radial RMS has Spearman correlation 0.839 among
accepted frames. Median star width improves by about 11% (Mean) and 9% (Drizzle),
but the much smaller selection is noisier. Drizzle misses the original 10%
width-improvement criterion. These are stress-test findings, not a claim that
PastraStack perfectly recovers this harder scene. Failed atmospheric diagnostics
are saved and printed; the completed stress experiment exits normally. Failures
in the original controlled cases still return a nonzero exit code.

The comparison viewer labels actual stack counts. Only the atmospheric raw
**display** has its known bias subtracted, so the 100-count pedestal does not
hide the source; the saved raw FITS remains untouched. All panels use the same
brightness mapping per native-pixel area. Use the raw-frame slider to inspect
both good and poor exposures.

```sh
python validation/photon_reconstruction.py --output atmosphere_run --frames 1000 --cases atmosphere --photon-scale 0.35 --atmosphere-profile severe --show
```

`atmosphere/psfs.fits` stores every injected PSF. Phase strength, trails, motions
and PSF statistics are saved in `known_movements.npz`. The local completed run
is `Test_scripts/Synthetic_reconstruction/20261130_atmosphere_1000`.

![Strong atmospheric reconstruction](atmosphere-reconstruction-example.png)


## Narrower atmospheric quality range (current launcher default)

The `moderate` profile retains phase-screen PSFs but uses one continuous quality
population. Residual phase RMS is **0.8–1.4 rad** and exposure trails are
**0.6–1.8 native pixels**. The reference has ordinary conditions (1.1 rad,
1.2-pixel trail), rather than zero aberration. There is no special excellent
subset. Frame wander is ±3 pixels and rotation ±2 degrees. Source counts are
65% of the original benchmark, and read noise is 2.5 counts.

The original detection, matching and alignment acceptance rules are unchanged.
The requested usability target is checked separately: **at least 90% of input
frames must pass those pipeline rules**, for both Mean and Drizzle. This does
not imply that every sharp-image reconstruction-error tolerance passes;
atmospheric blur and centroid errors are still measured and reported.

```sh
python validation/photon_reconstruction.py --output moderate_run --frames 1000 --cases atmosphere --photon-scale 0.65 --atmosphere-profile moderate --show
```

Use `ATMOSPHERE_PROFILE = 'moderate'` in the VS Code generation launcher. To
reproduce the previous severe simulation, choose `'severe'` and set
`PHOTON_SCALE = 0.35`. Both previous datasets are retained. The plotting launcher
opens the most recently saved completed run automatically.


The completed 1,000-frame moderate run accepted **1,000/1,000 frames** in both
methods; the top 5% combines **50 frames**. The injected PSF-peak P90/P10 ratio
narrows from **35.85** in the severe run to **2.73** here. This describes the
injected PSF peak distribution, before detector noise and exposure trails.
Alignment p95 is **0.324 pixels**, still above the original 0.20-pixel diagnostic
limit. Fixed-aperture flux and some sharpness diagnostics also remain outside
original baseline tolerances; the 90% usability target itself passes.

The all-frame reconstruction now includes moderately blurred exposures that
would have been excluded from the previous severe dataset. The earlier accepted
subset was dominated by its specially good exposures. Consequently, acceptance
rate and proximity to the sharp original should not be treated as the same
measure of success.

[Moderate run report](atmosphere-moderate-1000-report.json).
Local results: `Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000`.

![Moderate atmospheric reconstruction](atmosphere-moderate-example.png)

For attribution of the remaining errors, see the [pipeline error audit](PIPELINE_ERROR_AUDIT.md).
It holds the frames and output grids fixed and substitutes the known movements,
with independent interpolation and Drizzle geometry checks.
