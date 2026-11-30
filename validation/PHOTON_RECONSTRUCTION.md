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
  new experiment, then open its comparison window. Default: 1,000 exposures for
  each of five cases. Allow several minutes and approximately 4–5 GB of disk.
- Run `Test_scripts/plot_synthetic_reconstruction.py` to open the latest saved
  run **without regenerating or restacking**. Previous/Next changes cases;
  the Matplotlib toolbar provides pan and zoom. The final view is the best 5%
  of the variable-seeing case. `RUN` can point to a particular saved run.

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
