# Where does PastraStack add error?

The moderate atmospheric run was audited using **the exact same 1,000 exposures**,
with both Mean and Drizzle (`pixfrac=0.8`, output pixel width `0.5`). All-frame
and top-5% selections were held fixed. The original inputs, saved products and
production implementation were not changed.

**Finding:** measurable centroid/reference-coordinate and sampling errors exist,
but the large core/ring deficits are dominated by the injected atmosphere. This
audit found no flux-normalization or saved-combination defect in these data.

## How the effects were separated

1. Replay the source photon allocation, atmospheric PSFs, exposure trails,
   detector response and read noise. Assert that **every raw exposure is exactly
   equal to the saved float32 FITS exposure**. All 1,000 assertions passed.
2. Bin those same post-atmosphere photon positions directly onto each output
   grid, before detector motion/pixel integration. This is a photon-position
   reference, including the actual shot noise; it is **not** a noiseless expected
   image. It also includes photons later lost off the detector or to masked pixels.
3. Use the exact injected inverse motions to resample noise-free detector counts,
   including the original bad-pixel mask. Comparing this with step 2 measures
   detector integration, resampling and missing-pixel effects together.
4. Repeat with the actual independently calibrated noisy detector exposures.
   The difference from step 3 isolates read noise and calibration roundoff.
5. Replace exact motions with PastraStack's measured motions, leaving everything
   else fixed. This isolates the alignment estimate's effect.
6. Compare the independently recombined image against the saved stack. This
   checks calibration/order, cached resampled values and later group combination.

Mean's bilinear interpolation is implemented independently with explicit NumPy
four-neighbour weights. Drizzle's full replay uses the installed backend; its
geometry was checked separately against an independent exact square-polygon
intersection implementation on four 16×16 patches, with rotation, fractional
translation and an invalid pixel. This is a numerical implementation check, not
an independent observational reduction or a validation of all possible options.

## Quantitative findings

All percentages below are **relative L2 image differences**, using the relevant
reference for that row. They describe changes in the pixel pattern, not percentage
flux losses. The denominators differ and the errors are correlated, so these
percentages must not be added.

| Comparison, all 1,000 exposures | Mean | Drizzle |
|---|---:|---:|
| Post-atmosphere photons vs original sharp scene | 52.32% | 52.97% |
| Exact-motion, noiseless detector reconstruction vs post-atmosphere photons | 3.17% | 2.90% |
| Read noise + calibration roundoff | 0.85% | 1.23% |
| Fitted vs exact alignment | 3.98% | 4.07% |
| Alignment after removing common reference-coordinate bias | 0.40% | 0.73% |
| Saved vs recomputed combination | 0.000000083% | negligible |

The grids differ, so Mean/Drizzle percentages are not exact equal-resolution
comparisons. The comparisons within each method use the identical grid and mask.
Scalar comparisons use the original interior field and at least 95% coverage.

### Single-reference centroid bias

The four measured reference-star offsets from the injected positions were:

| Star | x error [native pixels] | y error [native pixels] |
|---|---:|---:|
| 1 | +0.0777 | +0.0126 |
| 2 | −0.0192 | −0.0101 |
| 3 | −0.0099 | −0.1500 |
| 4 | +0.4307 | +0.0506 |

Aligning every frame to those measured positions propagates a common coordinate
bias. Averaged over the four anchors, fitted motions have mean residual
**(+0.1206, −0.0278) pixels**, plus **0.137 pixels RMS frame-to-frame scatter**.
The common rigid correction also includes approximately 0.041 degrees of
rotation. A fixed coordinate offset by itself does not smear a stack.

For diagnosis only, an independent rigid fit between injected and measured
reference anchors was removed from every fitted transform, before resampling.
This reduces the all-frame alignment-related image difference to **0.40% / 0.73%**.
For the 50-frame lucky selections, the corresponding differences are **0.63% /
1.19%**. The correction is not applied to the user's actual results and requires
knowledge of the synthetic truth that real observations would not provide.

This audit suggested testing a reference catalogue estimated from multiple good
exposures. The [subsequent three-scene trial](MULTIFRAME_REFERENCE_TRIAL.md) found
no meaningful stacking improvement from a 32-frame coadded reference. Most of
the common bias changes the coordinate system rather than stack sharpness; the
individual exposure centroid errors remain. Production alignment was retained.

### Flux and resampling

- With exact motions and no read noise, the fixed **3-pixel-radius** star
  apertures lose roughly **1.6–2.1%** compared with the direct photon-position
  reference. Detector integration and interpolation redistribute light outside
  these small apertures.
- At **12-pixel radius**, the same noiseless difference is at most **0.019%** for
  the all-frame images. This strongly favours local redistribution over a large
  normalization error.
- The actual saved all-frame images, including noise and alignment errors,
  differ from the post-atmosphere photon reference by at most **0.121%** in those
  larger star apertures. For the smaller lucky subset, the maximum is **0.618%**.
- These are aperture comparisons, not whole-detector conservation assertions.
  The photon reference includes later-masked/off-detector photons and the measured
  stack renormalizes valid coverage.

### Numerical checks

- All four exact-polygon Drizzle checks agree with the backend to relative
  numerator error below **4.8×10⁻⁸**, and absolute weight error below **1.6×10⁻⁸**.
  Each independent patch conserves its 255 valid input-pixel weights.
- Mean's float32 per-frame cache differs from independent float64 interpolation
  by at most **7.7×10⁻⁶ counts in its numerator**; the all-frame combined relative
  L2 discrepancy is **8.3×10⁻¹⁰**.
- Drizzle's saved combination matches its recomputed numerator/weight combination
  to arithmetic precision. This is separate from the independent polygon check.
- Analytical tests cover fractional impulse weights, pixel-area/count scaling,
  rotated footprint weight conservation, masking and known rigid correction.

## Inspect or reproduce

Run `Test_scripts/plot_error_audit.py` in VS Code. Previous/Next cycles through
Mean all, Mean lucky, Drizzle all and Drizzle lucky; the standard toolbar supports
pan and zoom. All residual panels share one colour scale so small software
contributions are not visually exaggerated relative to atmospheric effects.

```sh
python validation/pipeline_error_audit.py --run PATH_TO_MODERATE_RUN --output NEW_AUDIT_FOLDER
python validation/pipeline_error_audit.py --output EXISTING_AUDIT_FOLDER --plot-only --show
```

The audit stores each intermediate image in FITS extensions, including the
reference-corrected diagnostic, and a [machine-readable report](pipeline-error-audit-report.json).
The local completed audit is under
`Test_scripts/Synthetic_reconstruction/20261130_atmosphere_moderate_1000/error_audit_detailed`.

![Error contributions for Mean, all exposures](pipeline-error-audit-example.png)

These results concern this finite phase-screen simulation, selected anchors,
equal exposure times and supplied exact calibration masters. They do not
establish accuracy of automatic anchor selection, absolute Strehl calibration,
master construction or every possible observational configuration.
