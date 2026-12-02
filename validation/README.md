# Validation evidence for 0.1.1

These results distinguish numerical verification, real-data integration and
independent observational validation. The last of those is still outstanding.

## Numerical checks

Run `python -m pastrastack.validation new_report_folder`.
[Recorded results](numerical-0.1.1.json) use fixed random seeds:

- Translation/rotation recovery: maximum error 0.00191 input pixels.
- Aperture-flux error: 0.0093% for Mean and 0.0109% for Drizzle.
- Strehl estimator: 18 independently generated pupil-FFT observations, with
  obstruction ratios 0, 0.3, 0.5; defocus amplitudes 0, 0.4, 0.8 radians; and
  pixel widths of 0.25 and 0.5 lambda/D. Maximum absolute error against the
  detector-sampled, finite-aperture reference is 0.00574 (limit 0.02).
- Weighted sigma rejection matches an independent Astropy sigma-clip calculation.

The FFT benchmark separately records optical Strehl and finite-aperture Strehl.
They are different quantities. The benchmark has centred noiseless sources and
monochromatic light; it does not establish noise, pixel-phase or real-instrument
accuracy. Existing tests also check annular PSF integrals by independent quadrature.

## Real observation

[Integration results](alopeke-0.1.1.json) use 100 evenly spaced exposures from
Gemini Alopeke `N20211025A0001r.fits` (V4641 Sgr, 2021-10-25) and the matching
labelled bias cube `N20211025A0082r.fits`. No matching flat is available.
Both Mean and Drizzle (0.8, 0.5) accept 100/100 sampled frames, apply bias
calibration, save 5/30/100% groups and reopen the result to generate 43%.
The raw science SHA-256 and exact frame indices are recorded in the JSON.
Data provenance: [Gemini science metadata](https://archive.gemini.edu/jsonsummary/canonical/filename=N20211025A0001r.fits)
and [bias metadata](https://archive.gemini.edu/jsonsummary/canonical/filename=N20211025A0082r.fits).
No raw observations are included in this repository.

Reproduce using locally downloaded data:

```sh
python validation/real_observation.py science.fits calibration_folder new_output_folder
```

This observation lacks a complete instrument PSF profile. It correctly uses
`peak_fraction`; these results are **not a measured Strehl validation**.

## Deferred independent observational validation

Calibrated on-sky Strehl validation was deferred at the project owner's request
on 2026-12-01. The prerequisites below are recorded for a possible future study;
this release does not claim that external validation.

Supply the same raw science and calibration frames, a trusted external reduction
(e.g. AstraLux), selected exposure indices, reference star, combination settings,
pixel scale/orientation and background/flux conventions. Comparison should report
alignment residuals, PSF shape, aperture flux and uncertainty on matching pixels.

Absolute on-sky Strehl validation additionally needs a calibrated instrument
profile (pupil geometry, sampling and spectral response) and an independent Strehl
measurement with its aperture, pixel-phase treatment and uncertainty. A synthetic
FFT pass or an attractive stack cannot substitute for that evidence.

The AstraLux comparison and installation are deferred at the project owner’s
request (2026-11-30). Its distribution was not obtained.
[Calar Alto's offline instructions](https://www.caha.es/CAHA/Instruments/ASTRALUX/offline.pdf)
refer users to staff rather than providing public execution instructions. The
prerequisite for any future comparison is the actual pipeline package or approved
access to a machine where it is installed. Installing IDL alone would not provide the pipeline.

## Complex-scene photon reconstruction

A separate [1,000-exposure photon reconstruction experiment](PHOTON_RECONSTRUCTION.md)
tests complex patterns, designated anchors, known motion, detector effects and
lucky selection with variable blur. It includes VS Code plotting scripts, exact
photon conservation and quantitative reconstruction errors.

The [strong atmospheric stress case](PHOTON_RECONSTRUCTION.md#strong-atmospheric-stress-test)
adds phase-screen PSFs, exposure trails, larger jitter and lower signal. Its
[1,000-frame report](atmosphere-1000-report.json) records substantial rejection
and missed baseline tolerances. The VS Code viewer now includes a raw-frame slider.

The [moderate atmospheric profile](PHOTON_RECONSTRUCTION.md#narrower-atmospheric-quality-range-current-launcher-default)
is now the VS Code launcher default: a narrower quality range, with all 1,000
frames accepted in both methods under unchanged alignment rules. The
[recorded report](atmosphere-moderate-1000-report.json) checks the requested
90% usability target separately from the original strict image-error tolerances.

The [pipeline error audit](PIPELINE_ERROR_AUDIT.md) replays the exact moderate-run
photons and separates atmosphere, sampling, read noise, alignment and cached
combination. It identifies a small single-reference centroid bias and sampling
redistribution, with no significant normalization/combination defect in this run.

The [three-scene reference trial](MULTIFRAME_REFERENCE_TRIAL.md) tests a reference
built from the best 32 exposures against a single-frame reference, using three
different 1,000-exposure images. It found no meaningful stacking benefit, so
production alignment remains unchanged. The comparison viewer is
`Test_scripts/plot_reference_comparison.py`.

The [quality and processing-time investigation](QUALITY_OPTIMIZATION_REPORT.md)
measures local sharpness, feature contrast and noise, tests three centroid
alternatives, and benchmarks two result-preserving optimization prototypes across
the same scenes. No production change was made. The saved comparison viewer is
`Test_scripts/plot_quality_investigation.py`.

The [adaptive centroid-window trial](ADAPTIVE_CENTROID_TRIAL.md) sweeps radii and
tunes core-FWHM-based rules on separate exposures. It records a small additional
motion-accuracy gain, mixed final-stack errors and Gaussian width-measurement
overhead. It produces numerical results only and leaves production unchanged.

## Signed radius-8 implementation

Following the experiments, the signed radius-8 centroid was adopted for production
star detection/rigid alignment. The historical reports above describe the code
at the time of each experiment. To reproduce their pre-change comparisons, use
commit `c70db43`; running their old baseline-versus-prototype scripts against the
new detector would apply centroid refinement twice and is not the same experiment.

`signed_centroid_implementation_check.py` compares the production implementation
with a frozen pre-change detector followed by the original signed-8 refinement.
It checks every catalogue in the three 1,000-frame simulations and complete Mean
and Drizzle pipelines. `legacy_centroid_detection.py` is validation-only and is
not imported by the installed package. The single-star template matcher remains
a separate alignment method.

[Implementation-check results](signed-centroid-implementation-report.json): all
3,000 catalogues are bit-for-bit identical to the prototype. All six full-pipeline
comparisons retain identical acceptance, ranking, transforms, all/lucky pixels,
origin and all-stack weights; each accepts 1,000/1,000 frames. The full test suite
passes with 277 tests, including new signed-sample, edge, nonfinite-pixel and
frozen-prototype regressions. Production processing time in these warm-cache
checks is comparable to the prototype; this change is not a speed optimization.

## Production speed optimizations (0.1.2)

The ordered-pair rigid-fit cache and reuse of per-exposure background/noise
statistics are now production features. The cache is local to each frame pair;
background values are passed directly from the matching batch catalogue, with
no shared mutable queue or experimental monkeypatch in production.

`speed_implementation_check.py` compares complete pipelines with the source at
`7188a12`, so both sides use the same signed radius-8 detector. It also checks all
3,000 catalogues against a frozen original matcher. The full regression suite
includes a shuffled, small-batch sequence with changing background/noise and a
rejected frame. Earlier prototype timing scripts should be run at their recorded
pre-optimization commits, rather than applied a second time to optimized code.

[Production results](speed-implementation-0.1.2.json) retain exact matcher results
for all 3,000 catalogues and bit-for-bit equal acceptance, rankings, transforms,
quality/peak/flux/background diagnostics, full/lucky images and weights, coverage
and output origin in all pipeline pairs. All 1,000 exposures are accepted per
scene/method. Wall times in seconds (original scene: median of two; others: one):

| Scene | Mean before → optimized | Drizzle before → optimized |
|---|---:|---:|
| Original | 7.97 → 5.57 | 9.71 → 8.06 |
| Double galaxy | 7.30 → 5.00 | 14.20 → 8.88 |
| Ring/filament | 9.17 → 7.17 | 9.55 → 8.19 |

Summing these representative times gives about 26% less runtime. Individual
reductions span 14–37%; the double-galaxy Drizzle baseline was unusually slow
relative to prior runs. These are warm-cache wall times on the development M1,
not precise throughput guarantees. The earlier prototypes gave 23–30% reductions.
The full source suite passes 277 tests. These speedups concern multi-star rigid
alignment; the separate core/template matcher already reused its statistics.

[Release 0.1.2 verification](release-0.1.2-verification.json) records successful
Mac, Linux installed-wheel and Windows checks, the published source commit,
desktop asset hashes and fresh public PyPI installation verification.

## Compact storage

`compact_storage_check.py` compares Cached and Compact mode on 12 real Sirius B
exposures with Drizzle (pixfrac 0.8, output scale 0.5).
[Recorded result](compact-storage-sirius.json): exact agreement for pixels, weights
and coverage in the 5%, 100% and newly generated 43% groups. Standard outputs
used 259,067,744 bytes in Cached mode and 89,016,533 bytes in Compact mode, excluding
the unchanged 2.55 GB source in both cases. The full-cube cache size in the report
is an estimate using the sample canvas, not a full-cube reduction. Timings are
single sequential runs and include full-source hashing in Compact mode.

`tests/test_compact_storage.py` additionally checks exact mean/Drizzle equivalence,
sigma clipping, saved calibration and Bayer/crop/saturation replay, source identity,
relocation, array snapshots, HDU/file-list inputs, and disk-space checks.

## Live M51 Gaia lookup through VizieR

`gaia_m51_live_check.py` runs the real catalogue query and the same 30-candidate
detection/centroid procedure used by the app on the saved MILAN M51 stack.
[Recorded result](gaia-m51-live.json): 510 Gaia DR3 sources retrieved from Harvard
VizieR after ESA returned HTTP 429; 13 image sources matched. The fitted scale
was 1.2397771 arcsec/output-pixel, north angle 0.055321 degrees and RMS residual
0.135743 arcsec. The fit rejected 17 candidate image sources. Errors in the report
are conditional formal 1-sigma values; this is a real-data integration check,
not an independent accuracy validation.

The downloaded normalized catalogue is cached locally so matching the same field
does not depend on continued server availability. Regression tests verify the
VizieR DR3/epoch identity, all ten correlation mappings, integer source IDs, unit
conversion, selection filters, overflow rejection and fallback/cache behavior.

The rebuilt, installed macOS app worker also matched 13 stars using this cached
real catalogue and reproduced the same scale and RMS; the normal bundled smoke
checks and all 356 regression tests passed.
