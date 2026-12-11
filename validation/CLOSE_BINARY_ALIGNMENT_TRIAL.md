# Close-binary alignment investigation — 11 December 2026

The companion inside the anchor circle does not appear to cause substantial
extra blurring in these four GJ 2060 cubes. Simulations nevertheless demonstrate
a real failure mode for overlapping binaries: changing seeing can move the
blended peak even when the stars themselves have not moved.

No production alignment algorithms were changed by this investigation.

## What the circle means

The displayed radius is the local peak **search radius**, not an aperture whose
centroid is averaged. Production core alignment finds a Gaussian-smoothed local
maximum after a coarse translation estimate. A companion can influence that
maximum through overlapping light, even if its own centre is outside the circle.

On all 400 real exposures, reducing the search radius from 8 to 4 pixels changed
the measured shifts only by floating-point roundoff (less than 2e-14 pixels).
Radius 3 gave the same shifts in three cubes but failed reference validation in
cube 02: “Core lies at search boundary”. Shrinking the circle is therefore not a
remedy for blending and can unnecessarily reject usable data.

## Real-data comparison

Compared the production peak shifts with independent local image registration
using either one exposure or a template formed from ten good exposures. The
template method fits translation, intensity scaling and background over a
37-by-37-pixel region containing both stars, with masked defects excluded.

Each cube contains 100 exposures. Even-indexed exposures supply the templates;
the 50 odd-indexed exposures are held out for evaluation. All methods use the
same accepted exposures, production quality ordering and bilinear resampling.
Groups of 10%, 30%, 50% and 100% refer to those 50 evaluation exposures.
Constant translation offsets are removed before comparison: they move the
image as a whole and do not blur it.

| Cube | Peak vs multi-exposure template: centred 2D shift RMS |
|---|---:|
| 01 | 0.271 px |
| 02 | 0.353 px |
| 03 | 0.184 px |
| 04 | 0.206 px |

Across all sixteen cube/group comparisons, the multi-exposure template changed
the fitted effective core width by **−0.371% to +0.642%**, and fitted separation
by **less than 0.007 pixel**. There was no consistent sharpening and no
component-scale discrepancy suggesting switches between stars. One single-frame
template refinement failed on training frame 66 of cube 02; all held-out
comparisons retained 50 exposures per cube.

These are relative comparisons, not absolute accuracy estimates. The shared
elliptical-Gaussian fit is descriptive; an independent PSF and true shifts are
unavailable. The experiment does not validate field rotation, absolute
astrometry, or the choice of quality ranking.

[Matched-display comparison](close-binary-alignment-comparison.png)

## Simulations with known translations

Three binary configurations, three random seeds each, 160 exposures per run,
plus matched single-star controls: **2,880 simulated exposures**. The simulations
include pixel integration, varying seeing/ellipticity, core and halo, photon
noise and read noise; two configurations include weak PSF asymmetry. Controls
share the same latent PSFs and translations. These are controlled synthetic
tests, not an instrument-specific atmospheric model.

Values below are median centred 2D shift RMS over three seeds, in native pixels.

| Configuration | Separation; flux ratio B/A | Production peak | Single-frame template | Ten-frame template |
|---|---|---:|---:|---:|
| Overlapping pair, strong seeing variation | 5.2 px; 0.60 | 0.438 | 0.101 | 0.091 |
| Nearly equal close pair | 4.5 px; 0.95 | 0.829 | 0.148 | 0.142 |
| Faint secondary | 6.0 px; 0.15 | 0.108 | 0.134 | 0.120 |

The whole-pair template reduced shift error by about 79–83% in the first two
cases, but increased it by about 11% for the faint-secondary case. The first
case's top-50% stack error relative to a stack using the exact translations
fell from a median 7.87% to 1.25% (RMS normalized by background-subtracted signal
RMS in the comparison region).

The nearly equal case had 31–46 production rejections out of 160 exposures per
seed; its comparison uses only the common 57–65 accepted evaluation exposures
out of 80. It does not show that the rejected frames would be safe to recover.
Single-star controls also did not universally favour the template method:
peak/template RMS was 0.095/0.054, 0.108/0.128 and 0.105/0.118 pixels for the
three configurations. This argues against replacing peak alignment globally.

## Cost and recommendation

Prototype template registration took about 0.3–0.4 seconds per 100 real cutouts,
excluding full-frame preparation and template construction. On synthetic
cutouts it was roughly 1.5–2.5 times the peak-registration time, still only a few
milliseconds per exposure. These timings do not predict end-to-end stack time.

Keep the current mode for these data. A separately validated optional
whole-pattern alignment mode is worth pursuing for strongly blended binaries;
the evidence does not justify silently changing the default for every target.

## Reproduction

From the repository root, with the four downloaded raw cubes in
`../Test_files/GJ2060_AB/2012-11-25/science`:

```sh
.venv-app-tk9/bin/python validation/close_binary_alignment_trial.py
```

An existing baseline containing each cube's `data/processing.json`,
`data/ranking.fits` and `data/bad_pixels.fits` can be reused with
`--baseline-dir PATH`. Pass the same baseline to
`validation/close_binary_search_radius_trial.py --baseline-dir PATH` for the
radius comparison. Source hashes, exact metrics and training indices are in
[alignment results](close-binary-alignment-report.json); radius results are in
[radius results](close-binary-search-radius-report.json).
