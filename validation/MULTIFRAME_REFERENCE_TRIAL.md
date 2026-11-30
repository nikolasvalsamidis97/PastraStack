# Does a multi-exposure alignment reference improve these stacks?

**Result: no meaningful improvement in this experiment. Production alignment is
unchanged.** The earlier error audit suggested a multi-exposure reference as a
possible remedy for centroid errors in the single reference frame. This trial
shows that the simple implementation mainly changes the output coordinate
system; it does not appreciably improve frame-to-frame registration or stacking.

## Three independent simulations

Each scene contains **1,000 exposures**, with moderate atmospheric phase screens,
subpixel jitter, rotation, exposure trails, photon noise, read noise, bias, flat
response and masked detector defects. The source photon budget is 65% of the
initial benchmark. All frames were accepted in each scene by both approaches.

- **Original** (seed 20261130): existing spiral, ring, filament and bars, with the
  original four guide stars. The already processed dataset was reused exactly.
- **Double galaxy** (seed 20261131): an inclined spiral, elliptical companion and
  connecting filament. A different four-star layout, fluxes and widths.
- **Ring and filament** (seed 20261132): an elliptical shell crossed by curved
  filaments, another four-star layout, different fluxes/widths and faint sources.

These are three different source images and independent random realizations,
not repeated reductions of one cube. Numerical seed values are identifiers, not
dates. Injected anchor locations simulate user clicks for source association in
the seed reference; the coordinates used in registration are always measured
from the images. Known per-exposure motions enter evaluation only, never
candidate reference construction or frame registration.

## Candidate and fair comparison

1. Run the existing pipeline with reference frame 0, the same selected anchors,
   and unchanged detection/matching/acceptance settings.
2. Select the best **32 accepted exposures by measured peak fraction**.
3. Align their original calibrated pixels to the current reference footprint,
   combine using numerator/validity weights, and detect the anchor centroids in
   that higher-S/N reference image.
4. Register every original exposure to the resulting measured star catalogue.
   This is one reference refinement, not a new per-exposure centroid estimator.
5. Hold all-frame and top-5% selections fixed. Compare Mean and Drizzle
   (`pixfrac=0.8`, output scale `0.5`) on identical full-union output grids against
   reconstructions made with the exact injected motions.

A common offset or rotation does not smear a stack. Independently remove one
common rigid coordinate difference from each strategy **for diagnostic scoring
and comparison products only**. Without this correction, an arbitrary shift of
output coordinates could masquerade as a stacking improvement. True motions
are used here only for evaluation. Raw inputs and prior production products
remain untouched.

The 32 template frames and original reference are excluded from the primary
alignment statistics, leaving **967 held-out exposures per scene**. Image
comparisons include all 1,000 frames and the same 50 lucky frames. Individual
science exposures are resampled directly once into each diagnostic product;
the coadded reference itself is not substituted into the science stack.

## Results

Held-out alignment RMS after removing the common coordinate difference:

| Scene | Single reference [px] | 32-frame reference [px] | Relative improvement |
|---|---:|---:|---:|
| Original | 0.138690052 | 0.138683910 | +0.00443% |
| Double galaxy | 0.134958107 | 0.134961250 | −0.00233% |
| Ring and filament | 0.139702480 | 0.139698981 | +0.00250% |

These differences are only a few millionths of a pixel RMS. Paired bootstrap
intervals indicate repeatable direction within these fixed datasets, but that
statistical distinction is not a useful practical gain, and the direction is
not consistent across scenes.

All-frame stack relative L2 error against the exact-motion reconstruction,
shown as percentages (lower is better):

| Scene | Mean: single → multi | Drizzle: single → multi |
|---|---:|---:|
| Original | 0.374871% → 0.374916% | 0.714719% → 0.714736% |
| Double galaxy | 0.301146% → 0.301149% | 0.558127% → 0.558044% |
| Ring and filament | 0.394601% → 0.394604% | 0.682566% → 0.682496% |

Some stacks improve very slightly and others worsen. Across all 12 combinations
(three scenes × two methods × all/lucky), the relative change in this error is
less than **0.015%** in magnitude. This is a percentage change in an image-error
metric, not a percentage of photons lost or gained. The machine-readable report
contains the full results, catalogue positions, transformations and acceptance
decisions.

## Adoption decision

The full experiment's criteria were saved before its runs: at least 1% relative
held-out alignment-RMS improvement, a positive paired 95% bootstrap interval,
at least 90% acceptance without additional rejection, no stack-error regression
above 1%, and lower all-frame error with both stacking methods in every scene.
The preliminary original-scene probe had already suggested little benefit;
the saved criteria were not chosen after the full three-scene results.

**The criteria failed; the candidate remains validation code only.** In fact,
even removing the minimum 1% effect threshold would not produce consistent
stack improvements across the three scenes.

The initial hypothesis overestimated the practical impact of the common
reference-coordinate bias. The remaining relative jitter is dominated by the
centroid estimates in the individual exposures, which this candidate leaves
unchanged. A better reference could still help other configurations, especially
unstable source associations or richer fields; this experiment does not test
those cases, image-template fitting, iterative PSF fitting, translation-only
alignment or automatic anchor selection.

## View and reproduce

- Run `Test_scripts/plot_reference_comparison.py` in VS Code to open the saved
  results. Previous/Next cycles through all 12 comparisons; pan/zoom uses the
  standard Matplotlib toolbar.
- Run `Test_scripts/test_reference_comparison.py` for a new complete experiment.
  It reuses the original moderate scene if available, creates the two new scenes,
  and leaves existing runs intact. Allow several minutes and approximately 1 GB
  (another 1 GB if generating the original scene).

```sh
python validation/multiframe_reference_trial.py --original PATH_TO_ORIGINAL_MODERATE_RUN --output NEW_TRIAL_FOLDER
python validation/multiframe_reference_trial.py --output EXISTING_TRIAL_FOLDER --plot-only --show
```

Local results: `Test_scripts/Reference_comparison/20261130_three_scenes`.
The two new raw cubes, PSFs and masters are under each new scene's `input/`.
Reference images, matrices, held-out errors, full-union comparison FITS and PNGs
are saved under each scene. Large generated data remain local.

[Full numerical report](multiframe-reference-report.json).

![Double-galaxy Drizzle comparison](multiframe-reference-example.png)


### Same-position visual comparison

The **Blink stacks** button opens the currently selected pair in a single fixed
plot. **Switch single / multi** changes only the pixel data and title; the colour
normalization, pixel grid, axes position, interpolation and pan/zoom stay fixed.
This avoids comparing two differently positioned/resized subplot renderings.

A direct check of all 12 pairs found relative L2 differences between single- and
multi-reference stack pixels of approximately 0.00010–0.00129%. Background
standard deviations differed by less than 0.00041%, and their 99th-percentile
brightness by less than 0.00075%, on the common comparison masks. Both original
panels already used the same power-law stretch and brightness limits. These
measurements do not support a meaningful contrast increase in the saved arrays.
They do not identify the cause of a perceived side-by-side difference on a
particular screen; the blink view provides a controlled visual check.
