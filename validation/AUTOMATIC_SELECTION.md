# Choosing a stack depth for close binaries

**The 90-good-frame idea worked.** In 36 simulated cubes with 90 sharp and 10 distinctly blurred exposures, the gap detector separated the two populations every time. Adding a check on the stacked core kept all 90 sharp frames in 33 cubes and 75, 80 or 85 in the others. It included zero blurred frames in this case. Compared with 5%, the median gain in background-limited signal-to-noise was 4.17×. Stellar cores were 5.7% wider. Median absolute separation error fell from 0.00685 to 0.00167 pixels.

**Recommendation.** An optional suggested percentage looks useful. Keep explicit groups and the 5% lucky image. Report the estimated change in width alongside the suggestion and flag cases with no clear gap. Avoid claiming an optimal percentage from the scores alone. For the current four GJ 2060 cubes I would start with 30% for fitting and compare the 5% image for fine structure.

![Quality, noise, width and separation across stack depths](automatic-selection.png)

## Simulation results

All comparisons below are paired within cubes and then summarized by medians. Each condition contains 36 independent simulated cubes. The automatic column uses the gap and core check described below. An increase in width means a loss of sharpness.

| Input quality | Automatic frames | Background S/N vs 5% | Width vs 5% | Separation error, 5% → automatic (px) |
|---|---:|---:|---:|---:|
| 90 sharp | 90 | 4.17× | +5.7% | 0.00685 → 0.00167 |
| 30 sharp | 30 | 2.49× | +4.6% | 0.00727 → 0.00442 |
| 10 sharp | 10 | 1.41× | +2.1% | 0.00719 → 0.00507 |
| Gradual blur | 20 | 1.87× | +8.5% | 0.00648 → 0.00348 |
| Consistently good | 100 | 4.16× | +5.8% | 0.00572 → 0.00179 |
| 90 sharp, lower light | 90 | 4.01× | +4.2% | 0.02141 → 0.00805 |

Even the good exposures varied slightly. The sharpest five often gave narrower cores, while more exposures usually improved the fitted parameters. Selecting everything from the 10-sharp case widened the core by 69.8%, with a median separation error of 0.0246 px. When quality declined gradually, a gap detector alone kept all frames and widened the core by 45.6%.

### Across all 216 simulated cubes

21,585 of 21,600 exposures passed alignment and quality checks. Every main fit converged. Absolute B/A error is in flux-ratio units. For example, 0.001 is the difference between 0.600 and 0.601.

| Selection | Background S/N vs 5% | Width vs 5% | Absolute separation error (px) | Absolute B/A error |
|---|---:|---:|---:|---:|
| 5% | 1.00× | baseline | 0.00776 | 0.00231 |
| 10% | 1.41× | +1.4% | 0.00577 | 0.00167 |
| 20% | 1.93× | +2.8% | 0.00513 | 0.00134 |
| 30% | 2.35× | +3.7% | 0.00468 | 0.00124 |
| 50% | 2.78× | +10.8% | 0.00523 | 0.00119 |
| 70% | 3.12× | +16.7% | 0.00552 | 0.00106 |
| 90% | 3.41× | +21.6% | 0.00722 | 0.00110 |
| 100% | 3.41× | +24.7% | 0.00756 | 0.00095 |
| Gap only | 3.37× | +5.1% | 0.00443 | 0.00075 |
| Gap + score limit | 2.68× | +4.3% | 0.00401 | 0.00097 |
| Gap + core check | 3.01× | +5.0% | 0.00358 | 0.00076 |

The core check improved separation error in 162/216 cubes and B/A error in 170/216 versus 5%. Median absolute errors fell by 54% and 67% respectively. Against 30%, separation improved in 110, tied in 37 and worsened in 69. The reduction in median separation error was 0.00110 px (paired bootstrap 95% interval 0.00034–0.00234 px). These are small absolute changes. The test deliberately includes several conditions with easily separated quality populations.

Retaining 95% of the concentration did **not** guarantee the FWHM stayed within 5%. The core check exceeded 5% broadening in 111/216 cubes and reached 20.5% in one. The score limit was more conservative, with 62/216 above 5% and a maximum of 6.8%. Close companions contribute to the central light and make a concentration threshold a poor hard constraint on width.

With a separate synthetic PSF and a fitted width, median absolute separation errors were 0.01379 px at 5%, 0.00661 at 30% and 0.00423 with the core check. All three of these choices fitted all 216 cubes. At 100%, 36/216 fits reached the model's allowed width limit and failed, all in the 10-sharp condition. This sensitivity check illustrates why a mismatched reference can outweigh the effect of stack depth.

## Real data from 25 November 2012

All four GJ 2060 cubes had 100 accepted exposures, with no abrupt quality drop. The trial used the H-band, native-pixel GJ 3305 A reference for the PSF fits. The following are measurements, with no independent truth available.

| Cube | Suggested frames | Width vs 5% | Separation at 5% / 30% / suggested (px) | Suggested B/A |
|---|---:|---:|---|---:|
| 01 | 30 | +10.1% | 5.470 / 5.471 / 5.471 | 0.424 |
| 02 | 45 | +0.5% | 5.396 / 5.483 / 5.499 | 0.519 |
| 03 | 45 | +6.3% | 5.457 / 5.447 / 5.463 | 0.507 |
| 04 | 60 | +9.7% | 5.536 / 5.467 / 5.436 | 0.498 |

Across the four cubes, the sample standard deviation of separation was 0.0577 px at 5%, **0.0146 px at 30%**, 0.0258 px with the core check and 0.0377 px at 100%. The 30% choice had the smallest scatter among these four choices. This is repeatability only. The B/A scatter stayed near 0.04 for 5%, 30% and automatic, far above typical simulated errors. The same-night reference need not match the instantaneous optics.

The noise metric depended strongly on region. The core check gave a median 0.90× signal relative to spatial fluctuations in boxes more than 35 px from the binary within a 110 px square. Farther away (more than 95 px in a 250 px square), it gave 1.05×. Differencing alternating ranks within the selected frames to suppress common structure gave 3.46×, after scaling the difference to the mean's expected noise for equally noisy independent frames. This suggests persistent structure limits the spatial contrast. The split estimate cannot establish a 3.46× improvement in companion visibility or identify the cause of the structure.

## How the trial worked

The trial ran PastraStack e590c50 in temporary directories. Each cube went through the production reference choice, local-core translation, peak-to-aperture-flux ranking, bilinear resampling and native mean stacking once per requested group. The same ranked frames and transformations were used for all methods. No science clipping, Drizzle or absolute Strehl calibration was used. Synthetic data have no detector defects, so persistent-pixel masking was disabled for those cubes. Real cubes used the normal mask.

The 216 simulated cubes contain 100 exposures each. Six conditions × three binary configurations × 12 random seeds. The true separations and secondary/primary ratios were (5.2 px, 0.60), (4.5 px, 0.85) and (6.0 px, 0.15). All used the same position angle. The primary supplied the alignment anchor. Both components and a separate witness star shared each exposure's PSF. Exposures varied in subpixel translation, transparency, ellipticity, orientation, halo and off-axis speckle, with Poisson noise and 3 counts of Gaussian read noise. This simplified PSF model does not reproduce all atmospheric, detector or adaptive-optics effects.

Nominal core sigma was 1.55 px for good frames and 2.95 px for blurred frames, with additional variation within each class. Gradual blur spanned 1.35–3.15 px, with no abrupt transition. The low-light variant used 5,500 instead of 45,000 expected primary photons before transparency changes. Conditions were deliberately balanced and include some unusually clean breaks.

Fixed selections used the best 5, 10, 20, 30, 50, 70, 90 and 100 percent of accepted exposures. The three experimental alternatives used no simulation labels or fitted binary truth.

- **Gap only** stops at the largest adjacent drop of at least 12% of the top-5% mean score, with at least 5% of frames on each side. It takes all frames if no such gap exists.
- **Score limit** also requires the cumulative mean score to stay at least 90% of the top-5% mean.
- **Core check** uses the gap as an upper limit, then checks the stacked image in 5-point steps and at the gap. It chooses the largest group retaining at least 95% of the top-5% light concentration. Concentration is the ratio of background-subtracted light within 3 and 10 pixels of the rounded anchor in a 31 × 31 aligned patch. It can be affected by a close companion. These radii and thresholds are trial choices, not universal optical constants.

The core check requires no full-frame trial stacks for selection itself. It reads a small patch from each cached exposure. Compact storage would need a way to resample just the patch efficiently. No speed claim is made for that workflow.

### What the measurements mean

- **Width** is the geometric-mean FWHM of an elliptical Gaussian fitted to the separate witness star. On GJ 2060, two overlapping Gaussian cores share a width, using the earlier alignment trial's descriptive model. Greater width indicates more blur. The core concentration used to select frames is a different quantity.
- **Signal-to-noise gain** compares a 5 × 5 source box with the scatter of 5 × 5 background boxes. This measures contrast against background fluctuations. It excludes the source's own shot noise from the denominator and does not measure companion detection significance. Gains and width changes are calculated within a cube before taking medians.
- **Binary errors** are absolute differences from the known separation in pixels and the known B/A flux ratio. The production PSF fitter used a 10 px radius, high-pass FWHM 10 px and search radius 4 px. The main simulation used the independent star in the same stack. A sensitivity test used a fixed symmetric core plus halo, with shared width fitting enabled. For GJ 2060 the external reference was the same-night GJ 3305 A stamp with shared width fitting. Only simulations have known truth.
- **Uncertainty** uses 3,000 paired bootstrap resamples within each binary and seeing combination. The intervals describe variation for this simulation design. They do not predict performance on a new instrument.

## Reproduction

Run from the PastraStack repository with its scientific dependencies installed.

```sh
python validation/automatic_selection_trial.py
python validation/selection_summary.py
```

The optional real-data part expects the local GJ 2060 science cubes and GJ 3305 A reference under `../Test_files`. A missing data directory runs the simulations only. [Per-cube scores, selections and measurements](automatic-selection.json) accompany the [trial](automatic_selection_trial.py) and [summary script](selection_summary.py).
