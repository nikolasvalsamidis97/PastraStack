# PastraStack

Python tools for aligning astronomical FITS cubes and SER recordings, with one exposure per frame.
PastraStack is a working name.

The `stack()` pipeline aligns and ranks exposures, then combines and saves only
the requested percentile groups. Further groups can be requested afterwards.
The lower-level `align()` API remains available.

## Download the desktop app

- **[Download for Apple Silicon Mac (.dmg)](https://github.com/nikolasvalsamidis97/PastraStack/releases/latest/download/PastraStack-macOS-arm64.dmg)** — Apple Silicon, macOS 15+. Open it, drag PastraStack to Applications, then eject it.
- **[Download for Intel Mac (.dmg)](https://github.com/nikolasvalsamidis97/PastraStack/releases/latest/download/PastraStack-macOS-Intel.dmg)** — Intel processor, macOS 15+. Open it and drag PastraStack to Applications.
- **[Download for Windows (.zip)](https://github.com/nikolasvalsamidis97/PastraStack/releases/latest/download/PastraStack-Windows-x64.zip)** — Windows 10/11 x64. Extract All and open `PastraStack.exe`; keep the whole extracted folder together.

Python and the scientific libraries are included. The repository and downloads
are public. These are research previews: the Mac app is ad-hoc signed without
Apple notarization, and the Windows app is unsigned. Read [installation notes](INSTALL.md).
See the [release checklist](RELEASE_STATUS.md) for publication status and deferred validation.

## Desktop interface

The main **Align and stack** tab contains the file browser, stacking settings,
image viewer and processing log. **Astrometric calibration** is a separate tab,
disabled until a stack has been produced or a saved result opened. Its selector
lists the available saved stacks and percentage groups, with an independent
image view and pan/zoom controls. Opening raw input does not discard an already
loaded calibration image. Coordinates in this view are actual output pixels,
including any drizzle resampling.

The desktop has light and **Dark mode** themes, selected at the top right.
**Observation mode** uses red tones and returns to your previous light/dark theme
when switched off. Appearance is remembered across launches; changing themes
never changes saved pixels, calibration, or PSF measurements. The **Activity log**
control expands processing details when needed, and errors reveal it automatically.

To calibrate a stack:

1. Select the stacked image and percentage group in **Astrometric calibration**.
2. Check **Field centre / target** and **Observation date (UTC)**, filled from the
   saved FITS/source headers where available. Enter missing coordinates as
   `202.4696, 47.1952`, sexagesimal RA/Dec, or a target name such as `M51`.
3. **Search options** holds optional radius, Gaia magnitude limit and pixel-scale
   hints. Defaults come from the FITS header where possible. An approximate sky
   position is enough to start with three or more stars; the pattern search fits rotation, parity and scale.
   If a scale hint excludes every verified pattern, the solver retries without it.
   Dates are required to propagate catalogue positions to the observation epoch.
4. Click isolated stars with **Select stars**, or use **Find stars** and inspect
   the candidates. Enable **Remove stars**, then click unwanted circles to remove
   them without adding new candidates; empty-space clicks do nothing. **Select
   stars** exits removal mode. Removing a reference clears
   the old calibration, so run **Match Gaia** again afterwards. Select at least
   two distinct stars, preferably six or more spread across the image.
   With exactly two stars, matching uses the FITS orientation and scale (including
   drizzle sampling) to find a unique Gaia pair. It requires separation within
   20% and direction within 20 degrees of those hints. The approximate scale field
   can override the header scale. Without orientation, a known output pixel scale
   enables a **provisional** pair search: separation must agree within 10% and
   the signed brightness difference within 0.75 magnitude of Gaia G. Both stars
   need positive measured fluxes. Every eligible source in the search cone is
   considered; multiple compatible pairs or brightness assignments are flagged
   as ambiguous and rejected. These thresholds are candidate checks, not a
   probability of correct identification. Different filters, saturation,
   variability and orbital motion can prevent a match. Gaia must resolve both
   components and provide usable astrometry for each.
   Galaxy cores, saturated stars and blends are poor reference candidates.
5. Click **Match Gaia**. Catalogue requests and fitting run in the background;
   **Cancel matching** stops at the next cancellation check (network requests
   have a 25-second timeout). The table shows Gaia IDs, propagated coordinates
   and residuals. Green circles are matched stars; blue crosses are predictions.
   Orange circles are selected sources excluded from the fit. Unmatched clicks
   do not increase a required match fraction. Four or five matches undergo
   stricter leave-one-out prediction and chance-coincidence checks; weak or
   ambiguous patterns are rejected rather than labelled as identifications.
   Three-star fits remain available when exactly three stars are selected, with
   a weak-validation warning. More well-spread matched stars are preferable.
   Two-star fits with orientation inherit parity from the header. Provisional
   fits retain both mirror solutions and do not provide north, position angles,
   north-up display or cursor sky coordinates. Their report and status explicitly
   identify them as provisional; the reference table gives candidate Gaia
   coordinates. Add a third non-collinear star or reliable orientation to resolve
   parity. Saved provisional FITS files use scale-only mode (`ASTMODE=SCALE`,
   `ASTPROV=T`, `ASTPAR=0`), with hypotheses in alternate WCS A/B and no default
   celestial WCS. All two-star fits have no independent residual check:
   two correspondences fit exactly. Their formal errors propagate centroid
   and catalogue uncertainties only, and assume the pairing and parity are right.
   Reduced chi-square is undefined (`ASTCHI2` is blank in saved FITS files).
   Select a table row to highlight that star with a larger magenta ring and its
   Gaia ID on the image. Off-screen selections pan into view at the current zoom. The bottom-left readout follows the cursor
   in ICRS RA (hours:minutes:seconds) and Dec (degrees:minutes:seconds), alongside
   zero-based output x/y. It uses the fitted observation-epoch solution or an
   existing celestial FITS WCS; uncalibrated images show no guessed sky coordinates.
   Right-drag to pan and scroll to zoom around the pointer. Zooming out stops
   when the view spans five image widths/heights; close-up zoom remains available.
   **Mirror**, at the bottom right of each image plot, reverses the displayed x
   direction. Its highlighted **Mirror: on** state makes the flip explicit.
   Markers, selection and rulers follow the mirrored view; FITS pixels, fitted
   coordinates and sky calibration are unchanged. Each plot keeps its own mirror
   state, including the floating reference PSF viewer. **Save image** and
   **Display** controls are shared with Align and stack. Stretch, palette, brightness,
   contrast and black/white percentiles change visualization only.
   **North up**, beside **Copy ICRS coordinates**, toggles north up and east left
   at the image centre. It becomes available with a Gaia solution or celestial
   FITS WCS; click again to restore camera orientation. The full image and star
   overlays rotate together, including a reflection if needed for camera parity.
   Cursor x/y, CSV coordinates and saved FITS pixels remain on the original stack
   grid. Switching orientation resets pan/zoom history.
6. **Save calibrated FITS** writes a new image with celestial WCS, pixel scale,
   north angle, formal 1-sigma uncertainties, an `ASTROMETRY` match table and
   `ASTROCOV` fit covariance. Original pixels and other HDUs are preserved;
   existing files are never overwritten. **Export reference CSV** also exports
   the selected reference-star positions and available Gaia matches.

The catalogue is explicitly Gaia DR3. Requests try the
[Harvard VizieR mirror of I/355/gaiadr3](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=I/355/gaiadr3),
then ESA TAP and the ARI Heidelberg DR3 service (`/dr3_tap/sync`).
VizieR responses are checked for the Gaia DR3 table and ICRS J2016 epoch; positions,
proper motions, parallax, errors and all ten correlations are mapped to the same
solver schema, with explicit unit conversion and integer source IDs. Truncated
responses are rejected. The cone, G limit and RUWE/proper-motion filters still apply.
Queries are cached under the user's cache directory. A complete cached cone can
also answer a smaller, fully contained search with an equal or brighter magnitude limit. Busy services (HTTP 429 or
transient 502/503/504 responses) trigger failover, then at most one retry per
service. `Retry-After` seconds/dates are respected; waits over ten seconds are
left for a later attempt, and Cancel interrupts shorter waits. Cooldowns persist
within the running app, so repeated clicks do not immediately retry a busy
endpoint. If every service fails, selected image stars remain available for retry.

Quality filtering requires proper motions, finite uncertainties and RUWE < 1.4.
With at least three selected stars, **Match Gaia** retries once with RUWE < 1.8
if too few usable sources remain or no pattern passes verification. Ambiguous
matches and two-star searches do not trigger this retry. A warning flags
relaxed solutions. Verify the scale independently before using it for science.
The fit propagates Gaia's
five-parameter covariance, linear angular proper motion and geocentric annual
parallax to the observation epoch. Catalogue hypotheses combine wide triangles
from bright stars with local triangles at several neighbourhood sizes throughout
all returned sources (maximum 5000). Verification starts with the full catalogue.
If a crowded search (over 120 sources) finds no pattern and you selected at
least four stars, PastraStack also checks the central 1 arcminute using the
same downloaded data. This retry runs only for larger search radii. It requires
at least four matches and all four image corners inside the smaller circle.
The calibration warnings record when this smaller field was used.
Relative fitted stellar flux is compared with Gaia G after fitting a free zero
point. Strong brightness agreement may resolve an otherwise geometrically tied
pattern, but cannot rescue bad geometry. Filter differences, saturation and
variability can change brightness ratios, so inconclusive photometry leaves the
geometric checks in charge. See [Gaia DR3 photometric calibration](https://gea.esac.esa.int/archive/documentation/GDR3/Data_processing/chap_cu5pho/cu5pho_sec_photProc/cu5pho_ssec_photCal.html).
Very crowded fields may still need a narrower search area.
Ambiguous matches and insufficient geometric constraints fail explicitly.

The current model is a four-parameter similarity (translation, uniform scale,
rotation), testing both image parities. It does not fit optical distortion or
atmospheric refraction/perspective acceleration. Scale and north are evaluated
at image centre. North is measured from image +y toward +x, with the displayed
origin at the lower left. Formal errors combine centroid and catalogue errors,
are inflated when residuals exceed expectations, and are propagated through
256 deterministic Monte Carlo parameter draws. They are conditional on correct
matches and this model; they are not independently validated absolute accuracy.
At least six matched stars are recommended. Rejected candidates remain visible.

[Astrometry validation](validation/astrometry-gaia.json) records synthetic checks
and the real M51 catalogue fit. The latest desktop downloads include this workflow.

### Binary and triple PSF fitting

**Cluster pixel scale:** In Astrometry, select the target, then **Open cluster…**.
The **Open cluster…** picker starts in the current target’s observation folder,
using saved source metadata to avoid starting inside generated result/data folders.
Open a stacked cluster image from the same observing setup, select at least three
stars (preferably six or more), and **Match Gaia**. **Apply to target** transfers
the measured pixel scale and its formal uncertainty, accounting for binning and
drizzle output pixel width. It does not copy the cluster's sky coordinates or north
direction. PSF measurements can then report angular separation and brightness
ratio; position angle remains unavailable without an independent north calibration.

Alternatively, **Save calibration…** creates a `.pastracal.json` file with the
cluster reference coordinates and observation metadata. Save it in the night's
observation folder. On another target, **Find same-night** searches its folder and
three parent folders; **Import calibration…** lets you browse elsewhere. Discovery
uses an 18-hour observation window and available telescope/instrument/detector/filter
metadata. Missing or conflicting metadata requires checking the setup before applying.
The scale assumes unchanged optics; formal errors do not include night-to-night or
field distortion systematics. **Save FITS** preserves the target pixels and stores
the scale and reference-star provenance for later PSF measurements and batch exports.

**Requested stacks and progress** — The desktop saves exactly the groups in
Groups for every selected observation. Choosing `1, 5` creates only top 1% and 5%.
Enter `auto` to choose a depth separately for each observation, or `5, auto, 100`
to compare it with the lucky image and all accepted frames. On a saved result,
press **Show / create groups** to calculate a missing group.
All exposures still need alignment and quality measurement to identify the best
ones. In Python, `stack(..., groups=[1, 5])` saves those groups immediately;
without `groups`, `stack()` prepares a ranked result and later `result.group[...]`
requests combine and save only that selection. `.lucky_image` explicitly requests
5% and `.all_image` explicitly requests 100%.

Progress names the observation, current group, exposure/row count, and compact
outlier-rejection pass and row range. The overall bar never restarts between
passes; it represents workflow stages, not an estimated remaining duration.

**Display controls:** Gamma, Invert, and Histogram affect visualization only.
Drag the histogram's black/white limits to change the percentile stretch. Reset
display restores gamma, inversion, intensity limits and the original zoom.

In **Stack → Images**, **Astrometry** and **PSF fitting**, check **Faint detail**
next to **Save image** in **Plot settings**. The image switches to a view that
subtracts a blurred copy to suppress local glow. Red shows brighter features,
blue shows darker ones and white is near zero. Rings and spikes can be PSF
artifacts. Check the original image as well before identifying a companion.

- **Strength** increases contrast around zero. **Detail size** sets the width
  of the Gaussian blur in image pixels.
- **Auto levels in view** uses the visible pixels at the current zoom. The
  initial range covers 99.9% of absolute differences across the image. Auto
  uses the 99th percentile in view to bring out faint structure. Stack groups
  share one range. The readout shows the range or says when it is already set.
- Select and move stars directly on the image. Uncheck **Faint detail** to
  restore the ordinary display at the same zoom. The checkbox affects the
  target image in PSF fitting. Original pixels, fits, marker positions and the
  solver's high-pass setting are unchanged by display adjustments.

**PSF markers:** Click and drag an existing marker to move it, or select it and
use arrow keys for 0.2-pixel steps. Dragging preserves the grab offset and does
not snap, even when Automatic centering is enabled. This works for A, B, C and
the PSF reference, including mirrored displays. Moving a marker clears the old fit;
clicking to select it does not.
Disable **Automatic centering** for exact clicks on faint companions. Automatic
centering keeps the click when a local fit would jump toward a nearby bright star;
the subsequent PSF fit still optimizes component positions jointly.

The **PSF fitting** tab becomes available after opening/producing a stack.
Its plot area has two equally sized panes: a permanent selection preview on the
left and **Fit data**, **PSF model**, **3D PSF**, **Residual**, and **3D residual** tabs on the
right. **Save: Preview / Results** chooses which pane **Save image** exports;
clicking a plot also selects its pane. Right-drag pans and scrolling zooms the
plot under the pointer. Left-drag rotates either 3D view. **3D PSF** shows the
combined fitted model at the same cutout coordinates as **PSF model**. Heights
are linear model intensities, including negative values after high-pass filtering.
An asinh colour scale brings out low peaks. In **3D PSF**, clear **Filtered**
at the bottom left to see the same fitted stars before high-pass subtraction.
Check it again to see the model used for the residuals. The toggle affects only
the 3D model display and its image export. If the fit used no high-pass filter,
the checkbox is unchecked and disabled. Fit updates preserve the selected result tab
and 2D zoom; the 3D view retains its rotation. Choosing a selection role activates
the left preview without changing the right-hand result tab.
It uses the same mouse navigation and **Display** controls as the
other tabs: stretch, palette, brightness, contrast and black/white percentiles.
The selection preview always shows the target image. **Choose PSF…** (for example,
**Choose SDSSi PSF…**) opens a popup on **Reference files**. Choose a folder
and double-click a file, or select it and press **Open selected file**. You can
also browse using **Open one file…**. These paths skip comparison. A selected
reference appears in a smaller viewer in the preview's upper-right corner.
Click its star there to adjust the selection; **Minimize / Restore** collapses or reopens the viewer
without losing the reference or its zoom. This rounded viewer supports the same
mouse gestures, **Save image**, and an automatic asinh display. Choosing the
**PSF reference** role restores the inset. **PSF from this image** returns to choosing
the reference on the target. **Change reference** beside Clear selections lets
you pick another reference star while keeping A, B and C. **Change file…** in
the reference viewer replaces its FITS image while preserving the target markers
and zoom. Markers belong only to their source image.
The reference has its own display limits; fit data and model
share limits for comparison. Residual maps and the 3D residual retain a signed
colour scale centred on zero. Display choices persist during fit updates and
do not change measurements. With **Select stars** enabled, clicking near a stellar
core refines its centre locally. Click an existing marker to highlight it, then
drag it or use the arrow keys to move it 0.2 pixels per press in its own image. For a faint
companion, untick **Automatic centering** for precise manual placement. Moving
a marker clears the previous measurement.

**Multi-reference photometry…** appears below **Measure system** for close
binaries and triples. Mark A and B (also C for triples), press the button and
choose a folder of stacked reference FITS images. Use isolated stars from
the same filter and instrument. Aim for at least three distinct references.
PastraStack runs **Automatic** separately for each file, even if Advanced
settings is selected. It uses your existing PSF marker for its file if present
in the folder. Other files use PSFX/PSFY or automatic star detection. Known
filter or instrument mismatches and failed fits are listed with reasons.

The window reports the median of the individual brightness ratios for each
pair. It leaves the single fit, plots and main exports unchanged. All converged
fits start included, including those rated **Unreliable**. Select a row to
inspect the notes, exclude a reference or include it again. Two fits give a
midpoint. With fewer than two included fits, only individual results are available.
Spread is the range divided by the median. Above 5% the window flags disagreement.
The median absolute deviation (MAD) describes variation across references.
Shared biases can remain even with a small MAD.

Use **Export CSV…** inside this window to save the summary and individual
results, including exclusions and rejection reasons. Close and reopen with
the same button to revisit the results before changing the fit. Use **Run again**
after changing files in the folder.

The **Choose PSF…** window remembers the folder. Switch to **Comparison** to
compare the reference files in that folder. Before A/B/C are marked, this tab
shows selectable reference previews. Once the required target stars are marked,
it compares fits without requiring a previous measurement. **Choose folder…**
changes the folder in either tab. Returning to **Reference files** stops a
running comparison. Completed results can be revisited in the same popup.
A scrollable grid
shows every result together: reference PSF, signed residual, brightness ratio,
and common-pixel residual RMS. Choose two, three or four columns. Residuals share
one colour scale; the bottom-right **Mirror** button mirrors all previews.
Known filter/instrument mismatches and failed fits remain visible with reasons.
Stars are located from PSFX/PSFY or automatically; inspect that the intended
isolated star was found. Missing sampling uses the existing profile estimate and
is labelled uncalibrated. Original detector positions are not inferred from
cropped images; this comparison does not yet rank by CCD location or conditions.

The comparison freezes the current fit's target area, high-pass filter and
search radius when available. Without a previous fit, Advanced settings are used
or Automatic derives shared settings from the first successful reference. This
can reject a reference that converged under a different automatic trial.
**Lowest residual** is a diagnostic, not an accuracy claim. The chooser reports
**No clear winner** when brightness ratios disagree. Their range shows sensitivity to references; agreement
does not rule out shared bias. **Use this reference** keeps the selected fitting
mode and A/B/C markers. In **Automatic**, PastraStack runs a fresh fit with the
chosen PSF and checks the fit quality. The final measurements can differ from
the fixed-setting preview. In **Advanced settings**, PastraStack applies the
cached result and fills in the parameters used for that fit.

After a completed **Comparison** with at least two comparable fits, PastraStack
checks the brightness ratio range divided by its median. A spread above 5%
lowers Good to Uncertain and Uncertain to Unreliable. Unreliable stays
Unreliable. An otherwise ungraded Advanced fit is flagged Uncertain.
For real triples the largest spread among B/A, C/A and C/B is reported.
The check applies to a participating current reference or one selected from
the comparison, including the fresh automatic fit. It uses the fixed preview
settings. Opening a single file does not run this check. Editing the markers
or fit settings clears the comparison. Run **Comparison** again to reassess.

Changing target markers or source files invalidates cached application. References
are fitted individually, never averaged. Cancellation keeps completed cards.
If a fixed-setting fit exhausts its 250-evaluation budget, PastraStack retries
once with a limit of 1,000 evaluations. The chooser labels successful retries.
The model, tolerances and validity checks are unchanged; cancellation and failed
retries still stop the fit. Applying or batch-running the same settings uses the
same retry rule.

1. Select the same saved stack/group calibrated in the astrometry tab, or use
   **Open stacked FITS** to reopen a previously calibrated image. Calibration
   is tied to that exact output grid; it is not borrowed from another stack.
2. Set **System type** to **Close binary**, **Real triple**, **Fake triple**, or **Wide binary**,
   and give it a unique **System ID**. Click component **A**, then **B**, in the
   target panel. For **Real triple**, select the third star as **C**.
   For **Fake triple**, mark the central peak as **A** and the two opposite
   peaks as **B** and **C** in either order. The search radius bounds how
   far the fitter can move each marker in x and y.
3. For close binaries and both triple modes, choose **PSF reference** in the role selector
   and click an isolated star in the same preview. Alternatively,
   open **Choose PSF…** and select a file from **Reference files** to pick the
   star in the inset, or switch to **Comparison** for side-by-side results.
   Use the same filter and similar observing conditions.
   The chooser shows the target filter when known, for example **Choose SDSSz PSF…**.
   PastraStack checks `FILTER` and `FILTER1` and recognises SDSS labels in filenames,
   including the original input name recorded for a saved stack. A mismatch leaves
   your markers and previous reference intact. Verify unlabelled files yourself.
   Leave **Automatic** selected and click **Measure system**. You can also
   select the reference first and then mark A and B. For triples, also mark C.

   Automatic fitting estimates the reference and target radii and search distance
   from the stellar profiles, spacing and usable pixels. It uses known pixel sizes
   when available. For unknown external sampling, the ratio estimated from the
   profiles is provisional. Seeing and blending can change apparent widths.
   An estimated ratio always requires review and cannot calibrate the sky.

   With **Automatic centering** on, the isolated reference can snap up to
   7 pixels to its centre. Target markers move at most 1.5 pixels on click
   to protect faint companions. Turning centering off preserves your clicks.

   Automatic fitting tries two high-pass widths and an unfiltered fit. Each
   trial tests four starting widths of the reference PSF. It subtracts the
   other components to look for that shape near each marker, starting with
   the brightest component. It keeps a position change only if the combined
   fit improves on the usable pixels. The solver then refines the positions,
   fluxes and shared width within the original search limits. If a filtered
   trial stalls, PastraStack tests other
   widths with the positions held fixed and recalculates the fluxes. It then
   refits all parameters together within the original evaluation budget and
   bounds. It compares all surviving models with one common filter
   and the same pixels around each marker. It also refits without each fainter
   star to check how much the companion improves the model.

   Select **Fit details…** beside the quality rating to see all three trials,
   including rejected filters and their reasons. Each successful trial shows
   separation in output pixels and the brightness of the second star divided
   by the first for each pair. For a fake triple, only the main table reports
   the corrected candidate binary.

   The marker columns divide local residual RMS by local image RMS using the
   same high-pass filter and pixels for each trial. The local signal includes
   light from nearby stars. Values can exceed 100%. The trial with the lowest
   root mean square of those percentages wins. These diagnostics cannot tell
   you how accurate B/A is. The formal ± values omit changes caused by
   switching the reference, fit radius or filter. With only one successful
   trial the stability across filters is unknown.

   - **Good** means all three trials passed the stability and residual checks.
     This rating alone cannot confirm a detection.
   - **Uncertain** calls for checking the reported warnings, sampling and residuals.
   - **Unreliable** means the measurement should be withheld pending further checks.
     If no trial passes the solver checks, the app returns no measurement.

   If a fitted peak moves more than 90% of the search radius from its marker,
   the fit is flagged at least Uncertain. This checks the full two-dimensional
   distance, including diagonal motion. The solver still limits each axis
   separately. Inspect the peak before using the measurement. **Fit details**
   lists each marker distance for automatic fits. Both displacement and
   reference disagreement warnings appear in the measurement CSV with
   status **review**.

   **Advanced settings** opens the selected parameters after a successful
   automatic fit. You can adjust them and measure again.
   - **Reference radius** sets the half-width of the square PSF cutout in reference
     pixels. Include wings while excluding other stars. The complete reference
     cutout must be finite and fit on the reference image.
   - **Target fit radius** independently sets the margin around the selected
     components in output pixels. In **Selection preview**, **Fit radii** shows
     this distance as dashed circles around A, B and C. The amber rectangle
     outlines the shared fit area, including the search radius rounded up and
     two guard pixels, clipped to the image. The circles are visual guides.
     Automatic shows the chosen radius during fitting. Advanced updates it as
     you edit. Uncheck **Fit radii** to hide both guides without changing a fit.
     Both manual radii default to 20 px and accept whole numbers from 5 to 512.
     A 100 px reference can therefore be used with a 20 px target margin.
     The model can extend outside the target. Missing pixels are masked in
     the diagnostics, filtering, RMS, fit and formal errors.
   - **PSF / target scale** accepts **Auto** or the reference angular pixel
     size divided by the target angular pixel size. For example, 0.015 and
     0.030 arcsec/pixel give **0.5**. In Advanced settings, Auto uses calibration or explicit FITS
     scale metadata. If either is missing, it assumes equal sampling and warns.
     Verify the scale independently. File dimensions alone cannot establish it.
     This changes only the template sampling. It does not calibrate the sky
     position, rotate the PSF, or recover detail lost to undersampling.
4. Click **Measure system**. For close binaries/triples the app fits two/three shifted copies of that empirical
   PSF with positive amplitudes. **Fit shared PSF width** is enabled in the app:
   one multiplier adjusts the reference width for every component, bounded to
   **0.7–1.5×**, with the template kept at unit total flux. The displayed multiplier
   is relative to the reference, not a physical stellar diameter or a correction
   for mismatched pixel scales. A fit at the width limit is rejected. Untick this
   option and measure again to compare with the original fixed-width method.
   Fit data, the model and residuals update on improving model evaluations.
   The model and residual each have a rotatable 3D view. Fast fits may finish
   before intermediate views can be drawn. Smoothing FWHM **10 px** follows the
   supplied method; **0** disables high-pass filtering and fits a constant
   background. The residual panels show the actual fitting domain (filtered
   data when smoothing is enabled), not the raw stack. Changing display panels
   does not change the stored stack.
5. Inspect the residuals and the measurement table. The image selector shows
   the original observation folder before each object when available. Hover
   over the selector to see the full stack path.
6. Use **Export to CSV** to save one measurement file, or **Add to existing CSV**
   to add the current fit to a PastraStack measurement file, including an
   existing `binary_measurements.csv`. The app sorts the file alphabetically
   by **System ID**, ignoring case. It keeps previous measurements of the same
   object and includes every fitted pair. Without sky calibration, pixel
   separations and brightness ratios are saved and sky columns stay blank.
7. For a calibrated fit, **Export two CSVs** creates a new folder containing
   both measurements and reference stars.
   - `reference_stars.csv`: selected astrometric references, matched/unmatched
     flags, Gaia IDs and residuals where available, plus the empirical PSF
     reference. Includes source paths and **zero-based output x/y pixels**.
   - `binary_measurements.csv`: one row per pair (A–B, or A–B/A–C/B–C), fitted
     component coordinates, separation in pixels and arcseconds, position angle
     **east of north, 0–360 degrees**, brightness ratio **second / first**,
     magnitude difference, formal uncertainties, residual RMS and fit settings,
     including `psf_width_fitted`, `psf_width_scale` and its formal standard deviation.

Pixel fitting works without WCS. A measured pixel scale supplies angular
separation; position angles require a resolved celestial calibration.
Provisional two-star Gaia results are exported as `review`, with
`calibration_provisional=True` and `calibration_mode=provisional_pair_scale_only`.
Their reference rows have `match_status=provisional`; position angles stay blank.
Keep a live Gaia solution on the
same selected image, or save/reopen its calibrated FITS for later sessions.
Existing output folders are never overwritten. The two CSVs describe the
current binary/triple fit; use the batch window below to combine multiple systems.

The implementation follows the empirical common-PSF, Fourier shifting and
optional high-pass strategy supplied in `iterative_psf_fitting.zip`. The original
scripts are not vendored: their optimizer had missing loop variables, axis
ambiguities, inconsistent return values and an undefined residual. PastraStack
uses bounded **joint nonlinear least squares**, zero-padded shifts to avoid
wraparound, background-subtracted PSF stamps, explicit (x,y) conventions and
checks for bounds, nonconvergence and degenerate fits.

**Fake triple** (batch code `C3`) tests the hypothesis that alignment alternated
between two stars. It fits three apparent peaks and retains the three-peak
model for residual inspection. The output is a single candidate binary.
Following the supplied C3 routine, separation uses the middle peak and
brighter outer peak. The other distance is shown as a consistency check.
The centre must be brightest and the outer offset vectors must sum to
at most 25% of their mean length, a heuristic symmetry check.

With central, brighter and fainter outer fluxes `m, b, f`, the provisional
brightness ratio is `2b / (m + sqrt(m² − 4bf))`. The fit rejects singular
or incompatible fluxes. Formal errors propagate the three-peak covariance
assuming the chosen peak ordering. They exclude uncertainty about the
alignment history. Verify against individual frames before interpreting
the result. The CSV contains a single row marked `review` with the two
peak coordinates used for separation. A 180° ambiguity remains even
with sky calibration, so both position-angle fields are left undefined.
Wide and intermediate corrections (`W3`, `I3`) remain unsupported.

Fit covariance includes correlations between component parameters and the fitted
shared width when enabled. Available
Gaia scale/north standard deviations are added in quadrature to separation/angle
errors; other WCS files may lack calibration errors. All errors are **formal**:
template noise, PSF mismatch, correlated drizzle/high-pass noise and astrometric
systematics are not included. Different PSFs across the field, saturated cores,
undersampling and unresolved blends can bias results even with small errors.
Use the residuals and repeat with suitable independent PSF references.

Python access: `from pastrastack import fit_binary`; the returned `BinaryFit`
contains positions, amplitudes, covariance, fitted data/model and residual.

```python
fit = fit_binary(image, [(ax, ay), (bx, by)], (rx, ry), automatic=True)
print(fit.metadata["fit_quality"], fit.metadata["quality_notes"])
```

For a separate reference, pass `psf_image=reference` and, if known,
`psf_scale_ratio=reference_pixel_size / target_pixel_size`. The Python API and
batch CSVs without an `automatic` column retain manual settings by default.
Set `automatic=true` on a close binary or triple job to select settings for that
system. Automatic results include the chosen parameters, trial counts and
diagnostics in the measurement CSV. Both Uncertain and Unreliable measurements
carry `status=review`. Wide binaries keep their aperture measurements.

For manual fitting, use `radius` for the reference stamp (`psf_radius` in batch CSVs), `fit_radius`
for the target margin and `psf_scale_ratio` for sampling. With plain arrays,
supply the ratio explicitly for different pixel sizes. Output measurements
record `fit_radius_pixel`, `psf_scale_ratio`, `psf_scale_assumed` and `valid_pixel_count`.
Pass `fit_psf_width=True` to enable the common width adjustment in Python;
the API and older batch CSVs default to the original fixed width for reproducibility.
New batch jobs capture the app checkbox, stored as `fit_psf_width` (true/false).
The result exposes `psf_width_scale` and `psf_width_scale_std`.
See [the width comparison](validation/psf-width-report.json) and
[reproduction script](validation/psf_width_trial.py): 72 independent synthetic
scenes and a GJ3305 comparison. Real-data residual improvement alone does not
establish more accurate astrometry or photometry.
`pastrastack.binary_psf.pair_measurements` and `export_measurements` convert via
a celestial WCS and write the two tables. See `tests/test_binary_psf.py` and
`packaging/smoke_binary.py` for deterministic examples. Algorithm references:
[SciPy Fourier shifts](https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.fourier_shift.html),
[bounded least squares](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html),
and [Astropy sky position angles](https://docs.astropy.org/en/stable/api/astropy.coordinates.position_angle.html).

### Wide pairs and batches

**Wide binary** uses separate Gaussian-fit centres and equal circular apertures;
no reference PSF or PSF residual is required. Set **Aperture**, **Sky inner** and
**Sky outer** in output pixels. The plot marks the aperture and annuli. A clipped
local background plane is measured for each star and subtracted from the aperture
sum. Fractional pixel areas use 8×8 subpixels. Annuli must be contained in the
image and not overlap; masked source pixels and nonpositive flux fail explicitly.
The reference CSV includes the measured component centres with that role marked.
PSF residual RMS is unavailable for aperture photometry, not reported as zero.

This retains the supplied `wide_pairs.py` centroid-plus-aperture approach while
removing the hard-coded background of 2.3, the double DS9 coordinate subtraction,
silent centroid failures and fixed-radius branching. Choose radii containing
both stars' wings while avoiding neighbours. Wide-pair flux uncertainties include
local sky scatter and background-fit uncertainty only, **not source shot noise**
(gain/variance information is unavailable), aperture corrections, centroid-flux
covariance or correlated stack noise. The centroid uncertainty has a 0.05-pixel
floor. Useful background:
[local aperture photometry](https://docs.astropy.org/projects/photutils/en/stable/user_guide/aperture.html).

To process multiple classified systems:

1. Choose an image, classification, unique system ID and positions in **PSF fitting**.
   Click **Measure system** to inspect the fit first, or skip it to queue the inputs.
2. Open **Batch measurements…** and click **Add/update current**. A completed
   fit appears immediately with its status, pixel separation and brightness ratio.
   Repeat for each system. **Edit selected** restores a job to the main tab.
   Adding the same ID again replaces only that system, including its previous fit.
3. **Run all systems** recalculates the entire list, including any queued inputs.
   Skip this step if you already measured each system. **Cancel batch** keeps
   fits completed during this run and marks unprocessed rows explicitly.
4. **Export results CSV** saves one alphabetically sorted file with a row for each
   measured pair. Check `status`, `fit_quality` and `quality_notes` before using
   the values. Queued, cancelled and failed systems have status rows with blank
   measurements. **Export both CSVs** creates a new folder containing
   `binary_measurements.csv` and `reference_stars.csv`, joined by `system_id`.

Pixel separation and brightness ratio are available without sky calibration.
A cluster scale adds angular separation. A full celestial WCS also supplies
position angle where the system allows it.

**Save inputs only…** saves the jobs in `measurement_jobs.csv` for another
session. **Load jobs CSV** replaces the queue with these inputs. Use **Run all
systems** to obtain their measurements again. Input columns are documented by
[`examples/measurement_jobs.csv`](examples/measurement_jobs.csv). Paths are
relative to that CSV (or absolute). `pixel_origin` is required: **0** for Python,
**1** for DS9/FITS coordinates, converted exactly once on import. File-based
lists should point to stacked FITS images. Saved GUI lists also preserve
captured WCS/reference metadata and size/modification stamps for the target
and any external PSF reference. Changed inputs require a fresh job.
The reserved `calibration_*`, `source_stamp` and `psf_stamp` columns are written by the GUI.
Original C2/C3/W2/I2/R3 classifications are accepted aliases; R3AB/R3AC/R3BC fit all
three components but export only the named pair. Headerless legacy multlist.csv
files and instrument-specific psfid mappings must be converted to explicit paths
and coordinate columns; the app does not guess which PSF file was intended.

```python
from pastrastack import run_measurements
from pastrastack.measurement_batch import read_jobs

jobs = read_jobs('measurement_jobs.csv')
measurements = run_measurements(jobs)
measurements.save('combined_measurements')  # a new folder; two CSV files
print(measurements.statuses)
```

Use `measure_wide(image, [(x1, y1), (x2, y2)])` for Python-only pixel photometry.
The GUI and Python paths use the same fitting and export functions.

Version 0.1.3 includes the embedded browser, diagnostics, folder watching,
experimental filtering and the reversible red observation theme described below.

A standalone Apple Silicon macOS build is available locally as
`~/Applications/PastraStack.app`. Double-click it in Finder; Python and the
scientific libraries are included, so VS Code and Python commands are unnecessary.
This development app is locally signed, not notarized for public distribution.
It contains a snapshot of the code; rebuild to include later source changes.
See [macOS build instructions](packaging/macos/README.md) for reproducible packaging.

In the research workspace, open `Test_scripts/open_interface.py` in VS Code and
choose **Run Python File**. The desktop window opens without starting processing.

Choose a FITS cube, a SER recording, multiple 2-D FITS exposures, or an observing folder in the
**Files** browser. The middle column holds stacking settings; select Mean or
Drizzle and click **Align & stack**.
Drizzle defaults to footprint 0.8 and output pixel width 0.5. Choose single-star
translation or multiple-star rotation and translation for alignment. Calibration
and advanced processing settings are available in the same column.

SER files appear as **SER** in the browser. Select the recording and click
**Use as input**; Previous/Next browse its actual exposures. No FITS conversion
is needed. Reads use a read-only memory map and copy only requested exposures.
Monochrome and standard RGGB/GRBG/GBRG/BGGR Bayer layouts are supported at
1–16 bits per sample (8- or 16-bit storage). Bayer data uses the existing green
superpixel preparation by default; RGB/BGR recordings use the green channel
at native dimensions. Outputs remain monochrome FITS images. Unsupported
colour layouts and incomplete downloads produce explicit errors.

The 16-bit byte-order flag follows the [Siril/SER Player convention](https://siril.readthedocs.io/en/stable/file-formats/SER.html)
(0 = little endian, 1 = big endian), which reverses the original SER document.
Camera/telescope/observer labels and available UTC timestamps are retained.
SER alone supplies no exposure duration, filter, pixel scale or sky coordinates;
those values are not guessed. Calibration masters remain FITS files.
Compact results retain the original SER file reference, so keep that file for
creating additional groups. Existing saved group FITS files open without it.
For several recordings, choose their parent folder; each SER is a separate job.

```python
from pastrastack import stack

result = stack("recording.ser", output_dir="my_result", method="mean", groups=[10])
```

**Save here** is checked by default. It hides the output selector and collects
processed observations in **PastraStack_results** inside the selected input
folder, or alongside a selected FITS file (the first file for a multi-file
selection). Selecting `/data/Alopeke` therefore saves into
`/data/Alopeke/PastraStack_results/<observation>/`, even when the science files
are inside `Alopeke/2021-10-25/`. Each observation gets its own result folder.
Later runs use the same collection; repeated observations get a numbered suffix
such as `_002`, preserving earlier results. Saved outputs are excluded from
science and calibration discovery.

The **Result name** text box is always visible, including with **Save here**
checked. It names the results folder (`PastraStack_results` by default), and its
value is retained when changing inputs or switching save modes.

Uncheck **Save here** to reveal an independent **Save results to** folder browser.
Select a destination folder, or double-click to enter
it; with no selection, the displayed folder is used. Change the name to name the
new result directory. Existing results are never overwritten. Switching back to
**Save here** restores the automatic location using the same result name;
unchecking again restores your custom destination. Output browsing does not
change the input preview.

Hover over a label or control for its explanation—for example, **Output pixel
width** explains that 0.5 gives twice as many pixels per axis. The same help is
available when tabbing into controls. Calibration details, reference-selection
hints, display explanations and diagnostic notes are provided as tooltips rather
than permanent help paragraphs. Live progress and error messages remain visible.

The desktop workbench uses a charcoal theme with rounded panels and a left
navigation rail for **Stack**, **Astrometry**, and **PSF fit**. Astrometry and PSF
fitting become available after producing or opening a stack. The separate
dark-mode switch is archived; the workbench opens in its native dark appearance.
The rounded controls and inset lists use bundled [Poppins fonts](https://github.com/google/fonts/tree/main/ofl/poppins),
licensed under the SIL Open Font License (included with the font files). Fonts are
registered privately for the app; no system-wide font installation is needed.

The **Observation mode** switch in the top-right corner applies a dark red theme
to the interface, plots, image display, reference markers and hover help. Switch
it off to restore normal colors. It preserves display levels, zoom and scientific
pixel values, and remembers the appearance for the next launch. Native operating
system dialogs and window decorations retain their system appearance.

The **Files** column is an embedded browser. **Choose working folder…** opens a
folder chooser at the currently displayed location. **Working folder** shows
the folder name; hover over it to see the full path. Choosing a working folder
changes the browser location; **Use as input** selects data for processing.
Double-click folders to navigate,
select a cube (or several 2-D FITS files) and click **Use as input**. With nothing
selected, that button uses the displayed folder. **Open result** opens a saved
run. Back, Up, Home and Refresh stay inside the app. Drag the column dividers
to make more room for plots. The footer shows the full input path currently being
searched/read, and matching visible files are highlighted blue.

After processing or opening a result, **Quality** shows the quality histogram,
exact selected-frame counts/cutoffs, reference positions inferred from the fitted
transforms, quality versus exposure index, and rejection reasons. Scatter panels
sample at most 5,000 points; histograms and counts use every exposure. Ties are
resolved by original exposure index, so a displayed cutoff alone may include more
frames than the selected percentage.

**Before / after** compares the unaligned mean with the aligned all-accepted
stack, using the same accepted exposures, detector calibration and masks. New runs
save one additional `data/unaligned.fits` only when 100% was requested, containing the native-grid mean and a
coverage extension; no source reread is needed. Older runs can still be opened,
but cannot show this comparison without rerunning. The unaligned mean is not
sigma-clipped; if enabled, clipping still applies to the aligned stack. Both panels
use the same display stretch in counts per prepared-input pixel area, including
for drizzle. Gaussian major/minor FWHM and ellipticity are descriptive measurements
in prepared-input pixels, **not an atmospheric seeing calibration**. Unsuitable
fits are reported as unavailable; blends and complex PSFs need inspection.

**Watch selected folder** captures the current settings and processes
new science cubes sequentially into separate subfolders of the chosen output.
It ignores files already present when watching starts, calibration/header files,
saved results and individual 2-D exposures. Each cube gets automatic reference
selection and its own calibration discovery (unless you set an override).
A file must remain unchanged for 20 seconds and have a complete FITS payload.
For reliable acquisition handoff, write to a temporary filename and rename it
to `.fits` only after closing it: a quiet interval cannot distinguish completion
from an arbitrarily long pause in an in-place write. **Stop watching** clears the
pending queue but lets the current job finish; **Cancel** also stops the job.
Watching is active only while this app session stays open.

**Experimental measurements → PSF Fourier filter + 4× peak sampling** optionally
uses the theoretical PSF as a normalized FFT convolution kernel, followed by
Fourier interpolation of the correlation peak. It supports single-star alignment
only and leaves the reconstructed science pixels unfiltered. The kernel is
centred on the theoretical peak and truncated to the quality-aperture radius.
The score is stored as `filtered_peak_ratio`: filtered, interpolated peak divided
by original aperture flux, normalized by the same measurement of the ideal PSF.
It is a separate experimental metric, not a validated physical Strehl ratio or an
exact reproduction of AstraLux. With insufficient PSF metadata the run explicitly
falls back to normal measurements. It is off by default. From Python, enable it
with `config=AlignmentConfig(model='core', core=CoreConfig(optics_filter=True))`;
`ideal_psf=` or the existing `instrument=` metadata can supply the optical model.

Choosing input automatically previews one exposure. **Previous/Next** browse
exposures within the previewed cube. Use the left file browser to choose another
cube or open an individual saved observation; the viewer has no observation
dropdowns. **Stack all available observations** in Stack settings is checked by
default. Untick it to reveal a checklist and choose which observations to align
and stack. Each checked observation gets its own result folder; unchecked ones
are skipped. The preview does not determine the selection. Hover over a checklist
entry to see its observation name and source paths. Folder watching continues to
process newly arriving cubes independently of this selection. The
preview applies Bayer handling, crop and saturation settings, but calibration
and persistent-defect masking are performed during stacking. Axes are prepared
image pixels, matching alignment coordinates.

Enable **Select anchors by clicking**, then click a star. Clicks snap to detected
stars within the core search radius. Selecting an anchor also selects that
exposure as the reference. Click more stars to add markers; clicking an existing
marker removes it. The model follows the selection separately for each observation:
one anchor uses translation, two or more use rotation and translation (three or
more recommended). The first selected star is used for quality measurement.
**Use as reference** chooses the exposure while leaving star selection automatic.
Choices are kept separately for each observation. **Clear anchors** restores
automatic selection for that observation. Changing advanced settings clears
preview selections so coordinates from an old crop cannot be reused accidentally.

**Circle reference stars** toggles numbered circles in the reference preview and
stacked results. Circles are hidden while browsing other unaligned exposures.
New outputs retain the actual reference coordinates; older outputs without
coordinates show an explanatory message instead. The progress bar reports
completed steps across all observations: preparation, reference selection,
alignment/ranking, resampling and saving for each observation, then preparing the
display groups. Steps are equally weighted, so the percentage is not a remaining
time estimate and reaches 100% only after the requested groups are ready.

Use **Open saved result** to reopen a result or batch folder. Enter groups such
as `5, 30, 100` or `lucky, 10-20, 43`, then click **Show**. New selections use the
saved alignment and ranking. Compact storage resamples original exposures for new
groups; Cached storage reads saved aligned pixels. Choose Storage in the stacking
settings (Compact is the default). Pan, zoom, scaling, brightness and contrast affect only the
display. Right-drag pans and scrolling zooms without changing anchor selections.
The Groups field is below the observation selector. Black and white percentile
sliders remain synchronized with the numeric entries and histogram markers.
Exact percentile samples are cached within a 32 MiB limit per viewer for repeated
adjustments; larger images retain the ordinary exact calculation.
**Save image** exports the displayed figure; stack FITS files
remain in the result folder. The percentage groups refer to accepted exposures.

The **2D PSF** and **3D PSF** tabs show stellar cutouts from the displayed
exposure or percentage stacks. They initially use the alignment anchor, or a
smoothed brightness peak when no anchor is available. To inspect another star,
click its position in **Images** with anchor selection and **Measure** off.
Adjust **Radius (px)** and click **Apply** to change the cutout size; coordinates
and radius use the Images plot's reference grid, including drizzle scaling.
The 2D view uses an asinh colour scale; the rotatable 3D surface has linear
pixel-value heights and a display mesh limited to 65 × 65 samples. These are
observed profiles, not fitted PSF models. No scientific pixels are changed and
no stacking is rerun. **Save image** exports whichever plot tab is selected.

Use **Measure** in the plot controls to click two points on one image. **Free
click** keeps the exact click positions; **Snap to centre** fits nearby stellar
centres. You can switch modes between the two clicks: the first endpoint stays
in place, so one endpoint can snap while the other is free. The ruler shows their
separation in image pixels and in arcseconds when
the image has angular calibration (including a live Gaia match or an imported
cluster scale). Drizzled images are measured in output pixels, even when the
stack viewer axes show reference pixels. Without an angular scale, only the pixel
distance is reported. Free-click endpoints can be dragged with the left mouse
button; the distance updates while dragging. Snapped endpoints are red and stay
fixed, even after switching modes. Clicking elsewhere after placing both points
starts a new measurement; **Clear** removes
it. Measuring leaves scientific data and star selections unchanged. Pan, zoom,
north-up and image export retain the ruler overlay.

The left settings menu supports mouse-wheel/trackpad scrolling. Folder dialogs
remember their locations across launches. After selecting `Test_files/Zorro`,
**Choose parent folder** starts at `Test_files`; subsequent choices remember the
last destination. **Open saved result** remembers the results location separately.
These preferences contain only local folder paths (on macOS,
`~/Library/Application Support/PastraStack/gui.json`).

Calibration discovery runs automatically for selected folders and FITS files.
Files in `science` (including target subfolders) use that observation's parent
folder to find labelled bias/dark/flat data. Discovery stays within that observation
instead of searching unrelated nights. The calibration panel reports the files
found; detector/exposure/filter compatibility is checked during stacking. Leave
the override field blank for automatic discovery, or choose a folder explicitly.
If no labelled calibration files are found, stacking continues without calibration,
including when an explicitly selected calibration folder is empty.
Automatic discovery also skips candidates that do not match an observation's
detector/exposure/filter settings. Each observation in a batch is checked separately.
Explicit calibration overrides still report incompatible data as an error.

Processing runs in a separate process with progress and cancellation. Cancelling
can leave partial output; choose a new destination for the next run. The existing
Python pipeline and output format are unchanged.

The prototype requires Tkinter (normally bundled with Python) and the `plot`
extra, plus the `drizzle` extra when using Drizzle. It can also be launched with
`python -m pastrastack.gui`, or `pastrastack-gui` after installing the Python
package with its `plot` and `drizzle` extras. The standalone downloads above
include these dependencies.

## Simple workflow and progress

`stack()` handles alignment, ranking, resampling and saving in one call:

```python
from pastrastack import stack, pastraPlot

result = stack("observation.fits", method=("drizzle", 0.8, 0.5))
pastraPlot(result.group["10"])  # Best 10% of accepted exposures
```

| Option | What it controls | Default |
|---|---|---|
| `method` | `"mean"`, or `("drizzle", footprint, output_scale)` | `"mean"` |
| `output_dir` | A new/empty folder for the run | Unique folder beside the input |
| `verbose` | Print progress during processing and new group creation | `True` |

The Drizzle tuple is `(method_name, pixfrac, output_scale)`: `("drizzle", 0.8, 0.5)`
means a 0.8-width footprint and half-size output pixels. `method="drizzle"` alone
uses those same defaults. Drizzle settings belong only in `method`; separate
`pixfrac=` and `output_scale=` keyword arguments are no longer accepted by `stack()`.

Use `verbose=False` to silence progress messages. Scientific warnings still
appear. Progress reporting and the output pixel safety limit are internal;
`verbose` is the only control for progress output. Hover over `stack` in VS Code
or use `help(stack)` for descriptions of all
parameters. No separate alignment call is needed.

Version 0.1.2 adds signed radius-8 stellar centroids and faster rigid alignment
through reused matching calculations and background statistics. Automatic calibration,
PSF estimation and the desktop interface remain available. Upgrade with
`python -m pip install --upgrade "pastrastack[plot,drizzle]"`.

To reopen an existing run without repeating alignment or ranking:

```python
from pastrastack import StackResult, pastraPlot

result = StackResult.open("test_stack")
pastraPlot(result.group["10"])
```

Keep the whole output folder and the original science files to request new
percentage groups. Each group is saved as FITS; ranking, transformations, settings
and calibration snapshots remain in the run's `data/` directory. Already saved
stacks open without the original science files.

In the app, **Open result** reads existing images only. The settings column
switches to **Opened result**, showing the saved method and outlier rejection.
**Show / create groups** uses those saved settings for missing percentages.
**Configure a new stack** reveals controls for the next **Align & stack** run;
changing them does not alter an existing result or its saved scientific recipe.

## Stack, plot, and access FITS files

```python
from pastrastack import stack, pastraPlot, StackResult

result = stack("observation.fits")
pastraPlot(result.lucky_image)      # Best 5% of accepted exposures
pastraPlot(result.group["43"])      # Best 43%, reusing alignment and ranking
pastraPlot(result.group["10-20"])   # Only ranks between 10% and 20%
pastraPlot(result.all_image)        # All accepted exposures

# Compare several stacks in one window (a list of images also works).
pastraPlot(result.lucky_image, result.group["30"], result.all_image)

pixels = result.lucky_image.data   # NumPy array
fits_path = result.lucky_image.path
print(result.output_dir)
print(result.diagnostics)          # Includes rejected frames and reasons

# In a later session; keep originals for percentages not yet saved:
result = StackResult.open("path/to/saved_output_folder")
pastraPlot(result.group["43"])
```

`pastraPlot` opens brightness, contrast and black/white-level sliders, plus
Linear, Log, Asinh and Sqrt display scales. The controls share one intensity
scale across all panels and do not modify the data or saved FITS files. Reset
restores the initial display. Use the Matplotlib toolbar for pan and zoom;
in VS Code, run the script with an interactive backend rather than a static
inline plot. Pass `controls=False` for a plain figure, `ncols=4` for four panels
per row, or `titles=[...]` to label panels. A single image returns an Axes;
multiple images return a flat array of Axes. Existing single-image `ax=` calls
remain supported without controls.

Use the lowercase import name `pastrastack`. `result.group["luckyimage"]` is
also an alias for `result.lucky_image`. Every requested stack is saved as FITS
and reused on subsequent access. Percentage boundaries are `ceil(N*p/100)`,
where N is the number of accepted exposures: the best 5% includes at least one
frame, adjacent ranges never overlap, and an empty range raises `ValueError`.
An all-frame result includes every **accepted** exposure; it does not force
uncertain alignments into the mean. Original zero-based indices are preserved.

**Automatic stack depth**

Use Auto when many frames may be nearly as sharp as the best few. Each observation
gets its own selection. The desktop shows the chosen frame count and estimated
core changes in the opened result.

```python
from pastrastack import stack, pastraPlot

result = stack("observation.fits", groups=[5, "auto", 100])
image = result.group["auto"]  # also result.auto_image
print(image.auto_selection.count, image.auto_selection.summary)
pastraPlot(image)
```

Auto checks scored exposures in ranked order. It stops at the largest adjacent
score drop of at least 12% of the top 5% mean score, leaving at least 5% on
each side. Without a clear drop it considers all scored frames. Starting with
the top 5%, Auto checks the cumulative aligned preview after **each added frame**
through that limit. It keeps the largest group retaining at least 95% of the
top 5% core concentration, even if an earlier group fell below the threshold.
Concentration is the background-subtracted flux within 3 input pixels divided
by that within 10.

The width estimate is a separate diagnostic. It can change by more than 5%,
especially for blended stars. Both measurements use previews before outlier
rejection. The final stack uses the same combination and rejection settings
as an explicit group. If the core cannot be measured or alignment is off,
Auto uses the largest group within the limit averaging at least 90% of the
top 5% mean score. With no ranked frames, choose an explicit percentage.

Requesting `groups="auto"` alone saves only the Auto stack. Inspect
`result.saved_auto` to read the decision without computing a new stack.
Opening results reuses the saved selection. To update an older result that
used [5% steps](validation/AUTOMATIC_SELECTION.md), enter `auto` and click
**Show / create groups** or call `result.update_auto()` to check every frame.
This keeps the earlier FITS intact and saves the new group in
`data/stack_auto_v2.fits`. Future opens use the updated image. Compact runs
need the original exposures for this one-time calculation.

Before reference selection or alignment, exposures with at least 99% exact zeros
among their finite pixels are rejected as nearly blank. This catches zero-filled
camera frames whose remaining bright pixels could otherwise receive an inflated
sharpness score. The check uses exact zeros, not a low-brightness threshold;
ordinary noisy, background-subtracted images remain eligible. It is a raw-exposure
heuristic and also excludes deliberately sparse/zero-masked images at that limit.
Rejected exposures remain in `result.diagnostics` and `ranking.fits` with a reason,
but never enter ranked groups. An explicit `reference_index` cannot bypass this
check. Existing saved runs are unchanged; rerun `stack()` into a new output folder
to apply the check to old results.

`stack()` defaults to translation-only **local-core registration**:

1. Pick a sharp, usable reference from up to 32 evenly spaced preview frames.
   `reference_index=` overrides that choice using an original cube index.
2. Use median-filtered whole-image correlation to track the reference star.
   Reference filtering is reused within each batch, and background statistics
   from detection are reused for core registration without changing the estimator.
3. In a small region around its predicted position, correlate with a narrow
   Gaussian template and refine the response maximum to subpixel precision.
4. Reject low signal, ambiguous competing cores, isolated spikes, incomplete
   photometry apertures, and weak coarse correlations. Keep rejection reasons.
5. Rank accepted frames by background-subtracted peak divided by aperture flux.
6. Resample accepted original exposures onto the output grid, then average selected
   exposures with equal input exposure weights. Pixel validity weights exclude
   missing data. The optional Drizzle method replaces bilinear interpolation with
   direct pixel-drop overlap weighting. All selections share the full union canvas; there is no trimming.

The registration Gaussian is a matching kernel, **not a theoretical telescope
PSF**. Its width, search radius, aperture radius, and confidence thresholds are
configurable starting values, not instrument calibrations. Quality and alignment
confidence are separate diagnostic columns. No automatic rotation fit is attempted
from speckles within one star. For a field with enough distinct stars, explicitly
use `AlignmentConfig(model="rigid")` to fit rotation and translation instead.
That model uses the multi-star centroid fit described below.

**No alignment** is also available in the desktop Alignment menu, or with
`config=AlignmentConfig(model="none")` in Python. It retains the recorded pixel
positions and requires no anchor matches. Quality ranking is still attempted
using an optional core reference from the preview. Exposures whose quality
cannot be measured remain in the full stack, after scored exposures in original
index order; their score is missing in `ranking.fits`, not a fabricated Strehl.
If no quality reference is available, all usable exposures retain input-index
order. Percentage groups can include unranked exposures and are labelled
accordingly. `result.lucky_image` raises an explanatory error if the first 5%
are not all scored; use `result.all_image` or an explicit percentage group.

Use **Mean** with this option to keep the original pixel grid. Drizzle still
uses the chosen output grid, without estimating shifts or rotations. Calibration,
bad-pixel masking and optional outlier rejection remain controlled by their usual
settings. Empty/corrupt exposures are still rejected. This mode is useful for
already registered inputs or comparisons; it does not correct tracking drift or
atmospheric image motion and is not speckle reconstruction.

```python
from pastrastack import AlignmentConfig, CoreConfig

result = stack(
    "observation.fits",
    config=AlignmentConfig(
        model="core",
        core=CoreConfig(search_radius=8, aperture_radius=20, template_sigma=1),
    ),
)
```

`CoreConfig.reference_xy=(x, y)` can identify the intended star in reference
coordinates. The default uses the brightest detected source. Apertures should
contain that star's light without including companions; inspect/tune them for
crowded or binary fields. A known detector saturation threshold can be supplied
as `CoreConfig(saturation=...)`; saturation is not inferred from a file dtype.
The current quality measurement uses the sampled, unfiltered local peak and can
be affected by noise and pixel phase. This is an initial implementation, not a
validated precision photometry or astrometry reduction.

### Optional Drizzle stacking

```python
from pastrastack import stack, pastraPlot

result = stack(
    "observation.fits",
    method=("drizzle", 0.8, 0.5),  # Method, footprint width, output pixel width
)
pastraPlot(result.lucky_image)
pastraPlot(result.group["43"])
print(result.lucky_image.path)
```

The default `method="mean"` remains the native-scale bilinear mean. Drizzle uses
STScI's optional [`drizzle` package](https://spacetelescope-drizzle.readthedocs.io/en/stable/api/drizzle.resample.Drizzle.html)
with its square kernel. Install the extra with
`pip install 'pastrastack[drizzle]'`.

Original detector pixels are mapped directly through the fitted translation or
rigid transform: there is **no bilinear pre-shifting**. Alignment, quality scores,
rejections and ranked order do not change when switching the combination method.
`output_scale=0.5` makes twice as many output pixels along each axis, with the
same full field coverage. More output samples do not guarantee more resolved
physical detail; that depends on the observations and subpixel sampling.
`pixfrac` accepts values in `(0, 1]`; smaller drops reduce spreading, but can leave
holes when the shifts do not sample the field sufficiently. Uncovered pixels
remain NaN, with zero weight and zero coverage.

The pipeline assumes **counts per input pixel per exposure**, and multiplies input
values by `output_scale**2` for Drizzle. At half-size output pixels, a uniform
input of 100 counts/pixel becomes 25 counts/output pixel. This preserves the
integrated-flux convention over the four output pixels. It is not an exposure-time
conversion or a surface-brightness input mode. Inadequate coverage or very small
drops can prevent accurate integrated photometry; inspect `WEIGHT` and `COVERAGE`.
Input exposures have equal statistical weights; output weights include fractional
pixel/drop overlap. Background, bias, and flat-field calibration are not added by
choosing Drizzle.

The lower-level API also supports
`alignment.stack(method=("drizzle", 0.8, 0.5))`.
Both interfaces use the same resampler. FITS products record `COMBINE`, `OUTSCALE`,
`PIXFRAC`, `KERNEL`, `FLXSCALE`, and the Drizzle version. `ORIGINX/Y` locate the
**centre** of output pixel `(0, 0)` in reference/input pixel coordinates, and
`image.pixel_scale` gives its width in those coordinates. Plot axes therefore
cover the same physical field when comparing native and oversampled grids.
These are relative pixel coordinates, not an angular/WCS calibration.

Each run fixes its method, output scale, and pixfrac. Compact mode resamples the
original pixels using saved transforms for new percentage groups, without repeating
alignment or ranking. Cached mode stores Drizzle contributions, allowing new groups
without the source cube or optional Drizzle dependency. Changing method/scale/pixfrac
requires a new run from original pixels. Earlier caches remain readable.

In Cached mode, half-size output pixels use approximately **four times** the
native-grid cache space; the pipeline checks available space before allocation.
Compact mode avoids these expanded per-exposure cubes entirely.

### Automatic calibration from an observing folder

For one science cube or exposure list, point `calibration` at a folder containing
labelled calibration cubes/images or ready-made masters:

```python
result = stack(
    "observations/target_SDSSi.fits",
    output_dir="target_result",
    method=("drizzle", 0.8, 0.5),
    calibration="observations/",
)
```

For example, the observing folder can contain:

```text
observations/
    target_SDSSi.fits
    Science_Bias.fits
    Sky_SDSSi_Flat_Bias.fits
    Sky_SDSSi_Flat.fits
```

Discovery is recursive and uses primary-HDU `IMAGETYP`, `OBSTYPE`, or `CALTYPE`
headers, or AstraLux-style `_Bias`, `_Flat`, `_Flat_Bias` filenames. Explicit
`MASTERBIAS...` / `MASTERFLAT...` names or master type headers identify existing
2-D masters. Raw inputs may be 3-D cubes or collections of 2-D exposures.
Science files and previous PastraStack output folders are ignored. Conflicting
labels are errors; filenames do not override contradictory headers.

The workflow first matches calibration data to the requested science cube,
then builds missing masters **before alignment and ranking**. Matching checks
dimensions and available camera, region, amplifier, binning and readout metadata.
Automatic flat selection also requires an identified filter: `FILTER`/`FILTER1`
or an `SDSSu/g/r/i/z` filename token (the `SDSi` spelling is also recognised).
Header and filename filters must agree. Temperature differences greater than
2 degrees Celsius, when available, exclude a candidate. Missing metadata cannot
establish full physical compatibility; the checked fields remain recorded.

Different compatible settings, exposure times or calendar dates are not combined
or resolved by a nearest-date guess. Ambiguity raises an error requesting a
narrower folder or explicit master paths. Explicit calibration overrides report
incompatible files as errors. Automatic folder discovery skips incompatible
candidates and proceeds without calibration when none match. Suitable raw flats
still require their bias/dark dependencies. If no labelled calibration files are
present, stacking continues without calibration and records no calibration in the saved result.

Science bias and **flat bias** are separate roles. `_Flat_Bias` inputs are used
only to prepare flats, never implicitly to correct science frames. A compatible
science bias may also prepare flats when no separate flat bias is present. Raw
flats need that bias unless their header explicitly has `BIASCOR=True`.

Masters use a pixelwise clipped mean (3 sigma, median/MAD scatter, up to five
iterations). At least three exposures, and three surviving samples per pixel,
are required. Flat exposures are bias-subtracted and individually median-normalised
before combination to handle changing illumination. Nonpositive illumination is
rejected; `SATURATE`, when present, masks saturated calibration samples. Combination
uses row tiles rather than holding an entire calibration cube in memory.

Generated masters are saved in `observations/PastraStack_masters/`. Input-content
hashes, algorithm settings and the flat-bias dependency determine reuse. Changing
an input builds a new master; existing cache files are checksum-checked. Provenance
is stored in each master and in `result.calibration['automatic']`. The actual
applied masters are also retained in each science run's `data/calibration.fits`.

When the source is a file or list, only that observation is processed. Passing
an observing directory as the source processes all its science jobs (see below). It does not estimate a missing science bias from the sky: a flat-only
calibration remains flat-only (`BIASCOR=False` in the output). It does not automatically crop calibration detector regions or reverse amplifier
orientation. Darks must match exposure time; no exposure scaling is inferred. The existing call without `calibration` remains uncalibrated.

### Optional explicit master calibration

Without `calibration`, existing calls apply no detector calibration. When master
files become available, pass either or both paths:

```python
result = stack(
    "observation.fits",
    output_dir="calibrated_run",
    method=("drizzle", 0.8, 0.5),
    calibration={
        "bias": "calibration/master_bias.fits",
        "flat": "calibration/master_flat_i.fits",
    },
)
print(result.calibration)  # Applied masters, hashes, normalization and checks
```

Each master must contain a **2-D primary-HDU image** with the same detector shape,
region and orientation as each science exposure. The bias must be in the same
count units as the raw science data. The supplied flat must already have its own
bias/dark signal removed; the science bias is **not** subtracted from the flat.
The pipeline subtracts the science bias and matching dark, then divides by the flat normalized to
the median of its positive finite pixels. This happens in detector coordinates
before reference selection, alignment, ranking, and mean/Drizzle resampling.
Negative corrected counts are retained; sky background is not removed from the
saved science pixels. Corrections are applied once per raw read, never repeatedly
to an already corrected frame or when making later groups.

Nonfinite bias values and nonpositive/nonfinite flat values mask the corresponding
science pixels. These pixels contribute no resampling weight. A bad pixel in the
reference-star photometry aperture can reject an exposure under the existing
quality checks. Blank-frame checks and configured saturation thresholds use
**raw counts**, before calibration.

Dimensions are always checked. Available shared headers are compared for camera
identity, binning, detector region and amplifier mode; flats additionally check
the filter, and biases check gain/readout settings. Missing headers cannot verify
compatibility: `checked_header_fields` records which checks were possible. Use
masters appropriate to the observing conditions, including detector temperature;
the explicit-master mode does not select these automatically. Neither mode crops
or flips masters or converts amplifier gains. Dark exposure times must agree,
and available temperatures must agree within two degrees.

The run stores the bias, dark and normalized flat actually used, their original headers,
and a combined bad-pixel mask in one `data/calibration.fits`. Input paths and SHA-256
hashes are recorded in `processing.json`; each stacked FITS records `BIASCOR`,
`DARKCOR`, `FLATCOR`, master hashes and the flat normalization. Reopening a run or requesting
new percentile groups needs no original master files. Compact runs replay the saved
calibration on the unchanged science source; Cached runs use calibrated aligned
pixels without the source. Existing uncalibrated runs remain readable.
New runs use format 5 and require this storage-aware version of
PastraStack; older releases reject them instead of dropping the provenance.


## Observation folders, separate exposures, and detector cleanup

```python
from pastrastack import stack, ProcessingConfig

# One cube or a list of 2-D FITS paths -> one StackResult.
result = stack(["science/frame001.fits", "science/frame002.fits"],
               output_dir="result", method=("drizzle", 0.8, 0.5),
               processing=ProcessingConfig(clip_sigma=5))

# A whole observation folder -> dictionary of named StackResults.
runs = stack("observations/night_1", output_dir="results/night_1",
             method=("drizzle", 0.8, 0.5),
             processing=ProcessingConfig(clip_sigma=5))
for name, result in runs.items():
    print(name, result.lucky_image.path)
```

Folder processing uses `science/` when present; otherwise it searches the supplied
folder. Each 3-D science cube is a separate job. Individual 2-D files are grouped
by their directory, target, filter, exposure time, dimensions and detector setup.
Do not mix unidentified targets in one directory. File lists are checked for
conflicting metadata and repeated paths. Results, calibration folders, generated
masters and header companions are excluded from science discovery. Labelled
calibration inputs are discovered automatically for folder runs. Each completed
job is listed in `batch.json`; reopen a job with `StackResult.open(job_path)`.
The batch stops on errors, preserving completed jobs. It does not overwrite or
silently reuse an existing batch output folder.

`ProcessingConfig` keeps advanced options out of the main argument list:

- `bad_pixels=True`: inspect up to 25 evenly spaced input exposures. A defect must
  exceed 10 robust noise sigma, dominate its immediate neighbours by a factor of
  five, and recur in at least 80% of sampled frames (minimum five votes). Hot and
  cold isolated defects are masked before alignment/resampling. This is a
  conservative heuristic, not a replacement for calibration; clusters, columns,
  intermittent defects and unresolved stationary sources require care. Use
  `bad_pixels=False` to disable inference. A supplied raw detector mask can also
  be passed as `calibration={"bad_pixels": "mask.fits"}` (nonzero = bad).
  For quality ranking only, an isolated persistent defect in the aperture wings
  may be estimated from its eight finite neighbours. Missing area and estimated
  absolute signal must each be at most 1%; defects within five pixels of the core
  (or three template sigmas), adjacent defects, unknown NaNs and saturation are
  still rejected. The aperture radius stays fixed. Science pixels remain masked
  and receive no stacking weight; this does not interpolate the saved image.
- `clip_sigma=None`: plain weighted mean by default. Set `clip_sigma=5` to reject
  science outliers independently in each requested group. The implementation
  compares normalized aligned samples against the pixelwise median with MAD
  scatter, using one rejection pass and a float32 roundoff floor. New runs also
  use a conservative quantization safeguard for integer arrays and integer FITS
  images (including `BSCALE`): the threshold cannot be smaller than `clip_sigma`
  encoded intensity steps. This prevents tied, low-background samples from
  having ordinary fluctuations rejected when MAD collapses to zero. The step
  accounts for flat-field amplification and Drizzle output pixel area and is
  recorded as `CLIPQ` in group FITS headers. It is not a calibrated detector-noise
  model. Floating-point inputs with unknown quantization retain the MAD rule.
  Existing results retain their saved rejection recipe; start a new result to
  apply the safeguard to an older run. It needs at
  least `clip_min_frames=8` valid samples per pixel and retains at least three.
  Surviving numerator and overlap weights are summed without changing the inputs. This can reject real variable sources or changing PSF cores; inspect the
  result before quantitative photometry. Clipped groups are not additive.
- `bayer="auto"`: if a supported `BAYERPAT` exists, average the two green samples
  in each 2x2 block, after calibration in raw detector coordinates. BGGR, RGGB,
  GRBG and GBRG are supported with even dimensions and zero Bayer offsets.
  This is monochrome green superpixel imaging, not RGB demosaicing. `bayer="none"`
  disables conversion; `bayer="green"` requires a Bayer header. Missing/unknown
  patterns are never guessed. NaN in either green sample invalidates the pixel.
- `crop=(x0,y0,x1,y1)` optionally selects a fixed region in the prepared grid.
  The default is the full frame. Drizzle `output_scale` and alignment coordinates
  refer to this prepared grid. Original exposures are never rewritten.
- `saturation=65000` optionally sets a raw-count mask threshold before calibration.

Automatic PSF generation for Bayer superpixels is deliberately disabled because
camera green response and effective sampling need an appropriate PSF; supply
`ideal_psf` for that prepared grid or use the documented sharpness fallback.

Every new run saves `bad_pixels.fits` in its prepared detector grid, preprocessing
settings, and (for file lists) `input_files.json` in cube-index order. Group FITS
files include `REJECTED`, `COVERAGE` and `WEIGHT` maps plus `SIGCLIP`, `CLIPSIG` and
`NBADPIX` provenance. Old cache formats 1–3 reopen with their original behaviour.

### Dark calibration

Use `calibration={"dark": "master_dark.fits"}` or include labelled `_Dark` /
`MASTERDARK` files in an automatic-calibration folder. At least three frames are
needed to build a master; the existing clipped-mean builder and content-hash cache
are reused. Exposure times must match exactly within numerical tolerance;
`EXPTIME` uses seconds and explicit `[ms]` on `EXPOSURE` is converted. Available
camera, gain, readout, binning, Bayer pattern, region, count-unit and temperature
metadata are checked. Missing metadata cannot establish physical compatibility.
There is no automatic dark-current scaling across exposure times or temperatures.

A raw dark includes bias. Supplying both bias and raw dark removes bias from the
dark before applying the two corrections, so bias is not subtracted twice. Set
`BIASCOR=True` on an already bias-corrected master dark; this requires a separate
science bias unless science itself has `BIASCOR=True`. Matched darks can also
correct raw flats before illumination normalization. Darks and their provenance
are retained in `calibration.fits`, and science stacks record `DARKCOR`.

### Reproducible numerical validation

```bash
python -m pastrastack.validation validation_report
```

This writes `validation.json` with measured transform errors, aperture-flux
errors for mean/Drizzle, a comparison of the theoretical PSF against an
independent pupil FFT, and a weighted-rejection comparison against
[Astropy sigma clipping](https://docs.astropy.org/en/stable/api/astropy.stats.sigma_clip.html).
The command exits unsuccessfully if its numerical acceptance limits fail.
The test suite additionally covers dark/bias bookkeeping, calibration order,
input grouping, Bayer conversion, persistent defects, weights and saved groups.
The report also tests the full Strehl estimator against independent clear and
obscured pupil FFTs with known defocus at two detector samplings. Published
[validation results](validation/README.md) include a real bias-calibrated Alopeke
integration check. These are controlled numerical and integration checks. No matching external AstraLux reference
reduction has yet been available; absolute on-sky Strehl, instrument-specific
astrometry and calibrated photometry are not certified by this report.

A [complex-scene photon benchmark](validation/PHOTON_RECONSTRUCTION.md) also
scatters a known image into 1,000 exposures per case, reconstructs it with Mean
and Drizzle, and records image, alignment and flux errors. Run
`Test_scripts/plot_synthetic_reconstruction.py` in VS Code to view a saved run.

### Sharpness versus Strehl

`stack()` now attempts to generate a detector-integrated theoretical PSF from
known instrument information. It needs telescope diameter, central-obstruction
diameter ratio (explicitly `0` for an unobstructed pupil), angular size of an input
pixel, and wavelength information. It never guesses these from a camera name.
If information is missing, ambiguous or invalid, it keeps the existing
flux-normalized peak ranking (`quality_method == "peak_fraction"`), warns that
this is not Strehl, and records the reason in `result.psf_info`.

Information can come from FITS cards `DIAM_M` (metres), `OBSCFRAC` (inner/outer
pupil diameter), `PIXSCALE` (arcsec per input pixel), and `WAVE_NM` (nanometres).
A celestial WCS can supply the pixel scale. These are explicit conventions;
ambiguous unitless wavelength/diameter cards are not interpreted automatically.
Alternatively, provide `instrument=` as a mapping or JSON path. The following
numbers illustrate the syntax and are **not an AstraLux instrument calibration**:

```python
result = stack(
    "observation.fits",
    instrument={
        "diameter_m": 2.0,
        "obscuration": 0.25,
        "pixel_scale_arcsec": 0.02,
        "wavelength_nm": 800.0,
    },
)
print(result.quality_method)
print(result.psf_info)
```

To keep the one-call workflow, save those properties as `instrument.json` beside
the cube or in the observation folder containing `science/`. It is discovered
automatically. Explicit profile values override embedded values. Pixel scale is
the actual input sampling, including any binning; it is independent of Drizzle's
output scale. A two-element `[x, y]` pixel scale is also supported.

For several filters, replace `wavelength_nm` with a `filters` mapping, e.g.
`"filters": {"SDSSi": {"wavelength_nm": 800.0}}`, using verified values.
Filter selection uses `FILTER`/`FILTER1`, or an SDSS filter token in the filename
when the header lacks it; contradictory names cause fallback. For a broadband
model, replace `wavelength_nm` with `wavelengths_nm` and matching `photon_weights`.
Weights describe the detected photon contribution in each wavelength bin,
including source spectrum, throughput/QE and bin width. They are normalized to
sum to one. A single effective wavelength is a monochromatic approximation.

The automatic model integrates circular/annular-aperture diffraction over each
detector pixel; it does not model spiders or other pupil structures. The
[annular-aperture diffraction formula](https://ganymede.nmsu.edu/rwalterb/a535/ay535notes/node18.html)
defines the model. This produces a **finite-aperture Strehl estimate**, not a
fully calibrated absolute Strehl measurement. Observed noise, undersampling,
pixel phase and the background/flux estimate can bias it.

#### Embedded and separate headers

The selected science HDU's header is read automatically. A `headers/` folder is
optional, for separate telescope/camera metadata:

```text
observations/
    instrument.json                     # Optional verified instrument profile
    science/Target_SDSSi.fits
    headers/TELHDR_Target_SDSSi.fits     # Optional exact-name companions
    headers/CAMHDR_Target_SDSSi.fits
```

Companions are also found beside the cube or under `AstraLux_header/`, within
the cube directory or its parent observation directory when under `science/`.
The prefix and full science filename must match exactly. These are real FITS
files; unrelated headers are never assigned by proximity or observation date.
Embedded metadata takes precedence, structural image cards are never copied,
and conflicting PSF metadata or different duplicate companions disable automatic
PSF generation. `result.header_info` records files, hashes and conflicts. Header
companions are excluded from calibration-image discovery.

The original header is preserved as `source_header.txt`; supplementary metadata
is saved separately as `observation_header.txt`. The raw science file is unchanged.
The example under `Test_scripts/PastraStack_example/` shows the optional layout.

To override automatic PSF generation, supply `ideal_psf=` as a background-free,
nonnegative 2-D theoretical PSF with the correct telescope pupil, filter/wavelength
and detector pixel sampling. Its array must contain the same photometry aperture:

```python
from astropy.io import fits

result = stack("observation.fits", ideal_psf=fits.getdata("ideal_psf.fits"))
# quality_method == "strehl_estimate"
# score = (observed_peak / observed_aperture_flux)
#       / (ideal_peak / ideal_aperture_flux)
```

The ideal PSF is saved with the run, including generated model parameters and a
wavelength/weight table. `result.psf_info` survives reopening with
`StackResult.open(...)`; original headers/profiles are not needed for later groups.
Estimates are not clipped to [0, 1]; values
above 1 can expose noise, sampling, or calibration problems. Supplying one fixed
ideal PSF rescales scores and does not change their ordering. Accurate absolute
Strehl requires appropriate sampling and aperture/flux calibration.

### Saved files and resource use

With just `stack(input_file)`, a new uniquely named output folder is created
beside the input cube. `output_dir=` selects a location; an existing nonempty
folder is rejected before reading or aligning the cube and is never overwritten.
The `data/` subfolder contains:

- `stack_<low>_<high>.fits` only for requested groups; no implicit 5% or 100% stack.
  Each contains the mean, `COVERAGE`, `WEIGHT`, and a `FRAMES` table with indices,
  scores, confidence measurements and forward transformation matrices.
- `stack_auto.fits` only when requested, with the same planes and frame table.
  The header records the selected count (`NCOMBINE`), scored count (`AUTON`),
  gap rank (`AUTOGAP`, zero when absent) and available percentage changes
  in concentration (`AUTOCONC`) and estimated width (`AUTOFWHM`).
- `ranking.fits`: diagnostics for every processed exposure, including rejections.
- `processing.json` and `source_header.txt`: settings and original metadata.
- `observation_header.txt`: supplemented metadata (always saved in Compact mode).
- `ideal_psf.fits`, only when generated or supplied: PSF used for Strehl normalization.
- `calibration.fits`, only when requested: applied master images and bad-pixel mask.
- `bad_pixels.fits`: the persistent defect mask used during processing.
- `unaligned.fits`: native-grid comparison and coverage, only if 100% was requested during the initial run.
- `source.npy`, only for Compact runs with NumPy input: a lossless copy in the
  original shape and dtype. FITS inputs are referenced, not duplicated.
- `aligned_values.npy` and `aligned_weights.npy`, **Cached mode only**: reusable,
  memory-mapped contributions in ranked order.

Compact mode saves final requested stacks and the information needed to reproduce
them. Its disk use does not grow with the number of exposures, apart from the small
ranking/transform tables (and a native copy for NumPy inputs). Keep the original
FITS files unchanged to generate new percentages. Source size and SHA-256 are
verified before new calculations, and relative paths support moving a complete
observation folder. To relink a moved source:

```python
result = StackResult.open('saved_run', source='/new/location/observation.fits')
pastraPlot(result.group['12'])
# For a file sequence, supply the replacement paths in the original order.
```

For faster repeated selections, or independence from the science source, opt in:

```python
result = stack('observation.fits', method=('drizzle', .8, .5), storage='cached')
```

Cached mode uses about `8 * N * height * width` bytes, where height/width describe
the expanded canvas and N is the accepted count. Existing runs retain their cached
behavior. Both modes use the same float32 resampled samples and float64 sums;
Compact mode does not lower precision or change alignment, ranking, or the grid.
Ordinary groups stream one exposure at a time. Exact median/MAD sigma clipping
uses bounded row tiles in both modes; Compact mode may repeat resampling for
each tile, making Cached preferable for large clipped jobs. Saved group FITS
images open immediately in either mode, even when original files are unavailable.
New group FITS files are written through unique temporary files and atomically
replaced, so failed or concurrent group writes do not expose a partial product.
Sky-background subtraction is only used for alignment and quality measurement.
Science images retain the sky background after any requested detector calibration;
Drizzle additionally scales counts by the
output/input pixel area ratio, as described above. Output grids use reference
pixel coordinates and do not copy potentially invalid source sky WCS.

## Installation

Requires Python 3.10 or newer:

```bash
pip install pastrastack
```

For plotting and Drizzle stacking:

```bash
pip install 'pastrastack[plot,drizzle]'
```

This first release is experimental research software. See the scientific
limitations and calibration requirements below. Distributed under the
BSD 3-Clause license.

For development from this repository:

```bash
python3 -m pip install -e '.[plot,test,drizzle]'
```

## Alignment

```python
from pastrastack import align

alignment = align("observation.fits", frame_indices=[0, 10, 20, 30])
image = alignment.stack()

data = image.data                 # Mean on the full, uncropped union canvas
coverage = image.coverage         # Number of exposures contributing per pixel
print(alignment.reference_index)  # Original zero-based cube index
for frame in alignment.diagnostics:
    print(frame.frame_index, frame.accepted, frame.shift_xy, frame.rotation_deg)
```

`align()` estimates transforms; `.stack()` resamples the original selected frames
once and combines them (bilinear mean by default, optionally Drizzle). This diagnostic stack has no quality selection or ranking.
There is no automatic file writing in this low-level API. The demo below saves
both results and diagnostics.

The default **rigid** model fits translation and rotation, preserving scale.
It detects background-subtracted stellar centroids, generates geometric pair
matches, scores their one-to-one consensus, rejects inconsistent matches, and
refits the accepted matches. Each exposure is matched directly to one common
reference. The default reference prefers more detected stars, then higher peak
signal-to-noise. No exposure-to-exposure drift is accumulated.

By default, three matched stars are required. Known two-star fields can use:

```python
from pastrastack import AlignmentConfig

alignment = align("observation.fits", config=AlignmentConfig(min_matches=2))
```

Two-star fits are flagged as lacking an independent third-star check. Similar
stars can be confused, including a 180-degree permutation; inspect detections
and use `max_rotation_deg` to constrain rotation only when justified by the data.
Sources must be distinct stars: atmospheric speckles within one stellar image
do not independently constrain field rotation. Detection smoothing, separation,
threshold, and optional saturation cutoff are configurable via `DetectionConfig`.
Defaults are starting values in pixels, not a universal instrument calibration.

Star positions now use the validated **signed radius-8 centroid**: a fixed
17×17-pixel window that retains negative background-subtracted samples. Initial
source selection and brightness measurements use a separate radius-5 window.
`DetectionConfig.centroid_radius` defaults to 8 and controls the final position
window; existing explicit values override that default. Edge-clipped windows,
nonpositive signal and centroid shifts exceeding two pixels are rejected.
This improves the stellar positions used by rigid multi-anchor registration.
The separate single-star `model="core"` still uses its local template matcher;
the radius-8 centroid is not a replacement for that algorithm.

For the lower-level `align()` API, request translation explicitly when only
one usable source exists:

```python
alignment = align(
    "observation.fits",
    config=AlignmentConfig(model="translation"),
)
```

That mode uses linear image cross-correlation with subpixel peak refinement.
**It assumes zero rotation; it does not measure or validate rotation.** There
is no automatic fallback from rigid to translation. Unreliable exposures retain
their original indices and rejection reasons and are excluded from the stack.

### Coordinates, edges, and memory

- Cube layout: `(exposure, row, column)`. Positions: zero-based `(x, y)`.
- Each 3x3 matrix maps input coordinates to reference coordinates. Reported
  translation is the matrix offset about the coordinate origin, not the motion
  of the image centre when rotation is present.
- The output canvas contains every accepted exposure's transformed pixel
  footprint. No common-overlap crop is made. Linear interpolation uses a validity
  weight so absent pixels and NaNs do not darken the mean. Uncovered pixels are NaN.
- `image.origin_xy` gives the reference coordinate of output pixel `(0, 0)`.
- Frame rejection and invalid-pixel masking are distinct from trimming the canvas.
- Requested FITS layers are read through Astropy sections, including scaled
  unsigned FITS data. Selected layers are held in memory as float64; select a
  subset for large cubes with `align()`. The public `stack()` pipeline instead
  processes full observations in bounded batches and caches results on disk.
- This is an initial registration implementation, tested on simulated star fields
  and a real translation-only sample. It is not yet a validated scientific
  reduction pipeline for changing speckle patterns, photometry, or astrometry.

## Compare eight Drizzle settings

Open `Markus_project/Test_scripts/compare_drizzle.py` in VS Code and click
**Run Python File**. A 2×4 Matplotlib window compares:

| Row | Output pixel width / original width | Footprints, left to right |
|---|---:|---|
| Top | 0.5 | 0.2, 0.4, 0.6, 0.8 |
| Bottom | 0.25 | 0.2, 0.4, 0.6, 0.8 |

All eight use the same selected exposures and saved subpixel transforms. Half-size
and quarter-size refer to **linear pixel width**, giving 2× and 4× the sampling
along each axis. Each image is drizzled directly from the original pixels.
The axes remain in original/reference pixel coordinates, with linked pan/zoom
and the full field retained. One shared display stretch and pixel-area
normalization make brightness comparable; FITS files retain the actual counts
per output pixel. More sampling does not itself guarantee higher resolution.

The launcher defaults to all 6,422 accepted exposures. Set `PERCENTAGE = 5` for
the best 5%, or change `INPUT_FILE` and `ALIGNMENT_RUN` together to use another
observation. The retained output is organized as:

```text
Test_scripts/
  compare_drizzle.py
  output/
    drizzle_comparison/
      comparison.png
      data/
        footprint*.fits          # Eight stacked images, weights and coverage
        alignment_diagnostics.fits
        processing.json
        alignment/
          processing.json        # Full ranked index list and alignment settings
          ranking.fits           # All frames, transforms and rejection reasons
          source_header.txt
```

`data/alignment/` replaces the old large stack cache for this comparison. Keep
these small support files and the original FITS cube to regenerate any percentage
selection. This folder contains alignment diagnostics only, not a complete
`StackResult` cache. To create an alignment for a new observation, use
`result = stack(input_file)` and set `ALIGNMENT_RUN = result.output_dir`.

`test_stack.py` demonstrates the one-call workflow. The workspace comparison
script `compare_drizzle.py` launches the repository's `PastraStack/Test_scripts/compare_drizzle.py`.
The script streams exposures and creates no per-exposure cache. Each new run
creates a separate `Test_scripts/output/compare_drizzle_*/` folder, with its
preview at the top and scientific data/settings in `data/`.
`--view Test_scripts/output/drizzle_comparison` reopens the retained comparison
without recomputing it. All eight FITS products retain frame IDs and applied
transforms. Pan/zoom is linked across all panels.

## Tests

```bash
python3 -m pytest -q
```

Tests use known synthetic rotations/translations, missing and unrelated stars,
explicit single/two-star handling, invalid frames, expanded footprints, weighted
edges, scaled FITS reads, local-core confidence, brightness-normalized ranking,
Strehl normalization, persistent percentile selections and cached FITS products.
Drizzle tests check independent pixel-overlap calculations, flux and sampling
conventions, rotated footprints, missing coverage and reusable percentile caches.
They require the optional Drizzle dependency; otherwise that module is skipped.
