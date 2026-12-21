"""Empirical, shifted-PSF fitting for binaries and triples.

Follows the Fourier-shifted common-template and optional FWHM=10 high-pass
approach in the user-supplied iterative_psf_fitting scripts. The broken grid
optimizer is replaced with bounded joint least squares. Coordinates are always
zero-based (x, y); array and Fourier shift axes are (y, x).
"""
from dataclasses import dataclass, field
from itertools import combinations
from functools import lru_cache
from pathlib import Path
import time

import numpy as np
from astropy.table import Table
from scipy.fft import next_fast_len
from scipy.ndimage import gaussian_filter, fourier_shift, map_coordinates, spline_filter
from scipy.optimize import least_squares, minimize_scalar, nnls


class PSFFitError(ValueError):
    pass


class PSFEvaluationLimitError(PSFFitError):
    """The solver exhausted its budget, rather than rejecting a fitted model."""
    def __init__(self, budget):
        self.budget = int(budget)
        super().__init__(f'The fit did not converge within {self.budget} solver evaluations. '
                         'Improve the component guesses or PSF reference and try again.')


def marker_position(image, xy, *, automatic=True, neighbours=(), reference=False):
    """Keep a faint-companion click when local centering is unreliable.

    The joint PSF solver refines the position later. Selecting a source must
    never require that it dominate the surrounding cutout.
    """
    point = np.asarray(xy, float)
    if not automatic:
        return tuple(point)
    from .astrometry import centroid, CalibrationError
    distance = min((np.linalg.norm(point-other) for other in neighbours), default=np.inf)
    # A broad, isolated reference can tolerate a larger centering correction
    # than a faint companion sitting on the primary's wing.
    limit = min(7. if reference else 1.5, .25*distance)
    radius = 10 if reference else 6
    if np.isfinite(distance):
        radius = max(3, min(radius, int(distance/2)))
    try:
        measured = centroid(image, point, radius=radius)
        candidate = np.array([measured['x'], measured['y']])
        if np.linalg.norm(candidate-point) <= limit:
            point = candidate
    except CalibrationError:
        pass
    return tuple(point)


@dataclass
class BinaryFit:
    positions: np.ndarray
    amplitudes: np.ndarray
    covariance: np.ndarray
    model: np.ndarray
    residual: np.ndarray
    data: np.ndarray
    origin: tuple
    psf_position: tuple
    radius: int
    highpass_fwhm: float
    rms: float
    evaluations: int
    warnings: list
    method: str = 'psf'
    metadata: dict = field(default_factory=dict)
    psf_width_scale: float = 1.
    psf_width_scale_std: float = 0.
    # Same fitted components before high-pass subtraction, in target pixel units.
    unfiltered_model: np.ndarray | None = field(default=None, repr=False)


def _image(value):
    value = np.asarray(value, dtype=float)
    if value.ndim != 2 or min(value.shape) < 9:
        raise PSFFitError('Supply a two-dimensional stacked image.')
    return value


def _positions(value, shape):
    value = np.asarray(value, dtype=float)
    if (value.ndim != 2 or value.shape[1] != 2 or not np.isfinite(value).all()
            or np.any(value < 0) or np.any(value[:, 0] > shape[1]-1)
            or np.any(value[:, 1] > shape[0]-1)):
        raise PSFFitError('Coordinates must be finite x/y pairs inside the image.')
    return value


def _sample_reference(template, ratio):
    """Match the reference to the target grid, preserving the subpixel origin."""
    if ratio == 1:
        return template
    radius = len(template)//2
    if (radius+.5)*ratio > 512:
        raise PSFFitError('Resampled PSF exceeds 512 px radius. Check the scale ratio or reduce the reference radius.')
    # Express both pixel grids in target pixels, centred on the rounded
    # reference position. The star itself can be off that centre.
    half = int(np.ceil((radius+.5)*ratio-.5))
    if half < 3:
        raise PSFFitError('The resampled reference is too small. Increase the reference radius.')
    dest = np.arange(-half, half+1)
    if ratio < 1:
        # Integrate overlapping pixel areas before decimating a fine PSF.
        # Each column distributes a complete input pixel over its neighbours.
        centre = ratio*np.arange(-radius, radius+1)
        low = np.maximum(dest[:, None]-.5, centre-.5*ratio)
        high = np.minimum(dest[:, None]+.5, centre+.5*ratio)
        overlap = np.maximum(high-low, 0.)/ratio
        return overlap @ template @ overlap.T
    # A coarser reference can be interpolated but cannot supply lost detail.
    grid = np.stack(np.meshgrid(dest, dest, indexing='ij'))/ratio+radius+4
    return map_coordinates(np.pad(template, 4), grid, order=3)


def target_fit_margin(fit_radius, search_radius):
    """Target margin plus the full position search and two guard pixels."""
    return int(fit_radius) + int(np.ceil(search_radius)) + 2


def _fit_region(shape, positions, margin):
    lo = np.floor(positions.min(axis=0)).astype(int)-margin
    hi = np.ceil(positions.max(axis=0)).astype(int)+margin+1
    return np.maximum(lo, 0), np.minimum(hi, shape[::-1])


def _highpass(valid, highpass_fwhm):
    sigma = highpass_fwhm / np.sqrt(8*np.log(2))

    # Normalized convolution with identical support for data and every model.
    # Masked pixels contribute neither zeros nor flux to adjacent samples.
    support = gaussian_filter(valid.astype(float), sigma) if sigma and not valid.all() else None

    def filtered(values):
        if not sigma:
            return values
        if support is None:
            return values-gaussian_filter(values, sigma)
        smooth = gaussian_filter(np.where(valid, values, 0.), sigma)
        return values-np.divide(smooth, support, out=np.zeros_like(smooth), where=support > 0)

    return filtered


def fit_binary(image, components, psf_xy, *, psf_image=None, radius=20,
               fit_radius=20, psf_scale_ratio=None,
               highpass_fwhm=10., search_radius=4., max_nfev=250,
               fit_psf_width=False, progress=None, cancel=None, automatic=False):
    """Fit two or three stars using one isolated empirical reference star.

    Components retain their click order (A, B, C), not brightness order.
    Radius is the reference half-width in reference pixels. fit_radius is
    the independent target margin in output pixels, before search padding.
    psf_scale_ratio is reference / target angular pixel size. An unknown
    ratio assumes equal sampling with a warning for external references.
    Use the same filter and similar observing conditions. ``fit_psf_width=True`` fits one common, flux-normalized width
    multiplier (0.7–1.5) about the reference centre, not each star's diameter.
    This is an empirical shape adjustment, not a pixel-scale correction.
    ``progress`` receives
    improving model evaluations (not necessarily solver iterations).
    With automatic=True, supply only the positions, image(s) and optional known
    scale ratio. Automatic fitting chooses the radii, width and filtering,
    and records diagnostics in result.metadata. Manual settings are ignored.
    """
    if not isinstance(automatic, (bool, np.bool_)):
        raise PSFFitError('automatic must be True or False.')
    if automatic:
        from .auto_psf import automatic_fit
        return automatic_fit(image, components, psf_xy, psf_image=psf_image,
                             psf_scale_ratio=psf_scale_ratio, max_nfev=max_nfev,
                             progress=progress, cancel=cancel)
    return _fit_components(image, components, psf_xy, psf_image=psf_image,
                           radius=radius, fit_radius=fit_radius, psf_scale_ratio=psf_scale_ratio,
                           highpass_fwhm=highpass_fwhm, search_radius=search_radius,
                           max_nfev=max_nfev, fit_psf_width=fit_psf_width,
                           progress=progress, cancel=cancel)


def _fit_components(image, components, psf_xy, *, psf_image, radius, fit_radius,
                    psf_scale_ratio, highpass_fwhm, search_radius, max_nfev,
                    fit_psf_width, progress, cancel, comparison_region=None):
    """Fit on the same pixel grid for all trials, including reduced models."""
    image = _image(image)
    if not isinstance(fit_psf_width, (bool, np.bool_)):
        raise PSFFitError('fit_psf_width must be True or False.')
    reference = image if psf_image is None else _image(psf_image)
    positions = _positions(components, image.shape)
    if comparison_region is None and len(positions) not in (2, 3):
        raise PSFFitError('Select two components for a binary or three for a triple.')
    if any(np.linalg.norm(a-b) < 1 for a, b in combinations(positions, 2)):
        raise PSFFitError('Component guesses must be at least one pixel apart.')
    point = _positions([psf_xy], reference.shape)[0]
    for name, value in (('Reference radius', radius), ('Target fit radius', fit_radius)):
        if not np.isfinite(value) or int(value) != value or not 5 <= value <= 512:
            raise PSFFitError(f'{name} must be a whole number from 5 to 512 pixels.')
    if not np.isfinite(highpass_fwhm) or not 0 <= highpass_fwhm <= 50:
        raise PSFFitError('High-pass FWHM must be between 0 and 50 pixels.')
    if not np.isfinite(search_radius) or not 0 < search_radius <= 20:
        raise PSFFitError('Search radius must be positive and at most 20 pixels.')
    if not isinstance(max_nfev, (int, np.integer)) or max_nfev < 1:
        raise PSFFitError('The number of fit evaluations must be positive.')
    warnings = []
    assumed_scale = psf_scale_ratio is None and psf_image is not None
    if psf_scale_ratio is None:
        if assumed_scale:
            warnings.append('Unknown PSF sampling. Assuming equal pixel scales. Verify the PSF / target scale ratio.')
        psf_scale_ratio = 1.
    if not np.isfinite(psf_scale_ratio) or psf_scale_ratio <= 0:
        raise PSFFitError('PSF / target scale ratio must be finite and positive.')
    if psf_image is None and psf_scale_ratio != 1.:
        raise PSFFitError('A reference from the target image already has the same pixel scale.')
    radius, fit_radius = int(radius), int(fit_radius)
    margin = target_fit_margin(fit_radius, search_radius)
    lo, hi = _fit_region(image.shape, positions, margin) if comparison_region is None else comparison_region
    rx, ry = np.rint(point).astype(int)
    if rx-radius < 0 or ry-radius < 0 or rx+radius >= reference.shape[1] or ry+radius >= reference.shape[0]:
        limit = min(rx, ry, reference.shape[1]-1-rx, reference.shape[0]-1-ry)
        raise PSFFitError(f'The reference cutout crosses an image edge. Maximum reference radius here is {limit} px.')
    if psf_image is None and np.all(point+radius >= lo) and np.all(point-radius < hi):
        raise PSFFitError('Choose an isolated PSF reference farther from the fitted components, or load a separate PSF image.')
    template = reference[ry-radius:ry+radius+1, rx-radius:rx+radius+1].copy()
    if not np.isfinite(template).all():
        raise PSFFitError('The PSF stamp contains masked/nonfinite pixels; choose another reference or radius.')
    yy, xx = np.indices(template.shape)
    edge = np.hypot(xx-radius, yy-radius) >= .8*radius
    plane = np.column_stack((np.ones(template.size), (xx-radius).ravel(), (yy-radius).ravel()))
    background = np.linalg.lstsq(plane[edge.ravel()], template[edge], rcond=None)[0]
    template -= (plane @ background).reshape(template.shape)
    total = template.sum()
    if total <= 0 or template.max() <= 0:
        raise PSFFitError('The selected reference has no positive background-subtracted stellar flux.')
    template = _sample_reference(template, psf_scale_ratio)
    total = template.sum()
    if not np.isfinite(total) or total <= 0:
        raise PSFFitError('The resampled reference has no positive flux. Check its sampling and radius.')
    template /= total
    stamp_radius = len(template)//2
    data = image[lo[1]:hi[1], lo[0]:hi[0]].copy()
    if data.size > 500_000:
        raise PSFFitError('Fitting region exceeds 500,000 pixels. Reduce the target fit radius.')
    valid = np.isfinite(data)
    valid_count = int(valid.sum())
    if valid_count <= 3*len(positions)+int(fit_psf_width)+int(not highpass_fwhm):
        raise PSFFitError('Too few finite pixels in the target fitting region.')
    if not valid.all():
        warnings.append(f'Excluded {data.size-valid_count} masked target pixels.')
    if np.any(positions.min(axis=0) < margin) or np.any(positions.max(axis=0)+margin > np.array(image.shape[::-1])-1):
        warnings.append('The fit uses only the part of the target region inside the image.')
    # The FFT grid must contain the entire template, including wings outside
    # the observed field. Keep periodic replicas beyond the cropped output.
    width_bounds = (.7, 1.5)
    extent = int(np.ceil((stamp_radius+4)*width_bounds[1]))+1 if fit_psf_width else stamp_radius
    padding = extent + int(np.ceil(search_radius)) + 2
    padded = np.zeros(tuple(next_fast_len(k+2*padding) for k in data.shape))
    cy, cx = np.array(padded.shape)//2
    r = stamp_radius
    padded[cy-r:cy+r+1, cx-r:cx+r+1] = template
    fft = np.fft.fftn(padded)
    centre = np.array([cx, cy], dtype=float) + (point-[rx, ry])*psf_scale_ratio
    if fit_psf_width:
        # Dilate about the supplied subpixel centre, keeping that centre fixed.
        # Pad before spline filtering so the stamp boundary has zero exterior.
        coeff = spline_filter(np.pad(template, 4), order=3)
        grid = np.indices((2*extent+1, 2*extent+1), dtype=float)-extent
        offset = (point-[rx, ry])[::-1, None, None]*psf_scale_ratio
        source_centre = stamp_radius+4+offset

    @lru_cache(maxsize=2)
    def width_fft(width):
        if width == 1.:
            return fft
        coords = source_centre+(grid-offset)/width
        stamp = map_coordinates(coeff, coords, order=3, mode='constant',
                                cval=0., prefilter=False)
        total = stamp.sum()
        if not np.isfinite(total) or total <= 0:
            raise PSFFitError('The resized PSF has no positive flux. Choose another reference.')
        # Unit flux separates width from brightness and preserves flux ratios.
        resized = np.zeros_like(padded)
        resized[cy-extent:cy+extent+1, cx-extent:cx+extent+1] = stamp/total
        return np.fft.fftn(resized)
    filtered = _highpass(valid, highpass_fwhm)

    # Work in units of the target peak for better optimization conditioning.
    target = filtered(data)
    scale = max(float(np.ptp(target[valid])), 1e-12)
    target = np.where(valid, target/scale, np.nan)
    n = len(positions)
    calls = 0
    best = np.inf
    last_event = 0.

    # Finite differences change one coordinate or amplitude at a time.
    # Cache only the observed cutouts, never views into large padded arrays.
    @lru_cache(maxsize=12)
    def shifted(x, y, width):
        transform = width_fft(width) if fit_psf_width else fft
        shift = (np.array([x, y])+padding-centre)[::-1]
        plane = np.fft.ifftn(fourier_shift(transform, shift)).real
        return plane[padding:padding+data.shape[0], padding:padding+data.shape[1]].copy()

    def templates(xy, width=1.):
        return np.asarray([shifted(x, y, float(width)) for x, y in xy])

    lower_xy = np.maximum(0, positions-lo-search_radius)
    upper_xy = np.minimum(hi-lo-1, positions-lo+search_radius)
    initial_xy, initial_width = positions-lo, 1.
    if comparison_region is not None and fit_psf_width:
        from .auto_psf import _shape_seed
        initial_xy, amps, initial_width, sky = _shape_seed(
            initial_xy, lower_xy, upper_xy, templates, filtered, target, valid,
            not highpass_fwhm, cancel)
    else:
        columns = np.array([filtered(t)[valid] for t in templates(initial_xy)]).T
        sky = np.median(target[valid]) if not highpass_fwhm else 0.
        amps = nnls(columns, target[valid]-sky)[0]
    params = np.column_stack((np.maximum(amps, 1e-6), initial_xy)).ravel()
    lower = np.column_stack((np.zeros(n), lower_xy)).ravel()
    upper = np.column_stack((np.full(n, np.inf), upper_xy)).ravel()
    if fit_psf_width:
        params = np.r_[params, initial_width]
        lower = np.r_[lower, width_bounds[0]]; upper = np.r_[upper, width_bounds[1]]
    if not highpass_fwhm:
        params = np.r_[params, sky]
        lower = np.r_[lower, -np.inf]; upper = np.r_[upper, np.inf]

    def evaluate(p, emit=True):
        nonlocal calls, best, last_event
        if cancel is not None and cancel.is_set():
            raise PSFFitError('PSF fitting cancelled.')
        stars = p[:3*n].reshape(n, 3)
        width = p[3*n] if fit_psf_width else 1.
        raw_model = np.einsum('i,ijk->jk', stars[:, 0], templates(stars[:, 1:], width))
        model = filtered(raw_model)
        if not highpass_fwhm:
            model += p[-1]
        residual = target-model
        calls += 1
        cost = float(np.mean(residual[valid]**2))
        if emit and cost < best:
            best = cost
            now = time.monotonic()
            if progress is not None and (now-last_event > .15 or calls == 1):
                displayed = np.where(valid, model*scale, np.nan)
                unfiltered = np.where(valid, raw_model*scale, np.nan) if highpass_fwhm else displayed
                progress(dict(evaluation=calls, rms=np.sqrt(cost)*scale, highpass_fwhm=highpass_fwhm,
                              data=target*scale, model=displayed, unfiltered_model=unfiltered, residual=residual*scale,
                              origin=tuple(lo), psf_width_scale=float(width)))
                last_event = now
        return residual[valid]

    def solve(start, budget):
        return least_squares(evaluate, start, bounds=(lower, upper), x_scale='jac',
                             max_nfev=budget, ftol=1e-9, xtol=1e-9, gtol=1e-9)

    # Width and flux can trade off in a broad halo. For slow automatic
    # high-pass trials, hold the provisional positions fixed and solve the
    # linear fluxes at each candidate width. Only the subsequent full joint
    # solve can supply a measurement, its bounds check and its covariance.
    profile_width = (comparison_region is not None and fit_psf_width
                     and highpass_fwhm > 0 and max_nfev >= 100)
    fitted = solve(params, 32 if profile_width else max_nfev)
    restarted = False
    if profile_width and fitted.status == 0:
        start = fitted.x.copy()
        provisional = start[:-1].reshape(n, 3)[:, 1:].copy()
        best_cost = fitted.cost
        observed = target[valid]

        def profile(width):
            nonlocal calls, best_cost, restarted
            if cancel is not None and cancel.is_set():
                raise PSFFitError('PSF fitting cancelled.')
            columns = np.array([filtered(t)[valid] for t in templates(provisional, width)]).T
            flux, norm = nnls(columns, observed)
            calls += 1
            cost = .5*norm**2
            if cost < best_cost:
                start[:-1:3] = flux
                start[-1] = width
                best_cost = cost
                restarted = True
            return cost

        scan = minimize_scalar(profile, bounds=width_bounds, method='bounded',
                               options={'xatol': 1e-5, 'maxiter': 24})
        fitted = solve(start, max_nfev-fitted.nfev-scan.nfev)
    if not fitted.success:
        if fitted.status == 0:
            raise PSFEvaluationLimitError(max_nfev)
        raise PSFFitError('The fit did not converge. Improve the component guesses or PSF reference and try again.')
    p = fitted.x
    if np.any(fitted.active_mask[:3*n:3]):
        raise PSFFitError('A component reached the zero-brightness bound. Check the PSF filter, pixel scale ratio and component positions.')
    if np.any(fitted.active_mask[:3*n]):
        raise PSFFitError('A component reached a position bound. Check its location, sampling and search radius.')
    if fit_psf_width and (fitted.active_mask[3*n] or
                         min(p[3*n]-width_bounds[0], width_bounds[1]-p[3*n]) < .001):
        raise PSFFitError('The shared PSF width reached its 0.7–1.5 limit. Choose a better-matched reference; this fit is not reliable.')
    j = fitted.jac
    if np.linalg.matrix_rank(j) < j.shape[1] or np.linalg.cond(j) > 1e9:
        raise PSFFitError('Components cannot be measured independently with this PSF (degenerate fit).')
    variance = np.sum(fitted.fun**2)/(valid_count-len(p))
    covariance = np.linalg.inv(j.T @ j)*variance
    units = np.ones(len(p)); units[:3*n:3] = scale
    covariance *= units[:, None]*units[None, :]
    stars = p[:3*n].reshape(n, 3)
    xy = stars[:, 1:] + lo
    if any(np.linalg.norm(a-b) < .5 for a, b in combinations(xy, 2)):
        raise PSFFitError('The components collapsed onto the same source; the fit is unresolved.')
    for x, y in np.rint(xy-lo).astype(int):
        if valid[max(y-2,0):y+3, max(x-2,0):x+3].sum() < 6:
            raise PSFFitError('Too few valid pixels around a fitted component. Check the target mask.')
    residual = np.full(data.shape, np.nan)
    residual[valid] = evaluate(p, emit=False)*scale
    processed = target*scale
    warnings += ['Formal fit errors assume independent residuals and the chosen common PSF family; PSF mismatch, template noise, drizzle and filtering correlations are not included.']
    rms = float(np.sqrt(np.mean(residual[valid]**2)))
    if rms > .1*np.max(abs(processed[valid])):
        warnings.append('Large residuals: inspect the template and component choices before using the measurements.')
    result = BinaryFit(xy, stars[:, 0]*scale, covariance[:3*n, :3*n], processed-residual,
                       residual, processed, tuple(lo), tuple(point), radius, float(highpass_fwhm),
                       rms, calls, warnings)
    result.psf_width_scale = float(p[3*n]) if fit_psf_width else 1.
    result.psf_width_scale_std = float(np.sqrt(max(0., covariance[3*n, 3*n]))) if fit_psf_width else 0.
    result.metadata.update(search_radius_pixel=search_radius, fit_radius_pixel=fit_radius, psf_scale_ratio=psf_scale_ratio,
                           psf_scale_assumed=assumed_scale, valid_pixel_count=valid_count,
                           fit_psf_width=bool(fit_psf_width), psf_width_bounds=width_bounds,
                           width_profile_restart=restarted,
                           uncertainty_model='formal; independent residuals; common PSF family'+
                           ('; fitted shared-width covariance included' if fit_psf_width else '; fixed width'))
    # Bounds are per axis, but a diagonal move can take the fit far from
    # the user's marker without either coordinate approaching its bound.
    shifts = np.linalg.norm(result.positions-positions, axis=1)
    result.metadata['marker_shifts_pixel'] = shifts.tolist()
    moved = [f'{label} moved {distance:.2f} px from its marker'
             for label, distance in zip('ABC', shifts) if distance > .9*search_radius]
    if moved:
        note = '. '.join(moved) + f'. Check the peak against the marker (search {search_radius:.2f} px).'
        result.metadata['marker_warning'] = note
        if comparison_region is None:
            result.metadata.update(fit_quality='Uncertain', quality_notes=note)
            result.warnings.insert(0, 'Uncertain. ' + note)
    # Keep the comparison image unmasked for automatic scoring. The display
    # uses the same valid pixels as the fitted model and never reruns the fit.
    if highpass_fwhm or comparison_region is not None:
        raw = np.einsum('i,ijk->jk', result.amplitudes, templates(xy-lo, result.psf_width_scale))
    result.unfiltered_model = np.where(valid, raw, np.nan) if highpass_fwhm else result.model
    if progress is not None:
        progress(dict(evaluation=calls, rms=rms, data=result.data, model=result.model,
                      unfiltered_model=result.unfiltered_model, highpass_fwhm=result.highpass_fwhm,
                      residual=result.residual, origin=result.origin,
                      psf_width_scale=result.psf_width_scale,
                      psf_width_scale_std=result.psf_width_scale_std))
    if comparison_region is not None:
        result.metadata.update(initial_positions=(initial_xy+lo).tolist(),
                               initial_psf_width=initial_width)
        return result, raw
    return result


def _pixel_pair(result, i, j):
    """Exact separation and flux ratio derivatives in (flux, x, y) blocks."""
    delta = result.positions[j] - result.positions[i]
    separation = float(np.linalg.norm(delta))
    first, second = result.amplitudes[[i, j]]
    if not np.isfinite([separation, first, second]).all() or min(separation, first, second) <= 0:
        raise PSFFitError('Measurements require distinct positions and positive fluxes.')
    ratio = second / first
    jac = np.zeros((2, 3*len(result.positions)))
    jac[0, 3*i+1:3*i+3] = -delta / separation
    jac[0, 3*j+1:3*j+3] = delta / separation
    jac[1, 3*i], jac[1, 3*j] = -ratio / first, 1 / first
    return separation, ratio, jac


def pixel_pair_measurements(result):
    """Separation and flux ratio available without a celestial calibration."""
    rows = []
    for i, j in combinations(range(len(result.positions)), 2):
        separation, ratio, jac = _pixel_pair(result, i, j)
        errors = np.sqrt(np.maximum(np.diag(jac @ result.covariance @ jac.T), 0))
        rows.append(dict(component_1=chr(65+i), component_2=chr(65+j),
                         separation_pixel=separation, separation_std_pixel=errors[0],
                         brightness_ratio=ratio, brightness_ratio_std=errors[1]))
    return Table(rows=rows)


def pair_measurements(result, wcs, *, scale_std=0., north_std=0., calibration_scale=None, scale_only=False,
                      provisional=False):
    """All component pairs; PA east of north, flux ratio second/first.

    Fit covariance includes covariance between components. Optional scale/north
    errors are added in quadrature; calibration systematics are not included.
    """
    scale_only = scale_only or provisional
    if not scale_only and (wcs is None or not wcs.has_celestial):
        raise PSFFitError('Calibrate this stack against Gaia or load a FITS with celestial WCS before exporting sky measurements.')
    if scale_only and calibration_scale is None:
        raise PSFFitError('A measured cluster pixel scale is required.')
    if not np.isfinite([scale_std, north_std]).all() or min(scale_std, north_std) < 0:
        raise PSFFitError('Calibration standard deviations must be finite and nonnegative.')
    if calibration_scale is not None and (not np.isfinite(calibration_scale) or calibration_scale <= 0):
        raise PSFFitError('Calibration pixel scale must be finite and positive.')
    celestial = None if scale_only else wcs.celestial
    rows = []
    for i, j in combinations(range(len(result.positions)), 2):
        sep_px, ratio, pixel_jac = _pixel_pair(result, i, j)
        jac = np.zeros((3, pixel_jac.shape[1]))
        jac[2] = pixel_jac[1]
        if scale_only:
            values = np.array([sep_px*calibration_scale, 0., ratio])
            jac[0] = pixel_jac[0]*calibration_scale
        else:
            # One batched WCS transform for the nominal coordinates and the
            # four relevant position derivatives. Flux never enters the WCS.
            step = .001
            offsets = np.eye(4)*step
            samples = result.positions[[i, j]] + np.vstack(
                [np.zeros(4), offsets, -offsets]).reshape(-1, 2, 2)
            sky = celestial.pixel_to_world(samples[..., 0], samples[..., 1]).icrs
            metrics = np.array([sky[:, 0].separation(sky[:, 1]).arcsec,
                                sky[:, 0].position_angle(sky[:, 1]).deg % 360])
            values = np.array([*metrics[:, 0], ratio])
            diff = metrics[:, 1:5] - metrics[:, 5:]
            diff[1] = (diff[1]+180) % 360-180
            jac[:2, [3*i+1, 3*i+2, 3*j+1, 3*j+2]] = diff/(2*step)
        if not np.isfinite(values).all() or not np.isfinite(jac).all() or values[0] <= 0 or values[2] <= 0:
            raise PSFFitError('This calibration does not give finite, distinct sky positions and positive flux ratios.')
        errors2 = np.maximum(np.diag(jac @ result.covariance @ jac.T), 0)
        effective_scale = calibration_scale or values[0]/sep_px
        errors2[0] += (values[0]*scale_std/effective_scale)**2
        errors2[1] += north_std**2
        errors = np.sqrt(errors2)
        if scale_only or result.metadata.get('fake_triple'):
            values[1] = errors[1] = np.nan
        mode = 'provisional_pair_scale_only' if provisional else 'cluster_scale_only' if scale_only else 'celestial_wcs'
        rows.append(_pair_record(result, i, j, sep_px, values, errors, mode, bool(scale_std or north_std)))
    return Table(rows=rows)


def _pair_record(result, i, j, sep_px, values, errors, mode, calibration_errors):
    row = dict(component_1=chr(65+i), component_2=chr(65+j),
               x1_pixel=result.positions[i, 0], y1_pixel=result.positions[i, 1],
               x2_pixel=result.positions[j, 0], y2_pixel=result.positions[j, 1],
               separation_pixel=sep_px, separation_arcsec=values[0],
               separation_std_arcsec=errors[0], position_angle_deg=values[1],
               position_angle_std_deg=errors[1], brightness_ratio=values[2],
               brightness_ratio_std=errors[2], delta_mag=-2.5*np.log10(values[2]),
               delta_mag_std=2.5/np.log(10)*errors[2]/values[2],
               residual_rms=result.rms, pixel_origin=0,
               highpass_fwhm_pixel=result.highpass_fwhm, psf_radius_pixel=result.radius,
               measurement_method='fake_triple_psf' if result.metadata.get('fake_triple') else result.method,
               position_angle_ambiguous=bool(result.metadata.get('fake_triple')),
               psf_scale_assumed=result.metadata.get('psf_scale_assumed', False),
               psf_width_fitted=result.metadata.get('fit_psf_width', False),
               psf_width_scale=result.psf_width_scale if result.method == 'psf' else np.nan,
               psf_width_scale_std=result.psf_width_scale_std if result.method == 'psf' else np.nan,
               uncertainty_model=result.metadata.get('uncertainty_model', 'formal; independent residuals; exact PSF'),
               calibration_uncertainties_included=calibration_errors,
               calibration_mode=mode)
    for key in ('fit_quality', 'quality_notes', 'sampling_source'):
        row[key] = result.metadata.get(key, '')
    for key in ('search_radius_pixel', 'successful_trials', 'attempted_trials',
                'separation_range_pixel', 'flux_ratio_range_fraction', 'min_companion_improvement',
                'comparison_fwhm_pixel', 'core_residual_fraction', 'fit_radius_pixel',
                'psf_scale_ratio', 'valid_pixel_count', 'aperture_radius_pixel',
                'sky_inner_pixel', 'sky_outer_pixel'):
        row[key] = result.metadata.get(key, np.nan)
    return row


def reference_stars(points, *, source='', matches=None, provisional=False):
    """Portable CSV table of measured Gaia references, with explicit origin."""
    rows = []
    for i, point in enumerate(points, 1):
        match = None if matches is None else next((r for r in matches if r['image_index'] == i), None)
        rows.append(dict(source_file=str(source), role='astrometric_reference', reference=str(i),
                         x_pixel=float(point['x']), y_pixel=float(point['y']), pixel_origin=0,
                         sigma_pixel=float(point.get('sigma_px', np.nan)),
                         gaia_source_id='' if match is None else str(match['source_id']),
                         matched=match is not None,
                         match_status='unmatched' if match is None else 'provisional' if provisional else 'matched',
                         gaia_ra_deg=np.nan if match is None else float(match['gaia_ra']),
                         gaia_dec_deg=np.nan if match is None else float(match['gaia_dec']),
                         residual_arcsec=np.nan if match is None else float(match['residual_arcsec'])))
    if not rows:
        raise PSFFitError('Select reference stars first.')
    return Table(rows=rows)


def _identify_pairs(pairs, result, source, psf_source, system_id, system_type):
    pairs['source_file'] = str(source)
    pairs['psf_source_file'] = str(psf_source or source) if result.method == 'psf' else ''
    pairs['system_id'], pairs['system_type'] = str(system_id), str(system_type)
    provisional = bool(np.any(pairs['calibration_mode'] == 'provisional_pair_scale_only'))
    pairs['status'] = ('review' if provisional or result.metadata.get('fake_triple')
                       or result.metadata.get('fit_quality') in ('Uncertain', 'Unreliable') else 'ok')
    pairs['calibration_provisional'] = provisional
    prefix = ''
    if provisional:
        prefix = ('Provisional two-star Gaia identification; mirror parity unresolved. '
                  'Angular separation assumes the candidate identification is correct. ')
    pairs['message'] = prefix + ' '.join(result.warnings)
    pairs['psf_x_pixel'], pairs['psf_y_pixel'] = result.psf_position


def measurement_table(result, wcs=None, *, source, system_id, system_type, psf_source='',
                      observation_folder='', **errors):
    """Single-file measurements retain pixel uncertainties at every calibration level."""
    system_id = system_id.strip()
    if not system_id:
        raise PSFFitError('Enter a System ID before exporting.')
    pixels = pixel_pair_measurements(result)
    if (wcs is not None and wcs.has_celestial) or errors.get('scale_only') or errors.get('provisional'):
        pairs = pair_measurements(result, wcs, **errors)
    else:
        pairs = Table(rows=[
            _pair_record(result, i, j, p['separation_pixel'],
                         (np.nan, np.nan, p['brightness_ratio']),
                         (np.nan, np.nan, p['brightness_ratio_std']), 'pixel_only', False)
            for (i, j), p in zip(combinations(range(len(result.positions)), 2), pixels)
        ])
    _identify_pairs(pairs, result, source, psf_source, system_id, system_type)
    pairs['observation_folder'] = observation_folder
    pairs['separation_std_pixel'] = pixels['separation_std_pixel']
    first = ['system_id', 'observation_folder', 'system_type', 'component_1', 'component_2',
             'separation_pixel', 'separation_std_pixel']
    return pairs[first + [key for key in pairs.colnames if key not in first]]


def export_measurements(directory, result, wcs, references, *, source='', psf_source='', system_id='', system_type='', **errors):
    """Write exactly two CSVs in a new measurement folder; never overwrite."""
    pairs = pair_measurements(result, wcs, **errors)
    _identify_pairs(pairs, result, source, psf_source, system_id, system_type)
    refs = references.copy()
    refs['system_id'] = str(system_id)
    if not len(refs):
        raise PSFFitError('No reference-star coordinates are available for this calibration.')
    return write_measurement_tables(directory, refs, pairs)


def write_measurement_tables(directory, refs, pairs):
    """Atomically clean up a failed two-table export; never replace a folder."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    try:
        refs.write(directory/'reference_stars.csv', format='ascii.csv')
        pairs.write(directory/'binary_measurements.csv', format='ascii.csv')
    except Exception:
        for name in ('reference_stars.csv', 'binary_measurements.csv'):
            (directory/name).unlink(missing_ok=True)
        directory.rmdir()
        raise
    return directory


def write_measurement_csv(path, pairs, *, append=False):
    """Merge a fit into a measurement log without re-parsing previous numbers."""
    import csv
    import tempfile

    path = Path(path)
    fields = list(pairs.colnames)
    rows = []
    encoding = 'utf-8'
    if append:
        original = path.stat()
        with path.open(encoding=encoding, newline='') as stream:
            if stream.read(1) == '\ufeff':
                encoding = 'utf-8-sig'
            else:
                stream.seek(0)
            reader = csv.reader(stream, strict=True)
            required = {'system_id', 'source_file', 'component_1', 'component_2',
                        'separation_pixel', 'brightness_ratio'}
            try:
                header = next(reader, [])
                if not required.issubset(header) or len(set(header)) != len(header) or '' in header:
                    raise PSFFitError('Choose a PastraStack measurement CSV created with Export to CSV or binary_measurements.csv.')
                fields = header + [key for key in fields if key not in header]
                for row in reader:
                    if not row:
                        continue
                    if len(row) != len(header):
                        raise PSFFitError(f'Unexpected column count at line {reader.line_num}. The CSV is unchanged.')
                    rows.append(dict(zip(header, row)))
            except csv.Error as exc:
                raise PSFFitError(f'Invalid measurement CSV at line {reader.line_num}.') from exc

    def cell(value):
        if np.ma.is_masked(value):
            return ''
        if isinstance(value, (float, np.floating)) and not np.isfinite(value):
            return ''
        return str(value)

    rows.extend({key: cell(row[key]) for key in pairs.colnames} for row in pairs)
    rows.sort(key=lambda row: row['system_id'].strip().casefold())
    stream = tempfile.NamedTemporaryFile(mode='w', dir=path.parent, encoding=encoding,
                                         newline='', delete=False)
    temporary = Path(stream.name)
    try:
        with stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        if append:
            current = path.stat()
            if (current.st_ino, current.st_mtime_ns, current.st_size) != (
                    original.st_ino, original.st_mtime_ns, original.st_size):
                raise PSFFitError('The CSV changed during export. Please try adding the measurement again.')
            temporary.chmod(original.st_mode & 0o777)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
