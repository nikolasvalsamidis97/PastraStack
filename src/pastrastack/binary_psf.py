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
from scipy.ndimage import gaussian_filter, fourier_shift, map_coordinates, spline_filter
from scipy.optimize import least_squares, nnls


class PSFFitError(ValueError):
    pass


def marker_position(image, xy, *, automatic=True, neighbours=()):
    """Keep a faint-companion click when local centering is unreliable.

    The joint PSF solver refines the position later. Selecting a source must
    never require that it dominate the surrounding cutout.
    """
    point = np.asarray(xy, float)
    if not automatic:
        return tuple(point)
    from .astrometry import centroid, CalibrationError
    distance = min((np.linalg.norm(point-other) for other in neighbours), default=np.inf)
    limit = min(1.5, .25*distance)
    radius = max(3, min(6, int(distance/2))) if np.isfinite(distance) else 6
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


def fit_binary(image, components, psf_xy, *, psf_image=None, radius=20,
               highpass_fwhm=10., search_radius=4., max_nfev=250,
               fit_psf_width=False, progress=None, cancel=None):
    """Fit two or three stars using one isolated empirical reference star.

    Components retain their click order (A, B, C), not brightness order.
    External PSFs must have the same sampling, filter and similar observing
    conditions. ``fit_psf_width=True`` fits one common, flux-normalized width
    multiplier (0.7–1.5) about the reference centre, not each star's diameter.
    This is an empirical shape adjustment, not a pixel-scale correction.
    ``progress`` receives
    improving model evaluations (not necessarily solver iterations).
    """
    image = _image(image)
    if not isinstance(fit_psf_width, (bool, np.bool_)):
        raise PSFFitError('fit_psf_width must be True or False.')
    reference = image if psf_image is None else _image(psf_image)
    positions = _positions(components, image.shape)
    if len(positions) not in (2, 3):
        raise PSFFitError('Select two components for a binary or three for a triple.')
    if any(np.linalg.norm(a-b) < 1 for a, b in combinations(positions, 2)):
        raise PSFFitError('Component guesses must be at least one pixel apart.')
    point = _positions([psf_xy], reference.shape)[0]
    if (not np.isfinite(radius) or int(radius) != radius or not 5 <= radius <= 80
            or not np.isfinite(highpass_fwhm) or not 0 <= highpass_fwhm <= 50
            or not np.isfinite(search_radius) or not 0 < search_radius <= 20
            or not isinstance(max_nfev, (int, np.integer)) or max_nfev < 1):
        raise PSFFitError('Use radius 5–80 px, smoothing FWHM 0–50 px, and search radius 0–20 px.')
    radius = int(radius)
    rx, ry = np.rint(point).astype(int)
    if rx-radius < 0 or ry-radius < 0 or rx+radius >= reference.shape[1] or ry+radius >= reference.shape[0]:
        raise PSFFitError('The PSF reference is too close to an edge for this stamp radius.')
    if psf_image is None and np.any(np.max(abs(positions-point), axis=1) < 2*radius+search_radius):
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
    template /= total
    margin = radius + int(np.ceil(search_radius)) + 2
    lo = np.floor(positions.min(axis=0)).astype(int)-margin
    hi = np.ceil(positions.max(axis=0)).astype(int)+margin+1
    if np.any(lo < 0) or hi[0] > image.shape[1] or hi[1] > image.shape[0]:
        raise PSFFitError('The component fitting region reaches an image edge; reduce the stamp/search radius.')
    data = image[lo[1]:hi[1], lo[0]:hi[0]].copy()
    if data.size > 500_000:
        raise PSFFitError('Components are too far apart for a joint fit; choose a smaller fitting region.')
    if not np.isfinite(data).all():
        raise PSFFitError('The fitting region contains masked/nonfinite pixels; select an interior region.')
    # Padding prevents a shifted PSF from periodically wrapping across the ROI.
    padding = margin
    padded = np.zeros(np.array(data.shape)+2*padding)
    cy, cx = np.array(data.shape)//2 + padding
    padded[cy-radius:cy+radius+1, cx-radius:cx+radius+1] = template
    fft = np.fft.fftn(padded)
    centre = np.array([cx, cy], dtype=float) + point-[rx, ry]
    width_bounds = (.7, 1.5)
    if fit_psf_width:
        # Dilate about the supplied subpixel centre, keeping that centre fixed.
        # Pad before spline filtering so the stamp boundary has zero exterior.
        coeff = spline_filter(np.pad(template, 4), order=3)
        extent = int(np.ceil((radius+4)*width_bounds[1]))+1
        grid = np.indices((2*extent+1, 2*extent+1), dtype=float)-extent
        offset = (point-[rx, ry])[::-1, None, None]
        source_centre = radius+4+offset

    @lru_cache(maxsize=4)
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
    sigma = highpass_fwhm / np.sqrt(8*np.log(2))

    def filtered(values):
        return values-gaussian_filter(values, sigma) if sigma else values

    # Work in units of the target peak for better optimization conditioning.
    scale = max(float(np.ptp(filtered(data))), 1e-12)
    target = filtered(data)/scale
    n = len(positions)
    calls = 0
    best = np.inf
    last_event = 0.

    def templates(xy, width=1.):
        transform = width_fft(float(width)) if fit_psf_width else fft
        return np.asarray([np.fft.ifftn(fourier_shift(transform, (p+padding-centre)[::-1])).real[
            padding:padding+data.shape[0], padding:padding+data.shape[1]] for p in xy])

    initial_templates = templates(positions-lo)
    columns = np.array([filtered(t).ravel() for t in initial_templates]).T
    initial_target = target if sigma else target-np.median(target)
    amps = np.maximum(nnls(columns, initial_target.ravel())[0], 1e-6)
    params = np.column_stack((amps, positions-lo)).ravel()
    lower = np.column_stack((np.zeros(n), positions-lo-search_radius)).ravel()
    upper = np.column_stack((np.full(n, np.inf), positions-lo+search_radius)).ravel()
    if fit_psf_width:
        params = np.r_[params, 1.]
        lower = np.r_[lower, width_bounds[0]]; upper = np.r_[upper, width_bounds[1]]
    if not sigma:
        params = np.r_[params, np.median(target)]
        lower = np.r_[lower, -np.inf]; upper = np.r_[upper, np.inf]

    def evaluate(p, emit=True):
        nonlocal calls, best, last_event
        if cancel is not None and cancel.is_set():
            raise PSFFitError('PSF fitting cancelled.')
        stars = p[:3*n].reshape(n, 3)
        width = p[3*n] if fit_psf_width else 1.
        model = filtered(np.einsum('i,ijk->jk', stars[:, 0], templates(stars[:, 1:], width)))
        if not sigma:
            model += p[-1]
        residual = target-model
        calls += 1
        cost = float(np.mean(residual**2))
        if emit and cost < best:
            best = cost
            now = time.monotonic()
            if progress is not None and (now-last_event > .15 or calls == 1):
                progress(dict(evaluation=calls, rms=np.sqrt(cost)*scale,
                              data=target*scale, model=model*scale, residual=residual*scale,
                              origin=tuple(lo), psf_width_scale=float(width)))
                last_event = now
        return residual.ravel()

    fitted = least_squares(evaluate, params, bounds=(lower, upper), x_scale='jac',
                           max_nfev=max_nfev, ftol=1e-9, xtol=1e-9, gtol=1e-9)
    if not fitted.success:
        raise PSFFitError('The fit did not converge. Improve the component guesses or PSF reference and try again.')
    p = fitted.x
    if np.any(fitted.active_mask[:3*n]):
        raise PSFFitError('A component reached a position or zero-brightness bound. Re-select it or increase search radius.')
    if fit_psf_width and (fitted.active_mask[3*n] or
                         min(p[3*n]-width_bounds[0], width_bounds[1]-p[3*n]) < .001):
        raise PSFFitError('The shared PSF width reached its 0.7–1.5 limit. Choose a better-matched reference; this fit is not reliable.')
    j = fitted.jac
    if np.linalg.matrix_rank(j) < j.shape[1] or np.linalg.cond(j) > 1e9:
        raise PSFFitError('Components cannot be measured independently with this PSF (degenerate fit).')
    variance = np.sum(fitted.fun**2)/(target.size-len(p))
    covariance = np.linalg.inv(j.T @ j)*variance
    units = np.ones(len(p)); units[:3*n:3] = scale
    covariance *= units[:, None]*units[None, :]
    stars = p[:3*n].reshape(n, 3)
    xy = stars[:, 1:] + lo
    if any(np.linalg.norm(a-b) < .5 for a, b in combinations(xy, 2)):
        raise PSFFitError('The components collapsed onto the same source; the fit is unresolved.')
    residual = evaluate(p, emit=False).reshape(data.shape)*scale
    processed = target*scale
    warnings = ['Formal fit errors assume independent residuals and the chosen common PSF family; PSF mismatch, template noise, drizzle and filtering correlations are not included.']
    rms = float(np.sqrt(np.mean(residual**2)))
    if rms > .1*np.max(abs(processed)):
        warnings.append('Large residuals: inspect the template and component choices before using the measurements.')
    result = BinaryFit(xy, stars[:, 0]*scale, covariance[:3*n, :3*n], processed-residual,
                       residual, processed, tuple(lo), tuple(point), radius, float(highpass_fwhm),
                       rms, calls, warnings)
    result.psf_width_scale = float(p[3*n]) if fit_psf_width else 1.
    result.psf_width_scale_std = float(np.sqrt(max(0., covariance[3*n, 3*n]))) if fit_psf_width else 0.
    result.metadata.update(fit_psf_width=bool(fit_psf_width), psf_width_bounds=width_bounds,
                           uncertainty_model='formal; independent residuals; common PSF family'+
                           ('; fitted shared-width covariance included' if fit_psf_width else '; fixed width'))
    if progress is not None:
        progress(dict(evaluation=calls, rms=rms, data=result.data, model=result.model,
                      residual=result.residual, origin=result.origin,
                      psf_width_scale=result.psf_width_scale,
                      psf_width_scale_std=result.psf_width_scale_std))
    return result


def pixel_pair_measurements(result):
    """Separation and flux ratio available without a celestial calibration."""
    rows = []
    n = len(result.positions)
    for i, j in combinations(range(n), 2):
        delta = result.positions[j] - result.positions[i]
        separation = float(np.linalg.norm(delta))
        first, second = result.amplitudes[[i, j]]
        if separation <= 0 or first <= 0 or second <= 0:
            raise PSFFitError('Measurements require distinct positions and positive fluxes.')
        ratio = second / first
        jac = np.zeros((2, 3*n))
        jac[0, 3*i+1:3*i+3] = -delta / separation
        jac[0, 3*j+1:3*j+3] = delta / separation
        jac[1, 3*i], jac[1, 3*j] = -second / first**2, 1 / first
        errors = np.sqrt(np.maximum(np.diag(jac @ result.covariance @ jac.T), 0))
        rows.append(dict(component_1=chr(65+i), component_2=chr(65+j),
                         separation_pixel=separation, separation_std_pixel=errors[0],
                         brightness_ratio=ratio, brightness_ratio_std=errors[1]))
    return Table(rows=rows)


def pair_measurements(result, wcs, *, scale_std=0., north_std=0., calibration_scale=None, scale_only=False):
    """All component pairs; PA east of north, flux ratio second/first.

    Fit covariance includes covariance between components. Optional scale/north
    errors are added in quadrature; calibration systematics are not included.
    """
    if not scale_only and (wcs is None or not wcs.has_celestial):
        raise PSFFitError('Calibrate this stack against Gaia or load a FITS with celestial WCS before exporting sky measurements.')
    if scale_only and calibration_scale is None:
        raise PSFFitError('A measured cluster pixel scale is required.')
    if not np.isfinite([scale_std, north_std]).all() or min(scale_std, north_std) < 0:
        raise PSFFitError('Calibration standard deviations must be finite and nonnegative.')
    if calibration_scale is not None and (not np.isfinite(calibration_scale) or calibration_scale <= 0):
        raise PSFFitError('Calibration pixel scale must be finite and positive.')
    p = np.column_stack((result.amplitudes, result.positions)).ravel()
    rows = []
    for i, j in combinations(range(len(result.positions)), 2):
        def metrics(values):
            s = values.reshape(-1, 3)
            if scale_only:
                return np.array([np.linalg.norm(s[j, 1:]-s[i, 1:])*calibration_scale,
                                 0., s[j, 0]/s[i, 0]])
            sky = wcs.celestial.pixel_to_world(s[[i, j], 1], s[[i, j], 2]).icrs
            return np.array([sky[0].separation(sky[1]).arcsec,
                             sky[0].position_angle(sky[1]).deg % 360,
                             s[j, 0]/s[i, 0]])
        values = metrics(p)
        if not np.isfinite(values).all() or values[0] <= 0 or values[2] <= 0:
            raise PSFFitError('This calibration does not give finite, distinct sky positions and positive flux ratios.')
        jac = np.zeros((3, len(p)))
        for k in range(len(p)):
            step = max(abs(p[k])*1e-5, 1e-4) if k % 3 == 0 else .001
            plus, minus = p.copy(), p.copy()
            plus[k] += step; minus[k] -= step
            diff = metrics(plus)-metrics(minus)
            diff[1] = (diff[1]+180) % 360-180
            jac[:, k] = diff/(2*step)
        errors2 = np.maximum(np.diag(jac @ result.covariance @ jac.T), 0)
        sep_px = float(np.linalg.norm(result.positions[j]-result.positions[i]))
        effective_scale = calibration_scale or values[0]/sep_px
        errors2[0] += (values[0]*scale_std/effective_scale)**2
        errors2[1] += north_std**2
        errors = np.sqrt(errors2)
        if scale_only:
            values[1] = errors[1] = np.nan
        rows.append(dict(component_1=chr(65+i), component_2=chr(65+j),
                         x1_pixel=result.positions[i, 0], y1_pixel=result.positions[i, 1],
                         x2_pixel=result.positions[j, 0], y2_pixel=result.positions[j, 1],
                         separation_pixel=sep_px, separation_arcsec=values[0],
                         separation_std_arcsec=errors[0], position_angle_deg=values[1],
                         position_angle_std_deg=errors[1], brightness_ratio=values[2],
                         brightness_ratio_std=errors[2], delta_mag=-2.5*np.log10(values[2]),
                         delta_mag_std=2.5/np.log(10)*errors[2]/values[2],
                         residual_rms=result.rms, pixel_origin=0,
                         highpass_fwhm_pixel=result.highpass_fwhm, psf_radius_pixel=result.radius,
                         measurement_method=result.method,
                         psf_width_fitted=result.metadata.get('fit_psf_width', False),
                         psf_width_scale=result.psf_width_scale if result.method == 'psf' else np.nan,
                         psf_width_scale_std=result.psf_width_scale_std if result.method == 'psf' else np.nan,
                         uncertainty_model=result.metadata.get('uncertainty_model', 'formal; independent residuals; exact PSF'),
                         calibration_uncertainties_included=bool(scale_std or north_std),
                         calibration_mode='cluster_scale_only' if scale_only else 'celestial_wcs'))
        for key in ('aperture_radius_pixel', 'sky_inner_pixel', 'sky_outer_pixel'):
            rows[-1][key] = result.metadata.get(key, np.nan)
    return Table(rows=rows)


def reference_stars(points, *, source='', matches=None):
    """Portable CSV table of measured Gaia references, with explicit origin."""
    rows = []
    for i, point in enumerate(points, 1):
        match = None if matches is None else next((r for r in matches if r['image_index'] == i), None)
        rows.append(dict(source_file=str(source), role='astrometric_reference', reference=str(i),
                         x_pixel=float(point['x']), y_pixel=float(point['y']), pixel_origin=0,
                         sigma_pixel=float(point.get('sigma_px', np.nan)),
                         gaia_source_id='' if match is None else str(match['source_id']),
                         matched=match is not None,
                         gaia_ra_deg=np.nan if match is None else float(match['gaia_ra']),
                         gaia_dec_deg=np.nan if match is None else float(match['gaia_dec']),
                         residual_arcsec=np.nan if match is None else float(match['residual_arcsec'])))
    if not rows:
        raise PSFFitError('Select reference stars first.')
    return Table(rows=rows)


def export_measurements(directory, result, wcs, references, *, source='', psf_source='', system_id='', system_type='', **errors):
    """Write exactly two CSVs in a new measurement folder; never overwrite."""
    pairs = pair_measurements(result, wcs, **errors)
    pairs['source_file'] = str(source)
    pairs['psf_source_file'] = str(psf_source or source) if result.method == 'psf' else ''
    pairs['system_id'], pairs['system_type'] = str(system_id), str(system_type)
    pairs['status'] = 'ok'
    pairs['psf_x_pixel'], pairs['psf_y_pixel'] = result.psf_position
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
