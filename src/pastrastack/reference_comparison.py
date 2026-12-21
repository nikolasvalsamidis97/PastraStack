"""Compare empirical references on one fixed target fitting problem.

No reference averaging, truth-based ranking, or detector-coordinate inference
from cropped images. This module has no GUI dependencies.
"""
from dataclasses import dataclass, field, replace
from itertools import combinations
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, median_filter

from .binary_psf import marker_position
from .measurement_batch import check_psf_filters, file_stamp, fit_system, psf_filter, psf_sampling


@dataclass
class ReferenceComparison:
    path: str
    point: tuple | None = None
    stamp: np.ndarray | None = None
    fit: object = None
    options: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)
    error: str = ''
    source_stamp: list | None = None
    score: float | None = None
    current: bool = False


@dataclass(frozen=True)
class ReferenceSpread:
    pair: str
    count: int
    low: float
    high: float
    fraction: float

    @property
    def disagrees(self):
        # Round off floating-point noise at exactly five percent.
        return round(self.fraction, 12) > .05


def reference_spread(rows):
    """Largest pairwise relative range among successfully scored references."""
    fits = [row.fit for row in rows if row.fit is not None and row.score is not None]
    if len(fits) < 2:
        return None
    flux = np.array([fit.amplitudes for fit in fits])
    spreads = []
    for i, j in combinations(range(flux.shape[1]), 2):
        ratios = flux[:, j]/flux[:, i]
        spreads.append(ReferenceSpread(f"{'ABC'[j]}/{'ABC'[i]}", len(fits),
                                       float(ratios.min()), float(ratios.max()),
                                       float(np.ptp(ratios)/np.median(ratios))))
    return max(spreads, key=lambda item: item.fraction)


def assess_reference(fit, spread):
    """Overlay a completed comparison on the original single-reference result."""
    if spread is None or not spread.disagrees:
        return fit
    meta = fit.metadata
    old = meta.get('fit_quality')
    grade = 'Unreliable' if old in ('Uncertain', 'Unreliable') else 'Uncertain'
    note = (f'{spread.count} references disagree. {spread.pair} spread '
            f'{spread.fraction:.1%} of median in the fixed comparison (>5%).')
    previous = meta.get('quality_notes', '')
    summary = note if old == 'Good' or not previous else note+' '+previous
    # Keep unrelated solver and sampling warnings. Replace the old grade,
    # including the optimistic Good summary, in the exported message.
    warnings = [w for w in fit.warnings if w != previous and not w.startswith(f'{old}. ')]
    return replace(fit, warnings=[f'{grade}. {summary}', *warnings],
                   metadata=dict(meta, fit_quality=grade, quality_notes=summary,
                                 reference_count=spread.count, reference_pair=spread.pair,
                                 reference_range_fraction=spread.fraction))


def reference_files(folder, *, target_path=None, current_path=None):
    """Only the chosen directory; do not silently descend into raw archives."""
    paths = sorted((p.resolve() for p in Path(folder).iterdir() if p.is_file()
                    and p.name.lower().endswith(('.fits', '.fit', '.fts', '.fits.gz', '.fit.gz', '.fts.gz'))),
                   key=lambda p:p.name.casefold())
    target = Path(target_path).resolve() if target_path else None
    paths = [p for p in dict.fromkeys(paths) if p != target]
    if current_path:
        current = Path(current_path).resolve()
        if current != target and current not in paths:
            paths.insert(0, current)
    return paths


def fixed_options(baseline):
    """Freeze automatic fit choices so residual comparisons use one filter."""
    meta = baseline.metadata
    return dict(automatic=False, psf_radius=baseline.radius,
                fit_radius=meta['fit_radius_pixel'], search_radius=meta['search_radius_pixel'],
                highpass_fwhm=baseline.highpass_fwhm,
                fit_psf_width=meta.get('fit_psf_width', True),
                psf_scale_ratio=meta.get('psf_scale_ratio', 1.))


def reference_point(image, header):
    """Use explicit crop coordinates when present, otherwise find a stellar peak."""
    if 'PSFX' in header and 'PSFY' in header:
        point = np.array([header['PSFX'], header['PSFY']], dtype=float)
        if not (np.isfinite(point).all() and (point >= 0).all()
                and point[0] < image.shape[1] and point[1] < image.shape[0]):
            raise ValueError('PSFX/PSFY lie outside the reference image.')
        return tuple(point), 'Star position from PSFX/PSFY (image coordinates).'
    finite = np.isfinite(image)
    background = np.median(image[finite])
    # Median rejection for finding only; fit the untouched original pixels.
    smooth = gaussian_filter(median_filter(np.where(finite, image, background), 3), 1.)
    y, x = np.unravel_index(np.argmax(smooth), smooth.shape)
    if smooth[y, x] <= background:
        raise ValueError('No stellar peak found in reference image.')
    return marker_position(image, (x, y), reference=True), 'Star located automatically; inspect isolation.'


def load_reference(path, target_header, target_path, point=None):
    """Shared image, passband, instrument and star checks for both folder tools."""
    reference, header = fits.getdata(path, header=True, memmap=False)
    if reference.ndim != 2 or min(reference.shape) < 9 or not np.isfinite(reference).any():
        raise ValueError('Requires a two-dimensional stacked reference image.')
    target_band, band = psf_filter(target_path, target_header), psf_filter(path, header)
    check_psf_filters(target_band, band)
    instrument = str(target_header.get('INSTRUME', '')).strip()
    other = str(header.get('INSTRUME', '')).strip()
    if instrument and other and instrument.casefold() != other.casefold():
        raise ValueError(f'Instrument mismatch: {instrument} / {other}.')
    note = ''
    if point is None:
        point, note = reference_point(reference, header)
    return reference, header, tuple(point), note, band if target_band else ''


def compare_reference(path, image, target_header, target_path, components, kind, options,
                      *, target_scale=None, point=None, cancel=None, current=False, preview_only=False):
    row = ReferenceComparison(str(Path(path).resolve()), current=current)
    try:
        row.source_stamp = file_stamp(path)
        reference, header, point, note, band = load_reference(path, target_header, target_path, point)
        row.notes.append(f'Filter {band}' if band else 'Filter compatibility unknown.')
        row.notes.append('Original CCD position unavailable; no position ranking.')
        if note:
            row.notes.append(note)
        row.point = tuple(point)
        x, y = np.round(point).astype(int)
        available = min(x, y, reference.shape[1]-1-x, reference.shape[0]-1-y)
        if available < 5:
            raise ValueError('Reference star is too near the image edge.')
        if preview_only:
            radius = min(80,available)
            row.stamp = reference[y-radius:y+radius+1,x-radius:x+radius+1].copy()
            if file_stamp(path) != row.source_stamp:
                raise ValueError('Reference file changed while loading; reopen the chooser.')
            return row
        same_image = bool(target_path and Path(row.path) == Path(target_path).resolve())
        ratio = 1. if same_image else psf_sampling(target_header, header, target_scale=target_scale)
        calibrated_sampling = ratio is not None
        retain_current_scale = current and options is not None and options.get('psf_scale_ratio') is not None
        if options is None:
            from .auto_psf import _plan
            plan, core, _ = _plan(image,np.asarray(components),reference,np.asarray(point),ratio,same_image)
            options = dict(automatic=False,psf_radius=plan['radius'],fit_radius=plan['fit_radius'],
                           search_radius=plan['search_radius'],fit_psf_width=plan['fit_psf_width'],
                           psf_scale_ratio=plan['psf_scale_ratio'],highpass_fwhm=core)
        if same_image:
            row.notes.append('Reference from target image · same sampling.')
        elif retain_current_scale:
            ratio = options['psf_scale_ratio']
            row.notes.append(f'Current fit sampling retained ({ratio:.4g}).')
        elif ratio is None:
            # Use the existing automatic fitter's sampling estimate, but freeze
            # target area and high-pass filter across the entire comparison.
            # A user-specified scale belongs to the current reference only.
            from .auto_psf import _plan
            plan, _, _ = _plan(image,np.asarray(components),reference,np.asarray(point),None,False)
            ratio = plan['psf_scale_ratio']
            row.notes.append(f'Sampling estimated from profiles ({ratio:.4g}); not calibrated.')
        else:
            row.notes.append(f'PSF / target scale {ratio:.4g}')
        # Keep comparable physical support while retaining each file's sampling.
        radius = max(5, int(round(options['psf_radius']*(options.get('psf_scale_ratio') or 1.)/ratio)))
        if radius > available:
            row.notes.append(f'Reference support limited by image edge ({available} px).')
            radius = available
        row.options = {**options, 'psf_radius': radius, 'psf_scale_ratio': ratio}
        row.stamp = reference[y-radius:y+radius+1, x-radius:x+radius+1].copy()
        row.fit = fit_system(image, kind, components, row.point, psf_image=None if same_image else reference,
                             options=row.options, cancel=cancel)
        row.fit.metadata['reference_comparison'] = True
        if row.fit.metadata.get('marker_warning'):
            row.notes.append(row.fit.metadata['marker_warning'])
        if row.fit.metadata.get('evaluation_limit_retry'):
            row.notes.append('Converged after an extended fit (up to 1,000 solver evaluations).')
        if not calibrated_sampling:
            warning = 'Reference sampling is uncalibrated; retained or profile-estimated resampling was used.'
            row.fit.warnings.append(warning)
        if not band:
            row.fit.warnings.append('Reference filter compatibility could not be verified.')
        row.notes.extend(w for w in row.fit.warnings if w.startswith('Large residuals:'))
        if file_stamp(path) != row.source_stamp:
            raise ValueError('Reference file changed during comparison; run again.')
    except Exception as exc:
        row.error = str(exc)
        row.fit = None
    return row


def score_comparison(rows):
    """Score all fits on identical target pixels; never compare unlike filters."""
    valid = [r for r in rows if r.fit is not None]
    for row in rows:
        row.score = None
    if not valid:
        return None
    first = valid[0].fit
    if any(r.fit.residual.shape != first.residual.shape or r.fit.origin != first.origin
           or r.fit.highpass_fwhm != first.highpass_fwhm for r in valid):
        return None
    mask = np.logical_and.reduce([np.isfinite(r.fit.residual) for r in valid])
    if not mask.any():
        return None
    for row in valid:
        row.score = float(np.sqrt(np.mean(row.fit.residual[mask]**2)))
    return min(valid, key=lambda r:r.score)
