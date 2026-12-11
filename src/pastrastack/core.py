"""Local sharp-core registration, kept separate from image-quality ranking."""

from dataclasses import dataclass, field

import numpy as np
from astropy.stats import sigma_clipped_stats
from scipy.ndimage import median_filter
from scipy.signal import fftconvolve

from .registration import match_translation


@dataclass(frozen=True)
class CoreConfig:
    search_radius: float = 8.0
    aperture_radius: float = 20.0
    template_sigma: float = 1.0
    min_snr: float = 5.0
    min_peak_ratio: float = 1.05
    saturation: float | None = None
    reference_xy: tuple[float, float] | None = None
    optics_filter: bool = False
    peak_oversample: int = 4
    _optics_kernel: np.ndarray | None = field(default=None, repr=False, compare=False)
    _quality_bad_pixels: np.ndarray | None = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        if self.peak_oversample not in (2, 4):
            raise ValueError('peak_oversample must be 2 or 4')
        for name in ('search_radius', 'aperture_radius', 'template_sigma', 'min_snr'):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f'{name} must be positive and finite')
        if not np.isfinite(self.min_peak_ratio) or self.min_peak_ratio < 1:
            raise ValueError('min_peak_ratio must be finite and >= 1')
        if self.saturation is not None and not np.isfinite(self.saturation):
            raise ValueError('saturation must be finite')
        if self.reference_xy is not None:
            xy = np.asarray(self.reference_xy)
            if xy.shape != (2,) or not np.isfinite(xy).all():
                raise ValueError('reference_xy must contain finite (x, y) coordinates')


@dataclass(frozen=True)
class CoreMeasurement:
    xy: np.ndarray
    snr: float
    peak_ratio: float
    peak: float
    flux: float
    background: float

    @property
    def quality(self):
        return self.peak / self.flux


def background_stats(frame):
    finite = frame[np.isfinite(frame)]
    if not finite.size:
        raise ValueError('No finite pixels')
    _, background, noise = sigma_clipped_stats(finite, sigma=3)
    return float(background), float(noise)


def locate_core(frame, predicted_xy, config, *, background=None, noise=None):
    """Match a narrow Gaussian kernel locally, then refine its peak subpixel.

    The Gaussian is a registration template, not a diffraction/ideal PSF.
    Confidence measures are diagnostics, not calibrated probabilities.
    By default quality uses the unfiltered sampled peak / background-subtracted
    aperture flux, independently of the matching amplitude/SNR. The opt-in
    optics experiment uses a PSF kernel and Fourier peak refinement, and returns
    that filtered peak over the original aperture flux as a distinct metric.
    """
    frame = np.asarray(frame, dtype=float)
    if background is None or noise is None:
        background, noise = background_stats(frame)
    x, y = np.asarray(predicted_xy, dtype=float)
    if not (0 <= x < frame.shape[1] and 0 <= y < frame.shape[0]):
        raise ValueError('Predicted reference star is outside the exposure')
    if config.optics_filter:
        if config._optics_kernel is None:
            raise ValueError('Optics filtering requires stack() with a theoretical PSF or sufficient instrument metadata.')
        kernel = config._optics_kernel
        radius = kernel.shape[0]//2
    else:
        radius = int(np.ceil(4 * config.template_sigma))
        ky, kx = np.mgrid[-radius:radius+1, -radius:radius+1]
        kernel = np.exp(-(kx*kx + ky*ky) / (2 * config.template_sigma**2))
        kernel /= kernel.sum()
    margin = int(np.ceil(config.search_radius)) + radius + 2
    x0, x1 = max(0, int(x)-margin), min(frame.shape[1], int(x)+margin+2)
    y0, y1 = max(0, int(y)-margin), min(frame.shape[0], int(y)+margin+2)
    patch = frame[y0:y1, x0:x1]
    valid = np.isfinite(patch)
    clean = np.where(valid, patch-background, 0.)
    response = fftconvolve(clean, kernel, mode='same')
    yy, xx = np.mgrid[y0:y1, x0:x1]
    search = (xx-x)**2 + (yy-y)**2 <= config.search_radius**2
    support = fftconvolve(valid.astype(float), kernel, mode='same')
    search &= support > .999
    if not search.any():
        raise ValueError('No fully supported core within search region')
    candidates = np.where(search, response, -np.inf)
    iy, ix = np.unravel_index(np.argmax(candidates), candidates.shape)
    best = float(response[iy, ix])
    if best <= 0:
        raise ValueError('No positive core signal')
    xy = np.array([ix+x0, iy+y0], dtype=float)
    if config.optics_filter:
        from .optics_filter import refine_peak
        if not (1 <= ix < response.shape[1]-1 and 1 <= iy < response.shape[0]-1
                and np.all(support[iy-1:iy+2, ix-1:ix+2] > .999)):
            raise ValueError('Insufficient coverage for Fourier peak refinement')
        offset, best = refine_peak(response, ix, iy, config.peak_oversample)
        xy += offset
    # A peak at the search boundary may mean the tracked object escaped it.
    if np.linalg.norm(xy-[x, y]) >= config.search_radius-1:
        raise ValueError('Core lies at search boundary')
    for axis, coord in enumerate((ix, iy)):
        if config.optics_filter:
            break
        line = response[iy, :] if axis == 0 else response[:, ix]
        if 0 < coord < len(line)-1:
            l, c, r = line[coord-1:coord+2]
            curvature = l-2*c+r
            if curvature < 0:
                xy[axis] += np.clip(.5*(l-r)/curvature, -.5, .5)
    exclusion = max(3., 3 * config.template_sigma)
    competitors = search & ((xx-(ix+x0))**2 + (yy-(iy+y0))**2 > exclusion**2)
    second = float(np.max(response[competitors])) if competitors.any() else 0.
    ratio = best / second if second > 0 else np.inf
    snr = best / max(noise * np.sqrt(np.sum(kernel**2)), np.finfo(float).eps)
    if snr < config.min_snr:
        raise ValueError(f'Weak core S/N ({snr:.2f})')
    if ratio < config.min_peak_ratio:
        raise ValueError(f'Ambiguous competing cores (peak ratio {ratio:.3f})')

    # Keep a fixed aperture size. Only known isolated detector defects in the
    # wings may have their contribution estimated, never the core or science data.
    ar = config.aperture_radius
    if min(xy[0], xy[1], frame.shape[1]-1-xy[0], frame.shape[0]-1-xy[1]) < ar:
        raise ValueError('Quality aperture extends outside exposure')
    ax0, ax1 = int(np.floor(xy[0]-ar)), int(np.ceil(xy[0]+ar))+1
    ay0, ay1 = int(np.floor(xy[1]-ar)), int(np.ceil(xy[1]+ar))+1
    ay, ax = np.mgrid[ay0:ay1, ax0:ax1]
    mask = (ax-xy[0])**2 + (ay-xy[1])**2 <= ar**2
    values = _quality_aperture_values(frame, ax0, ax1, ay0, ay1, mask, xy,
                                     background, config)
    if config.saturation is not None and np.any(values >= config.saturation):
        raise ValueError('Saturated reference-star aperture')
    flux = float(np.sum(values-background))
    cx, cy = int(round(xy[0])), int(round(xy[1]))
    core = frame[cy-1:cy+2, cx-1:cx+2]-background
    peak = float(core.max())
    if flux <= 0 or peak <= 0:
        raise ValueError('Nonpositive reference-star flux or peak')
    # A concentrated single detector spike is not a resolved stellar core.
    if np.clip(core, 0, None).sum() / peak < 2.0:
        raise ValueError('Core is dominated by an isolated pixel spike')
    if config.optics_filter:
        peak = best
    return CoreMeasurement(xy, float(snr), float(ratio), peak, flux, background)


def _quality_aperture_values(frame, x0, x1, y0, y1, aperture, xy, background, config):
    """Estimate sparse known bad pixels for ranking flux only.

    Missing area and estimated absolute signal must each be <=1%. Eight finite
    neighbours are required, and defects within five pixels of the core (or
    three template sigmas) remain fatal. Unknown NaNs/saturation are not repaired.
    """
    patch = frame[y0:y1, x0:x1]
    values = patch[aperture]
    missing = aperture & ~np.isfinite(patch)
    if not missing.any():
        return values
    error = 'Nonfinite pixels in quality aperture'
    known = config._quality_bad_pixels
    if (known is None or known.shape != frame.shape
            or not known[y0:y1, x0:x1][missing].all()
            or missing.sum() > .01 * aperture.sum()):
        raise ValueError(error + ': too many or unrecognised invalid pixels')
    fills = []
    for py, px in np.argwhere(missing):
        y, x = py+y0, px+x0
        if (min(x, y, frame.shape[1]-1-x, frame.shape[0]-1-y) < 1
                or np.hypot(x-xy[0], y-xy[1]) <= max(5., 3*config.template_sigma)):
            raise ValueError(error + ': detector defect near the stellar core')
        neighbours = np.delete(frame[y-1:y+2, x-1:x+2].ravel(), 4)
        if not np.isfinite(neighbours).all():
            raise ValueError(error + ': detector defects are not isolated')
        fills.append(float(neighbours.mean()))
    signal = np.sum(values[np.isfinite(values)]-background)
    if signal <= 0 or np.sum(np.abs(np.asarray(fills)-background)) > .01*signal:
        raise ValueError(error + ': missing flux is too significant to estimate')
    # Boolean indexing makes a copy; the masked science frame is never modified.
    values[~np.isfinite(values)] = fills
    return values


def _filter_for_tracking(frame, background):
    return median_filter(np.where(np.isfinite(frame), frame, background), size=3)


def core_translation(frame, reference, reference_core, config, min_correlation,
                     *, _background_stats=None, _filtered_reference=None):
    background, noise = background_stats(frame) if _background_stats is None else _background_stats
    # Median filtering is used only for coarse tracking, never for final data.
    moving = _filter_for_tracking(frame, background)
    fixed = (_filter_for_tracking(reference, reference_core.background)
             if _filtered_reference is None else _filtered_reference)
    coarse, correlation = match_translation(
        moving, fixed, background, reference_core.background, min_correlation,
    )
    predicted = reference_core.xy - coarse[:2, 2]
    measured = locate_core(frame, predicted, config, background=background, noise=noise)
    matrix = np.eye(3)
    matrix[:2, 2] = reference_core.xy - measured.xy
    return matrix, correlation, measured


def ideal_peak_fraction(ideal_psf, aperture_radius):
    """Ideal sampled peak / flux in the same circular aperture as observations.

    Caller supplies a background-free theoretical PSF sampled at the detector
    pixel scale and appropriate to its wavelength and pupil. No optical model
    is inferred from uncalibrated FITS headers.
    """
    psf = np.asarray(ideal_psf, dtype=float)
    if psf.ndim != 2 or not np.isfinite(psf).all() or np.any(psf < 0) or psf.max() <= 0:
        raise ValueError('ideal_psf must be a finite nonnegative 2-D PSF with positive flux')
    y, x = np.unravel_index(np.argmax(psf), psf.shape)
    if min(x, y, psf.shape[1]-1-x, psf.shape[0]-1-y) < aperture_radius:
        raise ValueError('ideal_psf must contain the full quality aperture around its peak')
    yy, xx = np.indices(psf.shape)
    flux = psf[(xx-x)**2+(yy-y)**2 <= aperture_radius**2].sum()
    return float(psf.max()/flux)
