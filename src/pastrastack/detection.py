"""Conservative source detection and background-subtracted centroids."""

from dataclasses import dataclass

import numpy as np
from astropy.stats import sigma_clipped_stats
from scipy.ndimage import gaussian_filter, maximum_filter


# Keep source selection/brightness measurements separate from the final position
# measurement, as in the validated signed-radius-8 experiment.
_DETECTION_RADIUS = 5
_MAX_CENTROID_SHIFT = 2.0


@dataclass(frozen=True)
class DetectionConfig:
    smoothing_sigma: float = 2.5
    threshold_sigma: float = 5.0
    min_separation: int = 12
    centroid_radius: int = 8
    max_stars: int = 20
    saturation: float | None = None

    def __post_init__(self):
        if not np.isfinite(self.smoothing_sigma) or self.smoothing_sigma <= 0:
            raise ValueError("smoothing_sigma must be positive and finite")
        if not np.isfinite(self.threshold_sigma) or self.threshold_sigma <= 0:
            raise ValueError("threshold_sigma must be positive and finite")
        for name in ("min_separation", "centroid_radius", "max_stars"):
            value = getattr(self, name)
            if not isinstance(value, (int, np.integer)) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        if self.saturation is not None and not np.isfinite(self.saturation):
            raise ValueError("saturation must be finite")


@dataclass(frozen=True)
class StarCatalog:
    xy: np.ndarray
    flux: np.ndarray
    background: float
    noise: float

    def __len__(self):
        return len(self.xy)


def _detect_candidates(image, config):
    """Select sources and measure brightness in the original 5-pixel window."""
    valid = np.isfinite(image)
    if not valid.any():
        return StarCatalog(np.empty((0, 2)), np.empty(0), np.nan, np.nan)
    _, background, noise = sigma_clipped_stats(image[valid], sigma=3)
    clean = np.where(valid, image - background, 0.0)
    smooth = gaussian_filter(clean, config.smoothing_sigma)
    threshold = max(config.threshold_sigma * noise, np.finfo(float).eps)
    peaks = (smooth == maximum_filter(smooth, size=2 * config.min_separation + 1))
    yy, xx = np.where(peaks & (smooth > threshold))
    positions, fluxes = [], []
    radius = _DETECTION_RADIUS
    for y, x in sorted(zip(yy, xx), key=lambda p: smooth[p], reverse=True):
        if min(x, y, image.shape[1] - 1 - x, image.shape[0] - 1 - y) < radius:
            continue
        raw = image[y-radius:y+radius+1, x-radius:x+radius+1]
        if not np.isfinite(raw).all():
            continue
        if config.saturation is not None and np.any(raw >= config.saturation):
            continue
        weights = np.clip(raw - background, 0, None)
        flux = weights.sum()
        if flux <= 0 or np.count_nonzero(weights > 3 * noise) < 3:
            continue
        if flux / max(weights.max(), np.finfo(float).eps) < 2.5:
            continue
        gy, gx = np.mgrid[y-radius:y+radius+1, x-radius:x+radius+1]
        xy = np.array([(gx * weights).sum(), (gy * weights).sum()]) / flux
        if any(np.linalg.norm(xy - previous) < config.min_separation for previous in positions):
            continue
        positions.append(xy)
        fluxes.append(flux)
    order = np.argsort(fluxes)[::-1][:config.max_stars]
    return StarCatalog(
        np.asarray(positions).reshape(-1, 2)[order], np.asarray(fluxes)[order],
        float(background), float(noise),
    )


def detect_stars(image, config=None):
    """Return sources in descending flux order, with zero-based (x, y) positions.

    Initial source selection and brightness use a radius-5 positive-signal
    window. Positions are then refined using signed background-subtracted values
    in a radius-8 (17 by 17 pixel) window by default. ``centroid_radius`` controls
    this final position measurement; it does not change brightness apertures.

    Incomplete edge windows, nonpositive total signal and refinements moving
    more than two pixels are rejected. Nonfinite outer-window pixels contribute
    no weight. Smoothing and shape/area checks reject isolated hot pixels;
    speckles and blends can still require user-tuned settings.
    """
    config = config or DetectionConfig()
    image = np.asarray(image, dtype=float)
    if image.ndim != 2:
        raise ValueError("detect_stars expects a 2-D image")
    candidates = _detect_candidates(image, config)
    positions, fluxes = [], []
    radius = config.centroid_radius
    for initial, flux in zip(candidates.xy, candidates.flux):
        x, y = np.rint(initial).astype(int)
        if min(x, y, image.shape[1]-1-x, image.shape[0]-1-y) < radius:
            continue
        raw = image[y-radius:y+radius+1, x-radius:x+radius+1]
        if config.saturation is not None and np.any(raw >= config.saturation):
            continue
        weights = np.where(np.isfinite(raw), raw-candidates.background, 0.)
        total = weights.sum()
        if total <= 0:
            continue
        yy, xx = np.mgrid[y-radius:y+radius+1, x-radius:x+radius+1]
        position = np.array([(xx*weights).sum(), (yy*weights).sum()])/total
        if not np.isfinite(position).all() or np.linalg.norm(position-initial) > _MAX_CENTROID_SHIFT:
            continue
        positions.append(position)
        fluxes.append(flux)
    return StarCatalog(np.asarray(positions).reshape(-1, 2), np.asarray(fluxes),
                       candidates.background, candidates.noise)
