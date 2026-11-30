"""Frozen pre-radius-8 detector from c70db43, for numerical comparisons only.

This is not imported by the installed package. Keep it unchanged so migration
checks independently reproduce the originally tested two-stage prototype.
"""

from dataclasses import dataclass

import numpy as np
from astropy.stats import sigma_clipped_stats
from scipy.ndimage import gaussian_filter, maximum_filter


@dataclass(frozen=True)
class DetectionConfig:
    smoothing_sigma: float = 2.5
    threshold_sigma: float = 5.0
    min_separation: int = 12
    centroid_radius: int = 5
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


def detect_stars(image, config=None):
    """Return sources in descending flux order, with zero-based (x, y) positions.

    Smoothing suppresses isolated noise peaks. Shape/area checks reject single
    hot pixels, but speckles and blends can still require user-tuned settings.
    """
    config = config or DetectionConfig()
    image = np.asarray(image, dtype=float)
    if image.ndim != 2:
        raise ValueError("detect_stars expects a 2-D image")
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
    radius = config.centroid_radius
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
