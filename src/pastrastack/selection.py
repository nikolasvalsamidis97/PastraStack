"""Simple peak-brightness selection for diagnostic previews, not Strehl ranking."""

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
from .io import _frame_rejection_reason


def strongest_frames(path, count=10, *, hdu=0, chunk_size=64):
    """Return strongest-first indices and one score per original exposure.

    Score = largest 3x3 median-filtered pixel minus the frame's median background.
    The filter suppresses isolated pixel spikes for selection only; original
    data are used for alignment and stacking. This is a peak-brightness
    diagnostic, not a flux-normalized Strehl ratio or saturation calibration.
    Nonpositive peaks, nearly blank exposures and exposures without finite pixels
    are ineligible, as in the alignment/stacking pipeline.
    Equal scores are resolved by original frame index for reproducibility.
    """
    if not isinstance(count, (int, np.integer)) or count < 1:
        raise ValueError("count must be a positive integer")
    if not isinstance(chunk_size, (int, np.integer)) or chunk_size < 1:
        raise ValueError("chunk_size must be a positive integer")
    with fits.open(path, memmap=False) as hdus:
        image = hdus[hdu]
        if image.shape is None or len(image.shape) != 3:
            raise ValueError("Expected a FITS cube")
        scores = np.full(image.shape[0], -np.inf)
        for start in range(0, len(scores), chunk_size):
            frames = np.asarray(image.section[start:start+chunk_size, :, :], dtype=float)
            for offset, frame in enumerate(frames):
                if _frame_rejection_reason(frame) is not None:
                    continue
                finite = frame[np.isfinite(frame)]
                if finite.size:
                    background = float(np.median(finite))
                    clean = np.where(np.isfinite(frame), frame, background)
                    peak_image = median_filter(clean, size=3, mode="constant", cval=background)
                    score = float(peak_image.max() - background)
                    if score > 0:
                        scores[start+offset] = score
    if np.isfinite(scores).sum() < count:
        raise ValueError(f"Fewer than {count} exposures have a positive finite peak")
    indices = np.argsort(-scores, kind="stable")[:count]
    return indices, scores
