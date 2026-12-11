"""Read selected cube layers without loading an entire scaled FITS cube."""

from pathlib import Path

import numpy as np
from astropy.io import fits


def _frame_rejection_reason(frame):
    """Catch empty/zero-filled exposures before choosing or matching a reference.

    This is a conservative raw-exposure integrity heuristic, not a brightness
    cut: >=99% of finite samples must be exactly zero. Negative and near-zero
    noisy backgrounds are valid. NaN padding is not counted as zero data.
    Keep this separate from PSF photometry: an ideal PSF may be zero-padded.
    """
    finite = np.isfinite(frame)
    count = np.count_nonzero(finite)
    if count == 0:
        return 'No finite pixels in exposure'
    zero_fraction = np.count_nonzero(finite & (frame == 0)) / count
    if zero_fraction >= .99:
        return f'Nearly blank exposure: {zero_fraction:.2%} of finite pixels are exactly zero (limit 99%)'
    return None


def validate_indices(indices, length):
    if indices is None:
        return np.arange(length, dtype=int)
    values = np.asarray(indices)
    if values.ndim != 1 or not len(values) or values.dtype.kind not in "iu":
        raise ValueError("frame_indices must be a nonempty sequence of integers")
    if np.any(values < 0) or np.any(values >= length):
        raise ValueError("frame_indices are outside the cube")
    if len(np.unique(values)) != len(values):
        raise ValueError("frame_indices must not contain duplicates")
    return values.astype(int)


def read_cube(source, frame_indices=None, hdu=0):
    if isinstance(source, (str, Path)) and Path(source).suffix.lower() == '.ser':
        from .inputs import exposure_source
        with exposure_source(source, hdu) as (shape, read, _):
            indices = validate_indices(frame_indices, shape[0])
            frames = read(indices)
    elif isinstance(source, (str, Path)):
        with fits.open(source, memmap=False) as hdus:
            image = hdus[hdu]
            if image.shape is None or len(image.shape) != 3:
                raise ValueError("Expected a FITS cube with shape (exposures, height, width)")
            indices = validate_indices(frame_indices, image.shape[0])
            # .section handles BZERO/BSCALE and avoids loading unrequested layers.
            frames = np.stack([
                np.asarray(image.section[int(i), :, :], dtype=np.float64)
                for i in indices
            ])
    else:
        frames = np.asarray(source)
        if frames.ndim != 3 or frames.shape[0] == 0:
            raise ValueError("Expected a nonempty cube with shape (exposures, height, width)")
        indices = validate_indices(frame_indices, frames.shape[0])
        frames = frames[indices].astype(np.float64, copy=True)
    if min(frames.shape[1:]) < 8:
        raise ValueError("Exposure dimensions must each be at least 8 pixels")
    return frames, indices
