"""Read selected cube layers without loading an entire scaled FITS cube."""

from pathlib import Path

import numpy as np
from astropy.io import fits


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
    if isinstance(source, (str, Path)):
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
