import numpy as np
import pytest
from astropy.io import fits

from pastrastack.selection import strongest_frames


def test_strongest_scans_all_frames_subtracts_background_and_preserves_rank(tmp_path):
    frames = np.full((12, 8, 8), 100., dtype=float)
    peaks = [12, 7, 19, 8, 30, 5, 9, 3, 15, 1, 40, 30]
    for i, peak in enumerate(peaks):
        frames[i] += 1000*i
        frames[i, 3:6, 3:6] += peak
    frames[9, 1, 1] += 100000  # An isolated detector hit must not rank first.
    path = tmp_path / "cube.fits"
    fits.writeto(path, frames)
    indices, scores = strongest_frames(path, count=4, chunk_size=3)
    assert indices.tolist() == [10, 4, 11, 2]
    np.testing.assert_allclose(scores, peaks)


def test_invalid_and_flat_frames_are_ineligible(tmp_path):
    frames = np.full((4, 8, 8), 10.)
    frames[0] = np.nan
    frames[1, 3:6, 3:6] = 30
    frames[2, 3:6, 3:6] = 50
    frames[2, 0, 0] = np.inf
    path = tmp_path / "cube.fits"
    fits.writeto(path, frames)
    indices, scores = strongest_frames(path, count=2)
    assert indices.tolist() == [2, 1]
    assert np.isneginf(scores[[0, 3]]).all()
    with pytest.raises(ValueError, match="Fewer than"):
        strongest_frames(path, count=3)
