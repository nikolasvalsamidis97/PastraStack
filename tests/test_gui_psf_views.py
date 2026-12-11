import numpy as np
import pytest

from pastrastack.gui_psf_views import stellar_cutout


def test_cutout_preserves_samples_masks_and_drizzle_coordinates():
    raw = np.arange(120., dtype=float).reshape(10, 12)
    data = np.ma.array(raw, mask=False)
    data.mask[4, 5] = True
    # Half-size output pixels, translated reference origin.
    extent = (99.75, 105.75, 199.75, 204.75)
    cut, x, y, bounds, centre = stellar_cutout(data, extent, (102.5, 202.), 1.)
    expected = raw[2:7, 3:8].copy()
    expected[2, 2] = np.nan
    np.testing.assert_array_equal(cut, expected)
    np.testing.assert_allclose(x, np.arange(101.5, 104., .5))
    np.testing.assert_allclose(y, np.arange(201., 203.5, .5))
    assert bounds == (101.25, 103.75, 200.75, 203.25)
    assert centre == (102.5, 202.)
    np.testing.assert_array_equal(data.data, raw)
    assert data.mask.sum() == 1


def test_initial_centre_ignores_isolated_hot_pixel_and_keeps_real_values():
    y, x = np.indices((60, 60))
    data = 50+100*np.exp(-((x-35)**2+(y-28)**2)/8)
    data[8, 8] = 100000
    cut, _, _, _, centre = stellar_cutout(data, (-.5, 59.5, -.5, 59.5), radius=4)
    assert centre == (35., 28.)
    np.testing.assert_array_equal(cut, data[24:33, 31:40])


def test_edge_cutout_does_not_wrap_or_pad_image():
    data = np.arange(100.).reshape(10, 10)
    cut, x, y, bounds, _ = stellar_cutout(data, (-.5, 9.5, -.5, 9.5), (0, 0), 2)
    np.testing.assert_array_equal(cut, data[:3, :3])
    assert bounds == (-.5, 2.5, -.5, 2.5)
    with pytest.raises(ValueError, match='outside'):
        stellar_cutout(data, (-.5, 9.5, -.5, 9.5), (100, 100), 2)
    with pytest.raises(ValueError, match='finite'):
        stellar_cutout(np.full((10, 10), np.nan), (-.5, 9.5, -.5, 9.5))
