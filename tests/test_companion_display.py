import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from pastrastack.companion_display import preview_bounds, preview_pixels, display_limits


def test_mirrored_view_has_identical_original_coordinates_and_is_bounded():
    shape = (1400, 1700)
    normal = preview_bounds(shape, (200, 1500), (100, 1300))
    assert normal == preview_bounds(shape, (1500, 200), (1300, 100))
    assert all(s.stop-s.start == 512 for s in normal)
    assert preview_bounds(shape, (-100, -2), (0, 10)) is None
    assert preview_bounds(shape, (5.2, 8.8), (10.2, 12.8)) == (slice(11, 13), slice(6, 9))


@pytest.mark.parametrize('sigma', [.5, 4., 12.])
def test_cropped_filter_matches_full_image_without_crop_edge_artifacts(sigma):
    data = np.random.default_rng(42).normal(size=(220, 230))
    before = data.copy()
    bounds = (slice(30, 190), slice(60, 200))
    result = preview_pixels(data, bounds, sigma)
    expected = (data-gaussian_filter(data, sigma, mode='reflect'))[bounds]
    np.testing.assert_allclose(result, expected, atol=1e-14)
    np.testing.assert_array_equal(data, before)
    assert not np.shares_memory(result, data)


def test_masked_border_and_holes_do_not_become_false_bright_sources():
    data = np.full((100, 120), 800.)
    data[:15] = np.nan
    data[50, 50] = np.nan
    result = preview_pixels(data, (slice(0, 100), slice(0, 120)), 4)
    np.testing.assert_allclose(result.compressed(), 0, atol=1e-10)
    np.testing.assert_array_equal(np.ma.getmaskarray(result), ~np.isfinite(data))


def test_empty_constant_and_invalid_display_inputs():
    data = np.full((9, 9), np.nan)
    assert display_limits(data) is None
    assert preview_pixels(data,(slice(0,9),slice(0,9)),4).count()==0
    lo, hi = display_limits(np.ones((9,9)))
    assert hi > lo
    lo, hi = display_limits(np.zeros((9,9)),signed=True)
    assert lo < 0 < hi and lo == -hi
    with pytest.raises(ValueError):
        preview_pixels(data,(slice(0,9),slice(0,9)),np.nan)


def test_unfiltered_copy_preserves_masks_and_does_not_change_input():
    data = np.ma.array(np.arange(81.).reshape(9,9),mask=False)
    data.mask[3,4] = True
    result = preview_pixels(data,(slice(2,7),slice(2,7)))
    assert result.mask[1,2]
    result[0,0] = 900
    assert data[2,2] == 20


def test_tiled_filter_seams_mask_and_cancellation():
    from threading import Event
    from pastrastack.companion_display import filtered_frames
    data = np.random.default_rng(42).normal(size=(578, 654))
    data[501:525, 504:517] = np.nan
    cancel = Event()
    frame, = filtered_frames([data], 12., cancel)
    expected = preview_pixels(data, (slice(0, 578), slice(0, 654)), 12.)
    np.testing.assert_allclose(frame, expected.filled(np.nan), rtol=1e-6, equal_nan=True)
    cancel.set()
    assert filtered_frames([data], 4., cancel) == []


def test_visible_samples_exact_for_rotated_mirrored_drizzled_view():
    from matplotlib.transforms import Affine2D
    from pastrastack.companion_display import visible_samples
    image = np.arange(600*750, dtype=float).reshape(600, 750)
    image[250:320, :] = np.nan
    transform = Affine2D().scale(.5).rotate_deg(33).translate(14., 22.)
    y, x = np.indices(image.shape)
    u, v = transform.transform(np.column_stack((x.ravel(), y.ravel()))).T
    expected = image.ravel()[(u >= 15) & (u <= 100) & (v >= 100) & (v <= 220)]
    actual = visible_samples(image, transform, (100, 15), (100, 220))
    np.testing.assert_array_equal(actual, expected[np.isfinite(expected)])
    assert not visible_samples(image, transform, (-500, -400), (100, 220)).size
