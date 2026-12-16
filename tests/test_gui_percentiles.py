import gc

import numpy as np
import pytest

from pastrastack.gui_percentiles import DisplayPercentiles


@pytest.mark.parametrize('shape', [(1,), (35, 29), (500, 300)])
def test_cached_percentiles_match_numpy_without_changing_pixels(shape):
    rng = np.random.default_rng(42)
    data = np.ma.array(rng.normal(size=shape), mask=rng.random(shape) < .1)
    data.mask.flat[0] = False
    original = data.copy()
    cache = DisplayPercentiles()
    for q in ([0, 100], [5, 99.9], [34.582, 91.377], [50, 50]):
        np.testing.assert_allclose(cache.percentile(data, q), np.percentile(data.compressed(), q), rtol=1e-14)
    np.testing.assert_array_equal(data.data, original.data)
    np.testing.assert_array_equal(data.mask, original.mask)
    assert len(cache._entries) == 1


def test_display_cache_filters_invalid_values_and_bounds_retention():
    cache = DisplayPercentiles()
    cache.MAX_BYTES = 80
    first = np.arange(10.)
    second = np.arange(10.) + 100
    cache.percentile(first, [0, 100])
    np.testing.assert_array_equal(cache.percentile(second, [0, 100]), [100, 109])
    assert cache._bytes <= 80 and id(first) in cache._entries
    assert id(second) not in cache._entries
    large = np.arange(50.)
    np.testing.assert_allclose(cache.percentile(large, [13, 98]), np.percentile(large, [13, 98]))
    assert id(large) not in cache._entries
    del first, second
    gc.collect()
    dirty = np.array([np.nan, np.inf, -np.inf, 1., 3.])
    np.testing.assert_array_equal(cache.percentile(dirty, [0, 50, 100]), [1, 2, 3])
    assert cache._bytes == 16
    with pytest.raises(ValueError, match='no finite'):
        cache.percentile(np.array([np.nan]), [0, 100])


def test_histogram_tracks_both_limits_after_external_change():
    from types import SimpleNamespace
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from pastrastack.gui_histogram import HistogramWindow
    figure = Figure(); ax = figure.subplots()
    histogram = HistogramWindow.__new__(HistogramWindow)
    histogram.canvas = FigureCanvasAgg(figure)
    histogram.values = np.arange(101.)
    histogram.lines = {key: ax.axvline(value) for key, value in [('black', 5), ('white', 99.9)]}
    histogram.owner = SimpleNamespace(black=SimpleNamespace(get=lambda: '20'),
                                      white=SimpleNamespace(get=lambda: '80'))
    histogram.sync_levels()
    np.testing.assert_array_equal(histogram.lines['black'].get_xdata(), [20, 20])
    np.testing.assert_array_equal(histogram.lines['white'].get_xdata(), [80, 80])
