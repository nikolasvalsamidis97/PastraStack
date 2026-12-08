"""Display caching must preserve coordinates and leave science/export untouched."""
from io import BytesIO
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.transforms import Affine2D

from pastrastack.gui_navigation_raster import NavigationRaster
from pastrastack.gui_plot_gestures import install_plot_gestures


def scene(origin='lower', extent=None):
    fig = Figure(figsize=(4, 4), dpi=100)
    canvas = FigureCanvasAgg(fig)
    ax = fig.add_axes([.1, .1, .8, .8])
    data = np.arange(256., dtype=float).reshape(16, 16)
    data[2:4, 3:5] = np.nan
    artist = ax.imshow(data, origin=origin, extent=extent, interpolation='nearest', cmap='viridis')
    gestures = install_plot_gestures(canvas)
    canvas.draw()
    return canvas, ax, artist, gestures


@pytest.mark.parametrize('origin', ['lower', 'upper'])
@pytest.mark.parametrize('extent', [None, (32, 0, -8, 24)])
def test_cached_pixel_centres_origin_extents_and_masks(origin, extent):
    canvas, ax, artist, gestures = scene(origin, extent)
    expected = np.asarray(canvas.buffer_rgba()).copy()
    assert gestures._raster.draw(ax, canvas.renderer)
    actual = np.asarray(canvas.buffer_rgba()).copy()
    # Ignore border anti-aliasing; all interior pixels including NaNs agree.
    np.testing.assert_array_equal(actual[45:355, 45:355], expected[45:355, 45:355])


@pytest.mark.parametrize('angle', [0, 37, 90, 180])
def test_rotated_and_reflected_image_and_markers_stay_registered(angle):
    canvas, ax, artist, gestures = scene()
    view = Affine2D().scale(-1, 1).rotate_deg(angle).translate(8, 4)
    artist.set_transform(view + ax.transData)
    ax.set(xlim=(-24, 24), ylim=(-24, 24))
    ax.set_aspect('equal')
    canvas.draw()
    assert gestures._raster.draw(ax, canvas.renderer)
    pixels = np.asarray(canvas.buffer_rgba()).copy()
    # The centres of source pixels must land at the exact same screen locations.
    for x, y in [(4, 5), (10, 7), (8, 12)]:
        sx, sy = artist.get_transform().transform([x, y])
        got = pixels[pixels.shape[0]-1-int(sy), int(sx)]
        expected = artist.to_rgba(artist.get_array()[y, x], bytes=True)
        np.testing.assert_array_equal(got, expected)
    points = view.transform([[4, 5], [10, 7]])
    markers = ax.scatter(*points.T, facecolors='none', edgecolors='red', s=100)
    with patch.object(markers, 'draw', wraps=markers.draw) as draw:
        assert gestures._raster.draw(ax, canvas.renderer)
        assert draw.call_count == 1


def test_gesture_uses_cached_colours_and_full_draw_and_export_still_match():
    canvas, ax, artist, gestures = scene()
    data = artist.get_array().copy()
    # Neither intensity normalization nor normal image rendering runs per scroll.
    with patch.object(artist, 'to_rgba', side_effect=AssertionError('Repeated colours')), \
            patch.object(artist, 'draw', side_effect=AssertionError('Repeated resampling')):
        for i in range(5):
            gestures.scroll(SimpleNamespace(inaxes=ax, step=1, xdata=5, ydata=6))
    np.testing.assert_array_equal(artist.get_array(), data)
    gestures._finish()
    settled = np.asarray(canvas.buffer_rgba()).copy()
    canvas.draw()
    np.testing.assert_array_equal(settled, canvas.buffer_rgba())
    before = BytesIO(); canvas.figure.savefig(before, format='png')
    gestures.close()
    after = BytesIO(); canvas.figure.savefig(after, format='png')
    assert before.getvalue() == after.getvalue()


def test_colours_data_and_alpha_invalidate_texture():
    canvas, ax, artist, gestures = scene()
    for change in (lambda: artist.set_clim(40, 100), lambda: artist.set_cmap('gray'),
                   lambda: artist.set_data(np.zeros((16, 16))), lambda: artist.set_alpha(.5)):
        change()
        assert not gestures._raster.draw(ax, canvas.renderer)
        canvas.draw()
        expected = np.asarray(canvas.buffer_rgba()).copy()
        assert gestures._raster.draw(ax, canvas.renderer)
        # Matplotlib normalizes after resampling; the display cache normalizes
        # source pixels once. LUT boundary rounding can differ by one 8-bit unit.
        np.testing.assert_allclose(np.asarray(canvas.buffer_rgba())[45:355, 45:355],
                                   expected[45:355, 45:355], atol=1, rtol=0)


def test_bounded_cache_prunes_removed_images_and_unsupported_plots_fall_back():
    canvas, ax, artist, gestures = scene()
    cache = NavigationRaster()
    cache.MAX_BYTES = 16*16*4
    second = ax.imshow(np.ones((16, 16)))
    cache.prepare(canvas.figure)
    assert cache._bytes <= cache.MAX_BYTES
    assert not cache.draw(ax, canvas.renderer)  # Cannot cache both: normal draw.
    second.remove()
    cache.prepare(canvas.figure)
    assert cache.draw(ax, canvas.renderer)
    ax.grid(True)
    assert not cache.draw(ax, canvas.renderer)
    ax.grid(False)
    artist.set_alpha(np.ones((16, 16)))
    cache.prepare(canvas.figure)
    assert not cache.draw(ax, canvas.renderer)
    ax.clear(); cache.prepare(canvas.figure)
    assert cache._bytes == 0
