"""Test desktop selection state without creating native windows."""
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
matplotlib = pytest.importorskip('matplotlib')
pytest.importorskip('tkinter')
matplotlib.use('Agg')
from matplotlib.figure import Figure
import numpy as np

from pastrastack.gui import PastraStackApp


class Value:
    def __init__(self, value):
        self.value = value

    def get(self):
        return self.value

    def set(self, value):
        self.value = value


def viewer():
    app = PastraStackApp.__new__(PastraStackApp)
    app.busy = False
    app.view_mode = 'preview'
    app.preview_info = {'preview_selected': 'target', 'index': 3, 'stars': [[30.,30.],[70.,80.]]}
    app.selections = {}
    app.overlay_artists = []
    app.result_anchors = []
    app.figure = Figure()
    app.figure.add_subplot()
    app.canvas = SimpleNamespace(draw_idle=lambda: None)
    app.psf_views = Mock(spec=['reset'])
    app.toolbar = SimpleNamespace(mode='')
    app.theme = SimpleNamespace(figure=lambda _: None)
    app.pick_anchors = Value(True)
    app.show_reference = Value(True)
    app.alignment = Value('Multiple stars · rotation + shift')
    app.anchor_hint = Value('')
    app.advanced = {'search_radius': 8, 'reference_index': None, 'reference_xy': None}
    return app


def click(app, x, y):
    app.select_anchor(SimpleNamespace(inaxes=app.figure.axes[0], button=1, xdata=x, ydata=y))


def test_manual_anchor_clicks_pin_frame_snap_and_toggle():
    app = viewer()
    click(app, 31, 32)
    click(app, 69, 79)
    assert app.selections['target'] == {'reference_index': 3, 'anchors': [[30.,30.],[70.,80.]]}
    assert len(app.overlay_artists) == 4  # Circle and number for each star.
    np.testing.assert_allclose(app.overlay_artists[0].center, (30,30))
    app.show_reference.set(False)
    app.draw_anchors()
    assert all(not artist.get_visible() for artist in app.overlay_artists)
    click(app, 30, 30)
    assert app.selections['target']['anchors'] == [[70.,80.]]
    app.psf_views.reset.assert_called_with([70.,80.])
    app.toolbar.mode = 'pan/zoom'
    click(app,30,30)
    assert app.selections['target']['anchors'] == [[70.,80.]]


def test_browsing_hides_reference_circles_and_new_selection_repins():
    app = viewer()
    click(app,30,30)
    app.preview_info['index'] = 4
    app.draw_anchors()
    assert not app.overlay_artists
    assert app.selections['target']['reference_index'] == 3
    click(app,70,80)
    assert app.selections['target'] == {'reference_index': 4, 'anchors': [[70.,80.]]}
    app.clear_anchors()
    assert app.selections == {}
    assert not app.overlay_artists


def test_second_star_switches_to_rotation_and_saved_result_uses_reference_coordinates():
    app = viewer()
    app.alignment.set('Single star · translation')
    click(app,30,30)
    click(app,70,80)
    assert app.selections['target']['anchors'] == [[30.,30.],[70.,80.]]
    assert app.alignment.get().startswith('Multiple')
    click(app,30,30)
    assert app.alignment.get().startswith('Single')
    app.view_mode = 'result'
    app.result_anchors = [[45.3,52.7]]
    app.draw_anchors()
    np.testing.assert_allclose(app.overlay_artists[0].center, (45.3,52.7))


def test_percentile_slider_clamps_crossing_and_synchronizes_entries():
    app = viewer()
    app.black_slider, app.white_slider = Value(5), Value(99.9)
    app.black, app.white = Value('5'), Value('99.9')
    app.levels_timer = None
    cancelled = []
    app.root = SimpleNamespace(after=lambda ms, fn: 'pending', after_cancel=cancelled.append)
    app.slide_percentile('black', 100)
    assert app.black_slider.get() < app.white_slider.get()
    assert float(app.black.get()) == pytest.approx(99.89)
    app.slide_percentile('white', 0)
    assert app.black_slider.get() < app.white_slider.get()
    assert cancelled == []  # Throttle updates while dragging instead of delaying until release.
    app.black_slider.set(0)
    app.white_slider.set(.005)
    app.slide_percentile('black', 50)
    assert 0 <= float(app.black.get()) < float(app.white.get())
