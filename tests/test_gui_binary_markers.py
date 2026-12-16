"""Marker movement with real display transforms and isolated UI state."""
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backend_bases import MouseEvent

from pastrastack.gui_binary import BinaryWorkspace


class Value:
    def __init__(self, value): self.value = value
    def get(self): return self.value
    def set(self, value): self.value = value


def workspace(external=False, mirrored=False):
    b = BinaryWorkspace.__new__(BinaryWorkspace)
    b.data = np.zeros((100, 120))
    b.psf_data = np.zeros((70, 80)) if external else None
    b.current_path, b.psf_path = 'target.fits', 'reference.fits' if external else None
    b._selection_source = b.selection_source()
    b.points = {'A': (30., 40.), 'B': (50., 60.), 'PSF reference': (60., 30.)}
    b.role, b.pick, b.auto_center = Value('PSF reference'), Value(True), Value(True)
    b.measurement_type, b.status = Value('Close binary'), Value('')
    b.active_marker, b._marker_drag, b.busy = None, None, False
    b.measuring = lambda: False
    b.result, b.preview = object(), None
    def invalidate(): b.result = b.preview = None
    b.invalidate = Mock(side_effect=invalidate)
    b.draw_markers, b.draw = Mock(), Mock()
    def axis(data):
        figure = Figure(figsize=(6, 5), dpi=100)
        canvas = FigureCanvasAgg(figure)
        ax = figure.subplots(); ax.imshow(data, origin='lower')
        if mirrored: ax.invert_xaxis()
        canvas.draw()
        return ax
    b.selection_ax = axis(b.data)
    b.plot_toolbars = {'selection': SimpleNamespace(mode='')}
    b.plot_canvases = {'selection': SimpleNamespace(get_tk_widget=lambda: SimpleNamespace(focus_set=lambda: None))}
    b.reference_picker = SimpleNamespace(ax=axis(b.psf_data) if external else None,
        toolbar=SimpleNamespace(mode=''), mark=Mock(), show=Mock())
    return b


def event(ax, name, xy):
    return MouseEvent(name, ax.figure.canvas, *ax.transData.transform(xy), button=1)


@pytest.mark.parametrize('external', [False, True])
@pytest.mark.parametrize('mirrored', [False, True])
def test_drag_preserves_grab_offset_and_other_markers(external, mirrored):
    b = workspace(external, mirrored)
    ax = b.reference_picker.ax if external else b.selection_ax
    role = 'PSF reference' if external else 'A'
    before = b.points.copy()
    start = np.array(b.points[role]) + [.3, -.2]
    press = event(ax, 'button_press_event', start)
    assert b.pick_existing_marker(press, external=external)
    b.begin_marker_drag(press, external=external)
    assert b.result is not None  # Selection alone preserves a finished fit.
    movement = np.array([3.2, -2.7])
    move = event(ax, 'motion_notify_event', start+movement)
    b.move_marker(move, external=external)
    np.testing.assert_allclose(b.points[role], np.array(before[role])+movement, atol=1e-10)
    for other in before.keys()-{role}: assert b.points[other] == before[other]
    assert b.result is None and b.invalidate.call_count == 1
    b.release_marker(event(ax, 'button_release_event', start+movement), external=external)
    assert b._marker_drag is None and b.invalidate.call_count == 1
    assert np.count_nonzero(b.data) == 0


def test_click_without_drag_preserves_fit_and_missing_reference_allows_selecting_a():
    b = workspace()
    del b.points['PSF reference']
    ax = b.selection_ax
    b.select_star(event(ax, 'button_press_event', b.points['A']))
    assert b.active_marker == 'A'
    b.release_marker(event(ax, 'button_release_event', b.points['A']))
    assert b.result is not None and not b.invalidate.called


def test_new_companion_can_be_placed_near_existing_marker():
    b = workspace()
    del b.points['B']; b.role.set('B'); b.auto_center.set(False)
    b.select_star(event(b.selection_ax, 'button_press_event', [30.5, 40.5]))
    np.testing.assert_allclose(b.points['B'], [30.5, 40.5])
    assert b.points['A'] == (30., 40.)


@pytest.mark.parametrize('blocked', ['busy', 'pan', 'measure', 'disabled', 'replaced'])
def test_drag_cancels_when_interaction_context_changes(blocked):
    b = workspace(); ax = b.selection_ax
    b.select_star(event(ax, 'button_press_event', b.points['A']))
    before = b.points.copy()
    if blocked == 'busy': b.busy = True
    if blocked == 'pan': b.plot_toolbars['selection'].mode = 'pan/zoom'
    if blocked == 'measure': b.measuring = lambda: True
    if blocked == 'disabled': b.pick.set(False)
    if blocked == 'replaced': b.data = b.data.copy()
    b.move_marker(event(ax, 'motion_notify_event', [33., 43.]))
    assert b.points == before and b._marker_drag is None
    assert not b.invalidate.called


def test_drag_cannot_move_marker_outside_image():
    b = workspace(); ax = b.selection_ax
    ax.set_xlim(-50, 150); ax.set_ylim(-50, 150); ax.figure.canvas.draw()
    b.select_star(event(ax, 'button_press_event', b.points['A']))
    b.move_marker(event(ax, 'motion_notify_event', [-20., 130.]))
    assert b.points['A'] == (0., 99.)
    b.cancel_marker_drag()
    b.move_marker(event(ax, 'motion_notify_event', [20., 30.]))
    assert b.points['A'] == (0., 99.)
