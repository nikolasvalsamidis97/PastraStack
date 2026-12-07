"""Exercise actual Matplotlib event transforms without a window server."""
from types import SimpleNamespace
import numpy as np
import pytest
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backend_bases import MouseEvent
from pastrastack.gui_plot_gestures import install_plot_gestures


@pytest.mark.parametrize('scale,inverted', [('linear', False), ('log', False), ('linear', True)])
def test_cursor_stays_fixed_and_drag_uses_right_button(scale, inverted):
    fig=Figure(); canvas=FigureCanvasAgg(fig); ax=fig.add_subplot()
    ax.set_xscale(scale); ax.set_xlim((100,1) if inverted else (1,100)); ax.set_ylim(0,100)
    canvas.draw(); gestures=install_plot_gestures(canvas)
    assert install_plot_gestures(canvas) is gestures
    point=(20.,30.); before=ax.transData.transform(point)
    original=ax.get_xlim()
    gestures.scroll(SimpleNamespace(inaxes=ax, step=1, xdata=point[0], ydata=point[1]))
    canvas.draw(); np.testing.assert_allclose(ax.transData.transform(point),before)
    gestures.scroll(SimpleNamespace(inaxes=ax, step=-1, xdata=point[0], ydata=point[1]))
    np.testing.assert_allclose(ax.get_xlim(),original)
    event=SimpleNamespace(inaxes=ax,button=1,x=before[0],y=before[1])
    gestures.press(event); assert gestures.drag_axis is None
    event.button=3; gestures.press(event)
    gestures.motion(SimpleNamespace(x=before[0]+30,y=before[1]+20))
    canvas.draw(); np.testing.assert_allclose(ax.transData.transform(point),before+[30,20])
    gestures.release(event); assert gestures.drag_axis is None


def test_three_dimensional_scroll_changes_all_limits():
    fig=Figure();canvas=FigureCanvasAgg(fig);ax=fig.add_subplot(projection='3d')
    gestures=install_plot_gestures(canvas)
    ax.set(xlim=(0,10),ylim=(0,20),zlim=(-10,10))
    gestures.scroll(SimpleNamespace(inaxes=ax,step=1))
    np.testing.assert_allclose(ax.get_zlim(),[-10/1.2,10/1.2])
    gestures.press(SimpleNamespace(inaxes=ax,button=3))
    assert gestures.drag_axis is None  # Axes3D handles right-pan itself.


def test_real_event_dispatch_keeps_3d_zoom_single_and_right_drag_pans():
    fig=Figure(); canvas=FigureCanvasAgg(fig); ax=fig.add_subplot(projection='3d')
    ax.mouse_init(rotate_btn=1, pan_btn=3, zoom_btn=[])
    install_plot_gestures(canvas)
    ax.set(xlim=(0,10),ylim=(0,20),zlim=(-10,10)); canvas.draw()
    x,y=ax.bbox.get_points().mean(axis=0)
    MouseEvent('scroll_event',canvas,x,y,step=1)._process()
    np.testing.assert_allclose(ax.get_zlim(),[-10/1.2,10/1.2])
    old=np.array([ax.get_xlim(),ax.get_ylim(),ax.get_zlim()])
    MouseEvent('button_press_event',canvas,x,y,button=3)._process()
    MouseEvent('motion_notify_event',canvas,x+20,y+10,button=3)._process()
    MouseEvent('button_release_event',canvas,x+20,y+10,button=3)._process()
    new=np.array([ax.get_xlim(),ax.get_ylim(),ax.get_zlim()])
    assert not np.allclose(old,new)
    np.testing.assert_allclose(np.diff(old),np.diff(new))
