"""Exercise actual Matplotlib event transforms without a window server."""
from types import SimpleNamespace
import numpy as np
import pytest
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backend_bases import MouseEvent
from pastrastack.gui_plot_gestures import install_plot_gestures


@pytest.mark.parametrize('scale,inverted', [('linear', False), ('log', False), ('linear', True)])
@pytest.mark.parametrize('secondary_button', [2, 3])
def test_cursor_stays_fixed_and_drag_uses_right_button(scale, inverted, secondary_button):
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
    event.button=secondary_button; gestures.press(event)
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


def test_navigation_repaints_only_active_panel_and_finishes_with_full_draw():
    from unittest.mock import patch
    fig=Figure(layout='constrained');canvas=FigureCanvasAgg(fig)
    left,right=fig.subplots(1,2)
    data=np.arange(100).reshape(10,10)
    left.imshow(data);right.imshow(data)
    gestures=install_plot_gestures(canvas);canvas.draw()
    engine=fig.get_layout_engine()
    with patch.object(right,'draw',wraps=right.draw) as sibling:
        gestures.scroll(SimpleNamespace(inaxes=left,step=1,xdata=3,ydata=4))
        assert sibling.call_count==0
        gestures._finish()
        assert sibling.call_count==1
    assert fig.get_layout_engine() is engine
    np.testing.assert_array_equal(left.images[0].get_array(),data)
    finished=np.asarray(canvas.buffer_rgba()).copy()
    canvas.draw()
    np.testing.assert_array_equal(finished,np.asarray(canvas.buffer_rgba()))


def test_pending_pointer_updates_are_coalesced_and_cancelled_on_close():
    from unittest.mock import Mock
    fig=Figure();canvas=FigureCanvasAgg(fig);ax=fig.add_subplot();canvas.draw()
    gestures=install_plot_gestures(canvas)
    widget=Mock(); widget.after.side_effect=range(1000)
    gestures._widget=widget
    for _ in range(10):
        gestures.scroll(SimpleNamespace(inaxes=ax,step=1,xdata=.5,ydata=.5))
    assert sum(call.args[0]==1 for call in widget.after.call_args_list)==1
    # All zoom increments affect limits even though only one repaint is pending.
    assert ax.get_xlim()[1]-ax.get_xlim()[0]==pytest.approx(1.2**-10)
    gestures.close()
    assert gestures._draw_timer is gestures._finish_timer is None
    assert not gestures._pending_axes


def test_hidden_toolbar_preserves_cursor_without_formatting_invisible_status():
    from unittest.mock import Mock
    from pastrastack.gui_plot_toolbar import PlotToolbar
    toolbar=Mock()
    event=SimpleNamespace(inaxes=None)
    PlotToolbar.mouse_move(toolbar,event)
    toolbar._update_cursor.assert_called_once_with(event)
    toolbar._mouse_event_to_message.assert_not_called()
    toolbar.set_message.assert_not_called()
