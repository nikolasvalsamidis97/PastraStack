from types import SimpleNamespace
import numpy as np
import pytest
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backend_bases import MouseEvent
from matplotlib.transforms import Affine2D
from pastrastack.gui_plot_gestures import install_plot_gestures
from pastrastack.gui_plot_view import image_bounds


@pytest.mark.parametrize('mirrored', [False, True])
def test_zoom_out_stops_at_five_image_spans_and_closeups_remain_available(mirrored):
    fig=Figure(); canvas=FigureCanvasAgg(fig); ax=fig.subplots()
    ax.imshow(np.zeros((40,80)), origin='lower')
    gestures=install_plot_gestures(canvas); canvas.draw()
    if mirrored: gestures.view.toggle_mirror()
    for _ in range(50):
        gestures.scroll(SimpleNamespace(inaxes=ax, step=-10, xdata=13., ydata=17.))
    assert abs(np.diff(ax.get_xlim())[0]) == pytest.approx(400)
    assert abs(np.diff(ax.get_ylim())[0]) == pytest.approx(200)
    limits = [ax.get_xlim(), ax.get_ylim()]
    gestures.scroll(SimpleNamespace(inaxes=ax, step=-10, xdata=13., ydata=17.))
    np.testing.assert_allclose([ax.get_xlim(),ax.get_ylim()],limits)
    assert ax.xaxis_inverted() == mirrored
    for _ in range(6):
        gestures.scroll(SimpleNamespace(inaxes=ax, step=10, xdata=13., ydata=17.))
    assert abs(np.diff(ax.get_xlim())[0]) < 80/5


def test_zoom_limit_tracks_rotated_image_footprint_and_toolbar_changes():
    fig=Figure(); canvas=FigureCanvasAgg(fig); ax=fig.subplots()
    artist=ax.imshow(np.zeros((20,40)),origin='lower')
    artist.set_transform(Affine2D().rotate_deg(30)+ax.transData)
    gestures=install_plot_gestures(canvas)
    bounds=image_bounds(ax)
    ax.set_xlim(-10000,10000); ax.set_ylim(-10000,10000)
    canvas.draw()
    np.testing.assert_allclose([np.ptp(ax.get_xlim()), np.ptp(ax.get_ylim())], 5*np.diff(bounds).ravel())
    # The scientific artist transform is not replaced by the view controls.
    np.testing.assert_allclose((artist.get_transform()-ax.transData).get_matrix(),
                               Affine2D().rotate_deg(30).get_matrix())


def test_mirror_keeps_click_coordinates_pixels_markers_and_colorbar_intact():
    fig=Figure(); canvas=FigureCanvasAgg(fig); ax=fig.subplots()
    data=np.arange(200).reshape(10,20)
    image=ax.imshow(data,origin='lower'); colorbar=fig.colorbar(image,ax=ax)
    marker,=ax.plot([3],[4],'+')
    gestures=install_plot_gestures(canvas); canvas.draw()
    before=ax.transData.transform([3,4]); mid=ax.bbox.x0+ax.bbox.width/2
    gestures.view.toggle_mirror(); canvas.draw()
    after=ax.transData.transform([3,4])
    assert before[0]+after[0] == pytest.approx(2*mid)
    assert after[1] == pytest.approx(before[1])
    click=MouseEvent('button_press_event',canvas,*after,button=1)
    assert click.xdata == pytest.approx(3) and click.ydata == pytest.approx(4)
    np.testing.assert_array_equal(image.get_array(),data)
    np.testing.assert_array_equal(marker.get_xdata(),[3])
    assert not colorbar.ax.xaxis_inverted()
    # Figure/axes rebuilds must retain the user's per-window mirror preference.
    ax.clear(); ax.imshow(data,origin='lower'); canvas.draw()
    assert ax.xaxis_inverted()
    gestures.view.toggle_mirror(); canvas.draw()
    assert not ax.xaxis_inverted()


def test_surface_zoom_is_bounded_by_original_data_extents():
    fig=Figure(); canvas=FigureCanvasAgg(fig); ax=fig.add_subplot(projection='3d')
    y,x=np.mgrid[:10,:20]; z=x+2*y
    ax.plot_surface(x,y,z)
    gestures=install_plot_gestures(canvas); canvas.draw()
    bounds=image_bounds(ax)
    for _ in range(40): gestures.scroll(SimpleNamespace(inaxes=ax,step=-10))
    spans=np.array([np.ptp(ax.get_xlim()),np.ptp(ax.get_ylim()),np.ptp(ax.get_zlim())])
    assert np.all(spans <= 5*np.diff(bounds).ravel()*(1+1e-10))
    gestures.view.toggle_mirror()
    assert ax.xaxis_inverted()
