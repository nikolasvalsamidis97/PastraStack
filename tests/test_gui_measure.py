"""Exercise the ruler with real Matplotlib transforms, without a window server."""
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.transforms import Affine2D

from pastrastack.gui_measure import ImageRuler, pixel_transform, separation, header_calibration, prepared_header


def viewer(data=None, *, extent=None, origin='lower'):
    fig = Figure(); canvas = FigureCanvasAgg(fig); ax = fig.add_subplot()
    im = ax.imshow(np.zeros((40, 50)) if data is None else data, extent=extent, origin=origin)
    report = []
    state = SimpleNamespace(enabled=True, mode='Free click')
    ruler = ImageRuler(enabled=lambda: state.enabled, mode=lambda: state.mode,
                       report=report.append, calibration=lambda m: header_calibration(m['header']))
    ruler.register(im)
    canvas.draw()
    return ruler, im, state, report


def click(ruler, im, xy, button=1):
    x, y = pixel_transform(im).transform(xy)
    ruler.click(SimpleNamespace(button=button, inaxes=im.axes, canvas=im.figure.canvas, x=x, y=y))


def move(ruler, im, xy):
    x, y = pixel_transform(im).transform(xy)
    ruler.motion(SimpleNamespace(canvas=im.figure.canvas, x=x, y=y))


def test_drag_free_endpoint_updates_distance_without_redrawing_image():
    from unittest.mock import patch
    ruler, im, state, report = viewer(extent=(-14.5, 10.5, -12.5, 7.5))
    im.set_transform(Affine2D().rotate_deg(25)+im.axes.transData)
    ruler.register(im, header={'ASTSCALE': .1})
    click(ruler, im, (10, 10)); click(ruler, im, (30, 30))
    state.mode = 'Snap to centre'  # The existing free endpoint remains draggable.
    click(ruler, im, (30, 30))
    assert ruler.drag_index == 1
    with patch.object(im, 'draw', wraps=im.draw) as draw:
        move(ruler, im, (13, 14))
        assert draw.call_count == 0
    np.testing.assert_allclose(ruler.points, [[10, 10], [13, 14]])
    assert report[-1] == '5.000 image pixels · 0.500 arcsec'
    ruler.release(SimpleNamespace(canvas=im.figure.canvas))
    assert ruler.drag_index is None
    assert all(not artist.get_animated() for artist in ruler.overlays)
    before = np.asarray(im.figure.canvas.buffer_rgba()).copy()
    im.figure.canvas.draw()
    np.testing.assert_array_equal(before, np.asarray(im.figure.canvas.buffer_rgba()))


def test_snapped_point_stays_red_and_fixed_in_a_mixed_measurement():
    from matplotlib.colors import to_hex
    yy, xx = np.mgrid[:60, :60]
    data = 10 + 500*np.exp(-((xx-15.35)**2+(yy-20.7)**2)/3.2**2)
    ruler, im, state, report = viewer(data)
    state.mode = 'Snap to centre'
    click(ruler, im, (16.3, 19.8))
    state.mode = 'Free click'
    click(ruler, im, (40, 40))
    assert ruler.snapped == [True, False]
    assert to_hex(ruler.overlays[2].get_color()) == '#ff6262'
    assert to_hex(ruler.overlays[3].get_color()) == '#49ced0'
    original = np.array(ruler.points)
    click(ruler, im, original[0]); move(ruler, im, (25, 30))
    np.testing.assert_array_equal(ruler.points, original)
    assert ruler.drag_index is None
    click(ruler, im, original[1]); move(ruler, im, (45, 50))
    np.testing.assert_allclose(ruler.points, [original[0], [45, 50]])
    ruler.release(SimpleNamespace(canvas=im.figure.canvas))
    assert ruler.snapped == [True, False]
    ruler.clear()
    assert ruler.snapped == []


def test_drag_clamps_to_image_edges_and_clear_ends_drag():
    ruler, im, state, report = viewer()
    click(ruler, im, (10, 10)); click(ruler, im, (30, 30))
    click(ruler, im, (10, 10)); move(ruler, im, (-100, 100))
    np.testing.assert_allclose(ruler.points[0], [-.5, 39.5])
    ruler.clear()
    move(ruler, im, (20, 20))
    assert not ruler.points and ruler.drag_index is None and ruler.background is None


@pytest.mark.parametrize('origin', ['lower', 'upper'])
@pytest.mark.parametrize('extent', [None, (-14.5, 10.5, -12.5, 7.5)])
def test_native_pixel_distances_survive_extent_rotation_and_zoom(origin, extent):
    ruler, im, state, report = viewer(extent=extent, origin=origin)
    im.set_transform(Affine2D().rotate_deg(36).scale(-1, 1).translate(30, 2) + im.axes.transData)
    im.axes.set_xlim(-20, 70); im.axes.set_ylim(-20, 60)
    im.figure.canvas.draw()
    click(ruler, im, (10.2, 12.3)); click(ruler, im, (13.2, 16.3))
    assert report[-1] == '5.000 image pixels · angular scale unavailable'
    np.testing.assert_allclose(ruler.overlays[0].get_transform().transform(ruler.points),
                               pixel_transform(im).transform(ruler.points))
    original = im.get_array().copy()
    click(ruler, im, (20, 20))
    assert len(ruler.points) == 1
    np.testing.assert_array_equal(im.get_array(), original)


def test_snap_centres_subpixel_gaussians_and_rejects_empty_patch():
    yy, xx = np.mgrid[:60, :60]
    data = 10 + 500*np.exp(-((xx-15.35)**2+(yy-20.7)**2)/3.2**2)
    data += 300*np.exp(-((xx-42.15)**2+(yy-39.2)**2)/2.5**2)
    ruler, im, state, report = viewer(data)
    state.mode = 'Snap to centre'
    click(ruler, im, (16.3, 19.8)); click(ruler, im, (41.3, 40.1))
    np.testing.assert_allclose(ruler.points, [[15.35, 20.7], [42.15, 39.2]], atol=.01)
    ruler, im, state, report = viewer()
    state.mode = 'Snap to centre'
    click(ruler, im, (15, 15))
    assert not ruler.points
    assert 'No reliable centre' in report[-1]


def test_ruler_leaves_navigation_alone_and_clears_after_image_replacement():
    ruler, im, state, report = viewer()
    click(ruler, im, (10, 10), button=3)
    assert not ruler.points
    state.enabled = False
    click(ruler, im, (10, 10))
    assert not ruler.points
    state.enabled = True
    click(ruler, im, (10, 10)); click(ruler, im, (13, 14))
    canvas = im.figure.canvas
    canvas.figure.clear(); canvas.draw()
    assert ruler.image is None and not ruler.points
    assert 'Click two points' in report[-1]


def test_measurement_remains_in_image_when_north_up_changes():
    ruler, im, state, report = viewer()
    click(ruler, im, (10, 10)); click(ruler, im, (13, 14))
    im.set_transform(Affine2D().rotate_deg(90)+im.axes.transData)
    ruler.refresh()
    np.testing.assert_allclose(ruler.overlays[0].get_transform().transform(ruler.points),
                               pixel_transform(im).transform(ruler.points))
    assert report[-1].startswith('5.000 image pixels')


def celestial_wcs():
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [110, -20]; w.wcs.crpix = [40, 30]
    w.wcs.cdelt = [-.1/3600, .2/3600]
    return w


def test_angular_separation_uses_full_wcs_and_cutout_origin():
    w = celestial_wcs()
    points = np.array([[10, 12], [13, 16]])
    origin = np.array([2000, 1000])
    px, arcsec = separation(points, wcs=w, origin=origin)
    sky = w.pixel_to_world(*(points+origin).T)
    assert px == 5
    assert arcsec == pytest.approx(sky[0].separation(sky[1]).arcsec, abs=1e-10)
    assert arcsec == pytest.approx(np.hypot(.3, .8), rel=1e-5)
    assert header_calibration(w.to_header())[0].has_celestial
    provisional = w.to_header()
    provisional.update(ASTPROV=True, ASTSCALE=.25)
    assert header_calibration(provisional) == (None, .25)


def test_known_scale_is_not_multiplied_by_drizzle_scale_twice():
    ruler, im, state, report = viewer(extent=(0, 25, 0, 20))
    ruler.register(im, header={'ASTSCALE': .07, 'OUTSCALE': .5})
    click(ruler, im, (10, 10)); click(ruler, im, (13, 14))
    assert report[-1] == '5.000 image pixels · 0.350 arcsec'
    assert header_calibration({'OUTSCALE': .5}) == (None, None)
    assert header_calibration({'PIXSCALE': float('nan')}) == (None, None)
    assert header_calibration({'PIXSCALE': .14}) == (None, .14)


def test_preview_bayer_and_crop_metadata_matches_prepared_grid():
    w = celestial_wcs(); h = w.to_header(); h['BAYERPAT'] = 'RGGB'
    config = SimpleNamespace(bayer='auto', crop=(3, 4, 20, 20))
    p = prepared_header(h, config)
    prepared_wcs, _ = header_calibration(p)
    points = np.array([[0, 0], [4, 5]])
    actual = prepared_wcs.pixel_to_world(*points.T)
    expected = w.pixel_to_world(*(2*(points+[3, 4])+.5).T)
    np.testing.assert_allclose(actual.separation(expected).arcsec, 0, atol=1e-8)
    assert prepared_header(fits.Header({'PIXSCALE': .1, 'BAYERPAT': 'RGGB'}), config)['PIXSCALE'] == .2


def test_live_gaia_and_cluster_calibration_only_apply_to_matching_image():
    from pastrastack.gui_plot_controls import PlotControlsMixin
    w = celestial_wcs()
    a = SimpleNamespace(current_path='/tmp/one.fits', solution=SimpleNamespace(wcs=w, provisional=False, scale_arcsec=.1),
                        cluster=SimpleNamespace(applied={'/tmp/two.fits': ({}, {'calibration_scale': .12})}))
    host = SimpleNamespace(app=SimpleNamespace(astrometry=a))
    resolve = lambda p: PlotControlsMixin.measure_calibration(host, {'header': {}, 'path': p})
    assert resolve('/tmp/one.fits') == (w, None)
    assert resolve('/tmp/two.fits') == (None, .12)
    assert resolve('/tmp/other.fits') == (None, None)
    a.solution.provisional = True
    assert resolve('/tmp/one.fits') == (None, .1)
    assert resolve('/tmp/two.fits') == (None, .12)


def test_measuring_does_not_select_remove_or_nudge_science_markers():
    from pastrastack.gui import PastraStackApp
    from pastrastack.gui_astrometry import AstrometryWorkspace
    from pastrastack.gui_binary import BinaryWorkspace
    for cls, handler in [(PastraStackApp, 'select_anchor'), (AstrometryWorkspace, 'select_star'),
                         (BinaryWorkspace, 'select_star'), (BinaryWorkspace, 'nudge_marker')]:
        host = cls.__new__(cls)
        host.measure_enabled = SimpleNamespace(get=lambda: True)
        # Return before accessing any selection/marker state, even in a solved image.
        getattr(host, handler)(SimpleNamespace())
