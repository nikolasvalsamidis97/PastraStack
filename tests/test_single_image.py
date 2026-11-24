import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from pastrastack.single_image import header_pixel_scale, image_extent, parse_pixel_scale


def test_header_scale_requires_real_celestial_calibration():
    assert header_pixel_scale(fits.Header({"HEAD": "DU897_BV", "HBIN": 1})) is None
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.cdelt = [-.05/3600, .06/3600]
    np.testing.assert_allclose(header_pixel_scale(wcs.to_header()), [.05, .06])


def test_pixel_and_angular_extents():
    extent, unit = image_extent((128, 128), None)
    assert unit == "pixels" and extent == (-.5, 127.5, -.5, 127.5)
    extent, unit = image_extent((128, 128), (.05, .05))
    assert unit == "arcsec"
    np.testing.assert_allclose(extent, [-3.2, 3.2, -3.2, 3.2])
    extent, unit = image_extent((128, 128), (2, 2))
    assert unit == "arcmin"
    np.testing.assert_allclose(extent, [-128/60, 128/60, -128/60, 128/60])


@pytest.mark.parametrize("text", ["-1", "0", "nan", "inf", "1,2,3", "unknown"])
def test_invalid_pixel_scales(text):
    with pytest.raises(ValueError):
        parse_pixel_scale(text)


def test_interactive_controls_change_display_without_mutating_data():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pastrastack.single_image import StrongestImageViewer

    data = np.arange(256, dtype=float).reshape(16, 16)
    viewer = StrongestImageViewer(data, title="Control test")
    before = viewer.artist.get_array().copy()
    viewer.brightness.set_val(-1)
    assert not np.allclose(before, viewer.artist.get_array())
    viewer.contrast.set_val(.5)
    viewer.saturation.set_val(0)
    viewer.range_slider.set_val((20, 200))
    for i in range(4):
        viewer.scale_buttons.set_active(i)
        display = viewer.artist.get_array()
        assert np.isfinite(display).all() and display.min() >= 0 and display.max() <= 1
    viewer.scale_input.set_val(".05")
    assert "arcsec" in viewer.axes.get_xlabel()
    assert "counts" in viewer._format_coord(0, 0)
    viewer.scale_input.set_val("invalid")
    assert viewer.pixel_scale == (.05, .05)
    viewer._reset()
    np.testing.assert_array_equal(data, np.arange(256).reshape(16, 16))
    np.testing.assert_array_equal(viewer.data, data)
    viewer.figure.canvas.draw()
    plt.close(viewer.figure)


def test_navigation_preserves_controls_zoom_and_frame_identity():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pastrastack.single_image import StrongestImageViewer

    frames = np.stack([np.arange(256).reshape(16, 16), np.arange(256).reshape(16, 16)[::-1]])
    viewer = StrongestImageViewer(frames, title="Navigation", frame_indices=[99, 42], pixel_scale_arcsec=.05)
    viewer.brightness.set_val(-1)
    viewer.scale_buttons.set_active(1)
    viewer.range_slider.set_val((20, 200))
    viewer.axes.set_xlim(-.2, .2)
    viewer.axes.set_ylim(-.1, .1)
    assert not viewer.previous_button.active
    viewer.next_button._observers.process("clicked", None)
    assert viewer.position == 1
    np.testing.assert_array_equal(viewer.data, frames[1])
    assert "Rank 2/2 | original frame 42" in viewer.axes.get_title()
    assert viewer.brightness.val == -1
    assert viewer.scale_buttons.value_selected == "Log"
    np.testing.assert_allclose(viewer.range_slider.val, (20, 200))
    np.testing.assert_allclose(viewer.axes.get_xlim(), (-.2, .2))
    np.testing.assert_allclose(viewer.axes.get_ylim(), (-.1, .1))
    assert viewer.pixel_scale == (.05, .05)
    assert not viewer.next_button.active
    viewer.next_image()
    assert viewer.position == 1
    viewer.previous_button._observers.process("clicked", None)
    np.testing.assert_array_equal(viewer.data, frames[0])
    assert viewer.position == 0 and not viewer.previous_button.active
    plt.close(viewer.figure)


def test_larger_selection_uses_full_saved_ranking(tmp_path, monkeypatch):
    import json
    import pastrastack.single_image as module

    cube = np.arange(60*8*8, dtype=float).reshape(60, 8, 8)
    path = tmp_path / "cube.fits"
    fits.writeto(path, cube)
    folder = tmp_path / "preview" / "data"
    folder.mkdir(parents=True)
    scores = np.arange(1, 61, dtype=float)
    scores[25] = scores[26]  # Stable tie handling preserves original index order.
    expected = np.argsort(-scores, kind="stable")[:50]
    (folder / "processing.json").write_text(json.dumps({
        "input_file": str(path), "selection_metric": "median3_peak_minus_background",
        "frame_indices": expected[:10].tolist(), "hdu": 0,
    }))
    np.savetxt(folder / "selection_scores.csv", np.column_stack([np.arange(60), scores]),
               delimiter=",", header="frame_index,score", comments="")
    def unexpected_scan(*args, **kwargs):
        pytest.fail("A complete saved score table should avoid rescanning")
    monkeypatch.setattr(module, "strongest_frames", unexpected_scan)
    frames, _, indices = module.load_strongest_images(path, selection_folder=folder.parent)
    np.testing.assert_array_equal(indices, expected)
    np.testing.assert_array_equal(frames, cube[expected])
