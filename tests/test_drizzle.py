"""Photometric/geometric checks and integration tests for optional Drizzle."""

import json
import numpy as np
import pytest
from astropy.io import fits

pytest.importorskip('drizzle')

from pastrastack import AlignmentConfig, FrameAlignment, StackResult, align, pastraPlot, stack
from pastrastack.drizzling import drizzle_frame
from pastrastack.resampling import combine, output_canvas, stacking_options
from test_pipeline import star


def translation(dx=0., dy=0.):
    matrix = np.eye(3)
    matrix[:2, 2] = [dx, dy]
    return matrix


def test_identity_and_half_scale_preserve_counts_and_flux():
    data = np.arange(16*12, dtype=float).reshape(12, 16)
    for scale in (1., .5):
        shape, origin = output_canvas(data.shape, [np.eye(3)], scale)
        numerator, weight = drizzle_frame(data, np.eye(3), shape, origin, scale, 1.)
        output = numerator / weight
        expected = data if scale == 1 else np.repeat(np.repeat(data, 2, axis=0), 2, axis=1)/4
        np.testing.assert_allclose(output, expected, atol=1e-6)
        assert output.sum() == pytest.approx(data.sum(), rel=1e-6)
        assert weight.sum() == pytest.approx(data.size)
        assert origin == ((0., 0.) if scale == 1 else (-.25, -.25))


@pytest.mark.parametrize('scale,pixfrac', [(.5, .8), (1., 1.), (1.3, .7)])
def test_square_drop_matches_independent_area_overlap_calculation(scale, pixfrac):
    data = np.arange(64, dtype=float).reshape(8, 8)
    data[2, 3] = np.nan
    matrix = translation(.31, -.27)
    shape, origin = output_canvas(data.shape, [matrix], scale)
    numerator, weight = drizzle_frame(data, matrix, shape, origin, scale, pixfrac)
    expected_values, expected_weights = np.zeros(shape), np.zeros(shape)
    ox, oy = np.arange(shape[1]), np.arange(shape[0])
    half_width = pixfrac/(2*scale)
    for (y, x), value in np.ndenumerate(data):
        if not np.isfinite(value):
            continue
        cx = (x+.31-origin[0])/scale
        cy = (y-.27-origin[1])/scale
        dx = np.maximum(0, np.minimum(ox+.5, cx+half_width)-np.maximum(ox-.5, cx-half_width))
        dy = np.maximum(0, np.minimum(oy+.5, cy+half_width)-np.maximum(oy-.5, cy-half_width))
        area = np.outer(dy, dx)/(2*half_width)**2
        expected_weights += area
        expected_values += value*scale**2*area
    np.testing.assert_allclose(weight, expected_weights, atol=2e-6)
    np.testing.assert_allclose(numerator, expected_values, rtol=2e-6, atol=2e-6)


def test_rotated_footprints_are_uncropped_and_invalid_pixels_have_no_weight():
    angle = np.deg2rad(23)
    matrix = translation(2.4, -1.7)
    matrix[:2, :2] = [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]]
    frame = np.full((12, 16), 7.)
    frame[2, 3] = np.nan
    shape, origin = output_canvas(frame.shape, [matrix], .5)
    numerator, weight = drizzle_frame(frame, matrix, shape, origin, .5, .8)
    # Every finite input pixel's entire drop contributes to the full canvas.
    assert weight.sum() == pytest.approx(np.isfinite(frame).sum(), rel=1e-6)
    np.testing.assert_allclose(numerator[weight > 1e-8]/weight[weight > 1e-8], 7/4, rtol=1e-6)
    corners = np.array([[-.5, -.5], [15.5, -.5], [15.5, 11.5], [-.5, 11.5]])
    transformed = corners @ matrix[:2, :2].T + matrix[:2, 2]
    assert (transformed >= np.asarray(origin)-.25-1e-8).all()
    assert (transformed <= np.asarray(origin)+(np.array(shape[::-1])-.5)*.5+1e-8).all()


def test_small_drops_leave_uncovered_pixels_nan_and_dithers_fill_them():
    frames = np.full((4, 8, 8), 16.)
    diagnostics = [FrameAlignment(i, True, 'translation', translation(x, y), 1)
                   for i, (x, y) in enumerate([(.25, .25), (.75, .25), (.25, .75), (.75, .75)])]
    one = combine(frames[:1], diagnostics[:1], method='drizzle', pixfrac=.2)
    all_four = combine(frames, diagnostics, method='drizzle', pixfrac=.2)
    assert np.isnan(one.data[2:-2, 2:-2]).any()
    assert np.isfinite(all_four.data[2:-2, 2:-2]).all()
    np.testing.assert_allclose(all_four.data[np.isfinite(all_four.data)], 4.)
    assert (all_four.weight[all_four.coverage == 0] == 0).all()


def test_low_level_alignment_can_select_drizzle():
    aligned = align(np.stack([star(), star(33.25, 31.7)]), reference_index=0,
                    config=AlignmentConfig(model='core'))
    mean = aligned.stack()
    drizzled = aligned.stack(method='drizzle')
    assert drizzled.method == 'drizzle'
    assert drizzled.pixel_scale == .5
    assert drizzled.pixfrac == .8
    assert drizzled.data.shape == tuple(2*n for n in mean.data.shape)
    np.testing.assert_array_equal(drizzled.frame_indices, mean.frame_indices)
    tuple_image = aligned.stack(method=('drizzle', .8, .5))
    np.testing.assert_array_equal(tuple_image.data, drizzled.data)
    np.testing.assert_array_equal(tuple_image.weight, drizzled.weight)


def test_method_tuple_matches_direct_combination_and_reopens_with_normalized_settings(tmp_path):
    cube = np.stack([star(), star(33.25, 31.7)])
    with pytest.warns(UserWarning):
        combined = stack(cube, output_dir=tmp_path/'tuple', method=('drizzle', .7, .4),
                         reference_index=0, verbose=False)
    aligned = align(cube, reference_index=0, config=AlignmentConfig(model='core'))
    direct = aligned.stack(method=('drizzle', .7, .4))
    np.testing.assert_allclose(combined.all_image.data, direct.data, rtol=2e-6)
    np.testing.assert_allclose(combined.all_image.weight, direct.weight, rtol=2e-6)
    reopened = StackResult.open(combined.output_dir, verbose=False)
    assert reopened.method == 'drizzle'
    assert reopened.pixfrac == .7 and reopened.output_scale == .4
    with fits.open(reopened.lucky_image.path) as hdus:
        assert hdus[0].header['COMBINE'] == 'DRIZZLE'
        assert hdus[0].header['PIXFRAC'] == .7
        assert hdus[0].header['OUTSCALE'] == .4


@pytest.mark.parametrize('method,extra', [
    ((), {}), (('drizzle',), {}), (('drizzle', .8), {}),
    (('drizzle', .8, .5, 1), {}), (('mean', .8, .5), {}),
    (('drizzle', 0, .5), {}), (('drizzle', 1.1, .5), {}),
    (('drizzle', .8, 0), {}), (('drizzle', np.nan, .5), {}),
    (('drizzle', .8, np.inf), {}), (('drizzle', None, .5), {}),
    (('drizzle', .8, None), {}), (('drizzle', 'wide', .5), {}),
    (('drizzle', .8, 'small'), {}), (('drizzle', True, .5), {}),
    (('drizzle', .8, .5), {'pixfrac': .8}),
    (('drizzle', .8, .5), {'output_scale': .5}),
    ({'drizzle': [.8, .5]}, {}),
])
def test_invalid_tuple_fails_before_reading_input(method, extra, monkeypatch):
    import pastrastack.pipeline as pipeline
    def forbidden(*args, **kwargs):
        raise AssertionError('Invalid methods must fail before reading any exposures')
    monkeypatch.setattr(pipeline, '_source', forbidden)
    with pytest.raises(TypeError if extra else ValueError):
        stack('not-a-file.fits', method=method, **extra)


def test_drizzle_groups_reopen_without_input_or_drizzle_and_preserve_metadata(tmp_path, monkeypatch):
    import pastrastack.pipeline as pipeline
    frames = np.stack([star(32+i*.08, 32-i*.03, sigma=1.3+i*.05) for i in range(20)])
    path = tmp_path/'input.fits'
    fits.writeto(path, frames)
    with pytest.warns(UserWarning):
        result = stack(path, output_dir=tmp_path/'drizzle', method='drizzle', reference_index=0, storage='cached')
    with pytest.warns(UserWarning):
        baseline = stack(frames, output_dir=tmp_path/'mean', reference_index=0)
    np.testing.assert_array_equal(result.ranked_indices, baseline.ranked_indices)
    np.testing.assert_allclose(result.diagnostics['matrix'], baseline.diagnostics['matrix'])
    assert result.all_image.data.shape == tuple(2*n for n in baseline.all_image.data.shape)
    path.unlink()
    def forbidden(*args, **kwargs):
        raise AssertionError('Cached selection must not rerun source reading, alignment or Drizzle')
    for name in ('align', 'resample_frame', 'drizzle_frame', '_source', 'drizzle_backend'):
        monkeypatch.setattr(pipeline, name, forbidden)
    result = StackResult.open(result.output_dir)
    selected = result.group['43']
    assert len(selected.frame_indices) == 9
    assert selected.method == 'drizzle'
    assert selected.pixel_scale == .5
    first, second, total = result.group['0-50'], result.group['50-100'], result.all_image
    np.testing.assert_allclose(
        np.nan_to_num(first.data)*first.weight + np.nan_to_num(second.data)*second.weight,
        np.nan_to_num(total.data)*total.weight, atol=1e-9,
    )
    np.testing.assert_array_equal(first.coverage+second.coverage, total.coverage)
    with fits.open(selected.path) as hdus:
        header = hdus[0].header
        assert header['COMBINE'] == 'DRIZZLE'
        assert header['OUTSCALE'] == .5
        assert header['PIXFRAC'] == .8
        assert header['FLXSCALE'] == .25
        assert header['KERNEL'] == 'square'
        assert header['DRIZVER']
        assert header['ORIGINX'] == selected.origin_xy[0]
        assert hdus['FRAMES'].data['frame_index'].tolist() == selected.frame_indices.tolist()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ax = pastraPlot(selected, show=False)
    x, y = selected.origin_xy
    h, w = selected.data.shape
    np.testing.assert_allclose(ax.images[0].get_extent(), [x-.25, x+(w-.5)*.5, y-.25, y+(h-.5)*.5])
    plt.close('all')


def test_original_version_one_cache_remains_readable(tmp_path):
    with pytest.warns(UserWarning):
        result = stack(np.stack([star(), star(sigma=2)]), output_dir=tmp_path/'old', storage='cached')
    metadata_path = result.output_dir/'data'/'processing.json'
    metadata = json.loads(metadata_path.read_text())
    for key in ('method', 'output_scale', 'pixfrac', 'drizzle_version', 'storage', 'source_manifest'):
        metadata.pop(key)
    metadata['format_version'] = 1
    metadata_path.write_text(json.dumps(metadata))
    restored = StackResult.open(result.output_dir)
    image = restored.group['50']
    assert image.method == 'mean'
    assert image.pixel_scale == 1
    assert image.pixfrac is None


@pytest.mark.parametrize('kwargs', [
    {'method':'bad'}, {'method':('mean', .8, 1)}, {'method':('mean', 1, .5)},
    {'method':('drizzle', .8, 0)}, {'method':('drizzle', .8, np.nan)},
    {'method':('drizzle', .8, np.inf)}, {'method':('drizzle', 0, .5)},
    {'method':('drizzle', 1.1, .5)}, {'method':('drizzle', np.nan, .5)},
])
def test_invalid_options_fail_before_alignment(kwargs, monkeypatch):
    import pastrastack.pipeline as pipeline
    def forbidden(*args, **kwargs):
        raise AssertionError('Validation should precede input access')
    monkeypatch.setattr(pipeline, '_source', forbidden)
    with pytest.raises(ValueError):
        stack('not-a-real-file.fits', **kwargs)


def test_missing_optional_dependency_has_actionable_error(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, 'drizzle', None)
    with pytest.raises(ImportError, match=r'pastrastack\[drizzle\]'):
        stacking_options('drizzle', None, None)
    assert stacking_options('mean', None, None) == (1., None)


def test_oversampled_canvas_guard_uses_output_pixels(tmp_path, monkeypatch):
    import pastrastack.pipeline as pipeline
    monkeypatch.setattr(pipeline, '_MAX_OUTPUT_PIXELS', 10000)
    with pytest.warns(UserWarning), pytest.raises(ValueError, match='internal pixel limit'):
        stack(np.stack([star()]), output_dir=tmp_path/'too_large', method=('drizzle', .8, .1),
              verbose=False)
    assert not (tmp_path/'too_large').exists()
