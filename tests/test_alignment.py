import numpy as np
import pytest
from astropy.io import fits

from pastrastack import AlignmentConfig, DetectionConfig, align, detect_stars
from pastrastack.registration import transform_points
from pastrastack.resampling import combine, resample_frame, union_canvas


STARS = np.array([[25, 25], [80, 28], [41, 78], [95, 90], [76, 58]], dtype=float)
DETECTION = DetectionConfig(smoothing_sigma=1.2, min_separation=9, centroid_radius=6)


def make_matrix(angle, shift):
    theta = np.radians(angle)
    rotation = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
    matrix = np.eye(3)
    matrix[:2, :2] = rotation
    matrix[:2, 2] = np.array([63.5, 63.5]) - rotation @ [63.5, 63.5] + shift
    return matrix


def render(xy, flux=None, seed=0, noise=.4):
    yy, xx = np.mgrid[:128, :128]
    image = np.full((128, 128), 100.)
    if flux is None:
        flux = np.array([900, 650, 1100, 500, 750])[:len(xy)]
    for (x, y), value in zip(xy, flux):
        image += value * np.exp(-((xx-x)**2 + (yy-y)**2) / (2 * 1.7**2))
    image += np.random.default_rng(seed).normal(0, noise, image.shape)
    return image


@pytest.mark.parametrize("angle,shift", [(0, (3.4, -2.7)), (13, (-2.2, 3.1)), (-31, (1.1, -2.2))])
def test_recovers_known_rotation_and_translation(angle, shift):
    forward = make_matrix(angle, shift)
    moving = render(transform_points(STARS, forward), seed=1)
    result = align(np.stack([render(STARS), moving]), reference_index=0,
                   config=AlignmentConfig(detection=DETECTION, match_tolerance=1, max_rms=.2))
    assert result.accepted.all()
    estimated = result.diagnostics[1].matrix
    residual = transform_points(transform_points(STARS, forward), estimated) - STARS
    assert np.max(np.linalg.norm(residual, axis=1)) < .08
    assert np.linalg.det(estimated[:2, :2]) == pytest.approx(1)
    stacked = result.stack()
    assert stacked.data.shape[0] >= 128 and stacked.data.shape[1] >= 128


def test_matching_rejects_an_unrelated_source_and_handles_missing_star():
    forward = make_matrix(8, (2, -3))
    points = np.vstack([transform_points(STARS[:4], forward), [15, 105]])
    frames = np.stack([render(STARS), render(points, [900, 650, 1100, 500, 1400])])
    result = align(frames, reference_index=0, config=AlignmentConfig(detection=DETECTION))
    assert result.diagnostics[1].accepted
    assert result.diagnostics[1].n_matched == 4


def test_one_star_requires_explicit_translation_model():
    frames = np.stack([render(STARS[:1]), render(STARS[:1] + [3.35, -2.6])])
    with pytest.raises(ValueError, match="No reference"):
        align(frames)
    result = align(frames, reference_index=0, config=AlignmentConfig(model="translation"))
    assert result.accepted.all()
    np.testing.assert_allclose(result.diagnostics[1].shift_xy, [-3.35, 2.6], atol=.05)
    assert result.diagnostics[1].rotation_deg == 0
    assert "not measured" in result.diagnostics[1].reason


def test_two_star_mode_is_explicit_and_diagnostic():
    forward = make_matrix(11, (1, -1))
    frames = np.stack([render(STARS[:2]), render(transform_points(STARS[:2], forward))])
    result = align(frames, reference_index=0,
                   config=AlignmentConfig(min_matches=2, detection=DETECTION))
    assert result.accepted.all()
    assert "no third-star" in result.diagnostics[1].reason
    np.testing.assert_allclose(result.diagnostics[1].matrix, np.linalg.inv(forward), atol=.03)


@pytest.mark.parametrize('points', [[[25,25],[25,25],[41,78]], [[25,25],[80,28],[5,5]]])
def test_manual_reference_anchors_reject_duplicate_or_missing_stars(points):
    with pytest.raises(ValueError, match='Selected anchors|selected anchor'):
        align(np.stack([render(STARS)]), reference_index=0,
              config=AlignmentConfig(reference_anchors=points, detection=DETECTION))


def test_invalid_frame_rejected_and_original_indices_preserved():
    frames = np.stack([render(STARS), np.zeros((128, 128)), render(STARS + [2, 1])])
    result = align(frames, frame_indices=[2, 0, 1], reference_index=0,
                   config=AlignmentConfig(detection=DETECTION))
    assert result.frame_indices.tolist() == [2, 0, 1]
    assert result.accepted.tolist() == [True, True, False]
    assert result.diagnostics[2].matrix is None
    assert result.stack().frame_indices.tolist() == [2, 0]


def test_union_canvas_contains_every_transformed_pixel_footprint():
    matrices = [make_matrix(21, (-8, 4)), make_matrix(-12, (7, -6)), np.eye(3)]
    shape, origin = union_canvas((128, 128), matrices)
    corners = np.array([[-.5, -.5], [127.5, -.5], [127.5, 127.5], [-.5, 127.5]])
    for matrix in matrices:
        points = transform_points(corners, matrix)
        assert np.all(points >= np.array(origin) - .5 - 1e-8)
        assert np.all(points <= np.array(origin) + np.array(shape[::-1]) - .5 + 1e-8)


def test_padding_is_excluded_from_mean_and_nan_holes_have_no_weight():
    from pastrastack import FrameAlignment
    frames = np.full((2, 12, 12), 7.)
    frames[1, 5, 5] = np.nan
    matrix = np.eye(3)
    matrix[:2, 2] = [4, -3]
    diagnostics = [FrameAlignment(0, True, "reference", np.eye(3), 0),
                   FrameAlignment(1, True, "rigid", matrix, 0)]
    result = combine(frames, diagnostics)
    np.testing.assert_allclose(result.data[np.isfinite(result.data)], 7.)
    assert set(np.unique(result.coverage)) == {0, 1, 2}
    assert np.isnan(result.data[result.coverage == 0]).all()


def test_single_resampling_preserves_integer_shift_and_flux():
    frame = np.arange(144, dtype=float).reshape(12, 12)
    matrix = np.eye(3)
    matrix[:2, 2] = [-4, 3]
    shape, origin = union_canvas(frame.shape, [matrix])
    numerator, weight = resample_frame(frame, matrix, shape, origin)
    assert numerator.sum() == pytest.approx(frame.sum())
    assert weight.sum() == pytest.approx(frame.size)


def test_scaled_fits_reads_selected_exposures(tmp_path):
    data = np.stack([render(STARS), render(STARS + [2, 1]), render(STARS + [-1, 2])]).astype(np.uint16)
    path = tmp_path / "unsigned.fits"
    fits.writeto(path, data)
    result = align(path, frame_indices=[2, 0], reference_index=0,
                   config=AlignmentConfig(detection=DETECTION))
    np.testing.assert_array_equal(result.frames, data[[2, 0]])
    assert result.accepted.all()


def test_detector_rejects_hot_pixel_and_saturated_star():
    image = render(STARS[:2])
    image[105, 105] = 50000
    catalog = detect_stars(image, DetectionConfig(saturation=800, smoothing_sigma=1.2))
    assert len(catalog) == 1
    np.testing.assert_allclose(catalog.xy[0], STARS[1], atol=.1)


@pytest.mark.parametrize("indices", [[0, 0], [-1], [0.5], []])
def test_bad_indices_rejected(indices):
    with pytest.raises(ValueError):
        align(np.stack([render(STARS)]), frame_indices=indices)


def test_whole_pixel_alignment_preserves_samples_without_wrap_or_interpolation():
    from pastrastack.resampling import integer_translation_matrix, shift_frame_integer
    frame = np.arange(144, dtype=float).reshape(12, 12)
    frame[4, 5] = np.nan
    matrix = np.eye(3)
    matrix[:2, 2] = [-3.7, 2.3]
    rounded = integer_translation_matrix(matrix)
    np.testing.assert_array_equal(rounded[:2, 2], [-4, 2])
    shape, origin = union_canvas(frame.shape, [rounded])
    values, weight = shift_frame_integer(frame, matrix, shape, origin)
    assert set(np.unique(weight)) == {0., 1.}
    x, y = (rounded[:2, 2]-origin).astype(int)
    np.testing.assert_array_equal(values[y:y+12, x:x+12], np.nan_to_num(frame))
    np.testing.assert_array_equal(weight[y:y+12, x:x+12], np.isfinite(frame))
    assert values.sum() == np.nansum(frame)
    assert weight.sum() == np.isfinite(frame).sum()
    assert np.all(values[weight == 0] == 0)
    with pytest.raises(ValueError, match='full shifted'):
        shift_frame_integer(frame, matrix, (8, 8), origin)
    with pytest.raises(ValueError, match='rotation needs'):
        integer_translation_matrix(make_matrix(2, (0, 0)))
