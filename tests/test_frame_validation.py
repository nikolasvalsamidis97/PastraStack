"""Zero-filled camera frames must not become references or ranked science data."""

import numpy as np
import pytest
from astropy.io import fits

from pastrastack import AlignmentConfig, StackResult, align, stack
from test_pipeline import star


def sparse_exposure():
    # A resolved bright patch can pass hot-pixel rejection and score highly,
    # despite a missing background/halo (as in HIP 17382's first exposure).
    image = np.zeros((64, 64))
    image[30:35, 30:35] = star(sigma=.8, background=0)[30:35, 30:35]
    return image


@pytest.mark.parametrize('method', ['mean', ('drizzle', .8, .5)])
@pytest.mark.parametrize('reference_index', [None, 1])
def test_sparse_frames_never_enter_reference_ranking_or_saved_stacks(tmp_path, method, reference_index):
    if isinstance(method, tuple):
        pytest.importorskip('drizzle')
    cube = np.stack([sparse_exposure(), star(), sparse_exposure(), star(33.3, 31.4)])
    source = tmp_path/'input.fits'
    fits.writeto(source, cube.astype(np.uint16))
    with pytest.warns(UserWarning, match='not Strehl'):
        result = stack(source, output_dir=tmp_path/'run', method=method,
                       reference_index=reference_index, batch_size=1, verbose=False)
    assert result.reference_index in (1, 3)
    assert set(result.ranked_indices) == {1, 3}
    assert result.diagnostics['accepted'].tolist() == [False, True, False, True]
    for row in result.diagnostics[[0, 2]]:
        assert 'Nearly blank exposure' in row['reason']
        assert np.isnan(np.ma.filled(row['quality'], np.nan))
        assert np.isnan(np.ma.filled(row['matrix'], np.nan)).all()
    reopened = StackResult.open(result.output_dir, verbose=False)
    assert set(reopened.all_image.frame_indices) == {1, 3}
    assert set(reopened.lucky_image.frame_indices) <= {1, 3}
    assert set(reopened.group['50-100'].frame_indices) <= {1, 3}
    with fits.open(reopened.all_image.path) as hdus:
        assert hdus[0].header['NINPUT'] == 4
        assert hdus[0].header['NACCEPT'] == 2
        assert set(hdus['FRAMES'].data['frame_index']) == {1, 3}


@pytest.mark.parametrize('model', ['core', 'translation', 'rigid'])
def test_alignment_rejects_sparse_frames_for_every_model(model):
    from test_alignment import DETECTION, STARS, render
    sparse = np.zeros((128, 128))
    sparse[62:67, 62:67] = sparse_exposure()[30:35, 30:35]
    cube = np.stack([sparse, render(STARS), render(STARS+[1, -1])])
    result = align(cube, config=AlignmentConfig(model=model, detection=DETECTION))
    assert result.reference_index in (1, 2)
    assert result.accepted.tolist() == [False, True, True]
    assert 'Nearly blank exposure' in result.diagnostics[0].reason
    with pytest.raises(ValueError, match='Selected reference 0 rejected: Nearly blank'):
        align(cube, reference_index=0, config=AlignmentConfig(model=model))


def test_explicit_bad_reference_and_entirely_bad_cube_fail_before_output(tmp_path):
    output = tmp_path/'run'
    cube = np.stack([sparse_exposure(), star()])
    with pytest.warns(UserWarning), pytest.raises(ValueError, match='Selected reference 0 rejected: Nearly blank'):
        stack(cube, reference_index=0, output_dir=output, verbose=False)
    assert not output.exists()
    with pytest.warns(UserWarning), pytest.raises(ValueError, match='No reliable reference'):
        stack(cube[:1], output_dir=output, verbose=False)
    assert not output.exists()


def test_zero_background_and_partial_zero_pixels_are_not_blank_exposures(tmp_path):
    rng = np.random.default_rng(13)
    cube = np.stack([star(background=0), star(33.3, 31.4, background=0)])
    cube += rng.normal(0, .1, cube.shape)
    # Exact zeros at the border plus an ordinary zero-centred noisy background.
    cube[:, :4, :] = 0
    with pytest.warns(UserWarning):
        result = stack(cube, output_dir=tmp_path/'run', verbose=False)
    assert result.diagnostics['accepted'].all()
    assert set(result.ranked_indices) == {0, 1}


def test_nan_padding_does_not_hide_zero_filled_exposure(tmp_path):
    sparse = sparse_exposure()
    sparse[:10, :] = np.nan
    cube = np.stack([sparse, star()])
    with pytest.warns(UserWarning):
        result = stack(cube, output_dir=tmp_path/'run', verbose=False)
    assert result.reference_index == 1
    assert result.ranked_indices.tolist() == [1]
    assert 'Nearly blank exposure' in result.diagnostics['reason'][0]
