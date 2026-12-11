import numpy as np
import pytest
from astropy.io import fits

from pastrastack import AlignmentConfig, CoreConfig, StackResult, align, pastraPlot, stack
from pastrastack.core import ideal_peak_fraction, locate_core
from pastrastack.resampling import resample_frame


def star(x=32., y=32., sigma=1.5, flux=20000., shape=(64, 64), background=100.):
    yy, xx = np.indices(shape)
    profile = np.exp(-((xx-x)**2+(yy-y)**2)/(2*sigma**2))
    return background + flux * profile / profile.sum()


def test_local_core_recovers_subpixel_translation_and_flags_ambiguity():
    frames = np.stack([star(), star(35.3, 29.6), np.full((64, 64), 100.)])
    aligned = align(frames, reference_index=0, config=AlignmentConfig(model='core'))
    assert aligned.accepted.tolist() == [True, True, False]
    np.testing.assert_allclose(aligned.diagnostics[1].shift_xy, [-3.3, 2.4], atol=.05)
    assert aligned.diagnostics[1].core_snr > 5
    assert np.isfinite(aligned.diagnostics[1].quality)
    double = star(28, 32) + star(36, 32) - 100
    with pytest.raises(ValueError, match='Ambiguous'):
        locate_core(double, (32, 32), CoreConfig())


def test_quality_normalizes_brightness_and_distinguishes_width():
    c = CoreConfig()
    sharp = locate_core(star(), (32, 32), c)
    brighter = locate_core(star(flux=100000), (32, 32), c)
    blurry = locate_core(star(sigma=3), (32, 32), c)
    assert sharp.quality == pytest.approx(brighter.quality, rel=1e-6)
    assert sharp.quality > blurry.quality * 3
    assert blurry.snr > c.min_snr


def test_core_is_not_an_isolated_hot_pixel_or_saturated_star():
    image = np.full((64, 64), 100.)
    image[32, 32] = 100000
    with pytest.raises(ValueError, match='isolated pixel'):
        locate_core(image, (32, 32), CoreConfig())
    with pytest.raises(ValueError, match='Saturated'):
        locate_core(star(), (32, 32), CoreConfig(saturation=500))


def test_core_refinement_tracks_sharp_feature_despite_changing_halo():
    fixed = star() + star(31, 32, sigma=6, flux=60000, background=0)
    moving = star(34.4, 30.8) + star(37, 29, sigma=7, flux=60000, background=0)
    result = align(np.stack([fixed, moving]), reference_index=0,
                   config=AlignmentConfig(model='core'))
    assert result.accepted.all()
    np.testing.assert_allclose(result.diagnostics[1].shift_xy, [-2.4, 1.2], atol=.2)


def test_saved_groups_reuse_cache_and_keep_full_canvas(tmp_path, monkeypatch):
    import pastrastack.pipeline as pipeline
    cube = np.stack([star(32+i*.1, 32-i*.05, sigma=1.2+i*.08) for i in range(20)])
    cube = np.concatenate([cube, np.full((1, 64, 64), 100.)])
    source = tmp_path / 'input.fits'
    fits.writeto(source, cube.astype(np.uint16))
    with pytest.warns(UserWarning, match='not Strehl'):
        result = stack(source, output_dir=tmp_path / 'run', reference_index=0, batch_size=7, storage='cached')
    assert len(result.ranked_indices) == 20
    assert len(result.lucky_image.frame_indices) == 1
    assert len(result.all_image.frame_indices) == 20
    assert not result.diagnostics['accepted'][-1]
    assert result.diagnostics['reason'][-1]
    assert result.all_image.data.shape[0] >= 64
    assert result.all_image.data.shape[1] > 64
    assert result.lucky_image.data.shape == result.all_image.data.shape
    assert result.quality_method == 'peak_fraction'
    source.unlink()
    def forbidden(*args, **kwargs):
        raise AssertionError('Cached groups must not reread, realign, or resample')
    monkeypatch.setattr(pipeline, 'align', forbidden)
    monkeypatch.setattr(pipeline, 'resample_frame', forbidden)
    monkeypatch.setattr(pipeline, '_source', forbidden)
    reopened = StackResult.open(result.output_dir)
    image = reopened.group['43']
    assert len(image.frame_indices) == 9
    assert image.path.exists()
    top, rest = reopened.group['0-50'], reopened.group['50-100']
    assert not set(top.frame_indices) & set(rest.frame_indices)
    assert set(top.frame_indices) | set(rest.frame_indices) == set(result.ranked_indices)
    full = reopened.all_image
    expected = np.nan_to_num(top.data)*top.weight + np.nan_to_num(rest.data)*rest.weight
    np.testing.assert_allclose(expected, np.nan_to_num(full.data)*full.weight, atol=1e-9)
    np.testing.assert_array_equal(top.coverage+rest.coverage, full.coverage)
    with fits.open(image.path) as hdus:
        assert hdus[0].header['NCOMBINE'] == 9
        assert hdus[0].header['QUALITY'] == 'peak_fraction'
        assert hdus['FRAMES'].data['frame_index'].tolist() == image.frame_indices.tolist()
        assert hdus['FRAMES'].data['matrix'].shape == (9, 3, 3)
    for key in ('-5', '101', '50-40', 'x', '0-0', 'nan', 'inf', '1-2-3'):
        with pytest.raises(ValueError):
            reopened.group[key]


def test_strehl_estimate_uses_supplied_sampled_psf(tmp_path):
    ideal = star(sigma=1.5, background=0)
    cube = np.stack([star(sigma=1.5), star(sigma=3)])
    result = stack(cube, output_dir=tmp_path/'strehl', reference_index=0, ideal_psf=ideal)
    assert result.quality_method == 'strehl_estimate'
    assert result.diagnostics['quality'][0] == pytest.approx(1., rel=1e-6)
    assert result.diagnostics['quality'][1] < .3
    assert (result.output_dir / 'data' / 'ideal_psf.fits').exists()
    with pytest.raises(ValueError, match='full quality aperture'):
        ideal_peak_fraction(np.ones((5, 5)), 20)


def test_cached_mean_matches_direct_resampling_and_preserves_nan_mask(tmp_path):
    cube = np.stack([star(), star(35.25, 29.6)])
    cube[1, 1, 1] = np.nan
    with pytest.warns(UserWarning):
        result = stack(cube, output_dir=tmp_path/'mean', reference_index=0)
    image = result.all_image
    total, weight = np.zeros_like(image.data), np.zeros_like(image.data)
    for row in result.diagnostics:
        num, valid = resample_frame(cube[row['frame_index']], row['matrix'],
                                   image.data.shape, image.origin_xy)
        total += num
        weight += valid
    np.testing.assert_allclose(image.weight, weight, atol=1e-7)
    np.testing.assert_allclose(image.data[weight > 1e-8], (total/np.where(weight > 0, weight, 1))[weight > 1e-8], rtol=1e-6)
    assert np.isnan(image.data[image.coverage == 0]).all()


def test_small_groups_are_disjoint_and_empty_groups_raise(tmp_path):
    with pytest.warns(UserWarning):
        result = stack(np.stack([star(), star(sigma=2)]), output_dir=tmp_path/'small')
    assert len(result.group['5'].frame_indices) == 1
    with pytest.raises(ValueError, match='No exposures'):
        result.group['5-10']
    with pytest.raises(FileExistsError):
        stack(np.stack([star()]), output_dir=result.output_dir)


def test_plot_accepts_stacked_data(tmp_path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with pytest.warns(UserWarning):
        result = stack(np.stack([star()]), output_dir=tmp_path/'plot')
    ax = pastraPlot(result.lucky_image, show=False)
    assert len(ax.images) == 1
    assert ax.images[0].get_array().shape == result.lucky_image.data.shape
    plt.close('all')


def test_rigid_pipeline_retains_rotation_and_ranked_output(tmp_path):
    from test_alignment import DETECTION, STARS, make_matrix, render
    from pastrastack.registration import transform_points
    forward = make_matrix(9, (2, -1))
    cube = np.stack([render(STARS), render(transform_points(STARS, forward))])
    with pytest.warns(UserWarning):
        result = stack(cube, output_dir=tmp_path/'rigid', reference_index=0,
                       config=AlignmentConfig(model='rigid', detection=DETECTION))
    assert len(result.ranked_indices) == 2
    assert result.diagnostics['rotation_deg'][1] == pytest.approx(-9, abs=.1)
    assert result.all_image.data.shape[0] > 128


def test_quality_rejects_truncated_aperture_and_local_nan():
    with pytest.raises(ValueError, match='outside exposure'):
        locate_core(star(12, 32), (12, 32), CoreConfig())
    image = star()
    image[32, 45] = np.nan
    with pytest.raises(ValueError, match='Nonfinite'):
        locate_core(image, (32, 32), CoreConfig())


def test_quality_estimates_only_sparse_known_wing_defects_without_changing_pixels():
    image = star(sigma=2.5)
    clean = locate_core(image, (32, 32), CoreConfig())
    known = np.zeros(image.shape, dtype=bool)
    known[32, 45] = True
    image[known] = np.nan
    measured = locate_core(image, (32, 32), CoreConfig(_quality_bad_pixels=known))
    assert measured.quality == pytest.approx(clean.quality, rel=1e-5)
    np.testing.assert_allclose(measured.xy, clean.xy, atol=1e-10)
    assert np.isnan(image[known]).all()
    # A neighbouring missing pixel is not an isolated repair, even if known.
    known[32, 46] = True
    image[known] = np.nan
    with pytest.raises(ValueError, match='not isolated'):
        locate_core(image, (32, 32), CoreConfig(_quality_bad_pixels=known))


def test_quality_rejects_significant_missing_signal():
    image = star()
    # An isolated defect in a bright companion's wings must not be estimated
    # when its missing signal could meaningfully alter the quality score.
    image += star(x=46, y=32, sigma=2, flux=20000, background=0)
    known = np.zeros(image.shape, dtype=bool)
    known[32, 46] = True
    image[known] = np.nan
    with pytest.raises(ValueError, match='too significant'):
        locate_core(image, (32, 32), CoreConfig(_quality_bad_pixels=known))


def test_persistent_wing_defect_does_not_prevent_stacking(tmp_path):
    from pastrastack.processing import ProcessingConfig
    cube = np.stack([star(sigma=2.5) for _ in range(10)])
    cube[:, 32, 49] = 100000
    with pytest.warns(UserWarning, match='not Strehl'):
        result = stack(cube, output_dir=tmp_path/'wing_defect', verbose=False,
                       processing=ProcessingConfig(bad_pixels=True), groups=['100'])
    assert len(result.ranked_indices) == 10
    with fits.open(result.group['100'].path) as hdus:
        # Defects remain absent in science, even though ranking flux is estimated.
        assert hdus['WEIGHT'].data.min() == 0
    with fits.open(tmp_path/'wing_defect/data/bad_pixels.fits') as hdus:
        assert hdus[0].data[32, 49] == 1


def test_progress_default_and_quiet(tmp_path, capsys):
    cube = np.stack([star(), star(sigma=2), star(sigma=3)])
    for mode in ('default', 'quiet'):
        options = {} if mode == 'default' else {'verbose': False}
        with pytest.warns(UserWarning, match='not Strehl'):
            result = stack(cube, output_dir=tmp_path/mode, **options)
        result.group['50']
        output = capsys.readouterr().out
        if mode == 'default':
            assert 'Aligning and measuring quality' in output
            assert 'Resampling selected exposures' in output
            assert 'Stacking 0–50%' in output
            assert '3/3 exposures accepted' in output
            assert str(result.output_dir) in output
        else:
            assert output == ''
    reopened = StackResult.open(result.output_dir, verbose=False)
    reopened.group['80']
    assert capsys.readouterr().out == ''


def test_groups_are_explicit_and_lazy_without_extra_resampling(tmp_path, monkeypatch):
    from pastrastack import ProcessingConfig
    from pastrastack import compact
    cube = np.stack([star(sigma=1.5+i*.01) for i in range(40)])
    calls=[]
    actual = compact.resampled
    def recorded(result, read, position):
        calls.append(position)
        return actual(result, read, position)
    monkeypatch.setattr(compact, 'resampled', recorded)
    options=dict(verbose=False, reference_index=0, processing=ProcessingConfig(bad_pixels=False))
    result = stack(cube, output_dir=tmp_path/'lazy', **options)
    assert not result.saved_groups and not calls
    result.group['1']
    assert result.saved_groups == [(0.,1.)] and calls == [0]
    calls.clear()
    explicit = stack(cube, output_dir=tmp_path/'explicit', groups=[1,5], **options)
    assert explicit.saved_groups == [(0.,1.), (0.,5.)]
    assert calls == [0,0,1]  # 1 exposure + 2 exposures, never the full 40.
    assert not (explicit.output_dir/'data/unaligned.fits').exists()
    np.testing.assert_array_equal(result.group['5'].data, explicit.group['5'].data)


@pytest.mark.parametrize('groups', [['bad'], ['nan'], [101], ['5-1'], ['1-2-3']])
def test_invalid_initial_groups_fail_before_creating_output(tmp_path, groups):
    with pytest.raises(ValueError, match='Invalid group'):
        stack('not_read.fits', output_dir=tmp_path/'run', groups=groups)
    assert not (tmp_path/'run').exists()
