"""Physical calibration, compatibility checks, raw integrity and persistence."""

import hashlib
import numpy as np
import pytest
from astropy.io import fits

from pastrastack import AlignmentConfig, CoreConfig, StackResult, stack
from pastrastack.calibration import _load_calibration
from test_pipeline import star
from test_frame_validation import sparse_exposure


def master(tmp_path, name, data, header=None):
    path = tmp_path/(name+'.fits')
    fits.writeto(path, np.asarray(data), header=fits.Header(header or {}))
    return path


@pytest.mark.parametrize('method', ['mean', ('drizzle', .8, .5)])
@pytest.mark.parametrize('kinds', [('bias',), ('flat',), ('bias', 'flat')])
def test_calibration_recovers_known_science_before_ranking_and_resampling(tmp_path, method, kinds):
    if isinstance(method, tuple):
        pytest.importorskip('drizzle')
    y, x = np.indices((64, 64))
    bias = 100 + .3*x + .1*y
    flat = 1 + .5*np.sin(x*.15)*np.cos(y*.12)
    flat /= np.median(flat)
    truth = np.stack([star(30+i*.8, 33-i*.4, sigma=1.2+i*.2, background=25) for i in range(4)])
    raw = truth.copy()
    options = {}
    if 'flat' in kinds:
        raw *= flat
        options['flat'] = master(tmp_path, 'flat', flat*3000, {'FILTER': 'SDSSi', 'HBIN': 1})
    if 'bias' in kinds:
        raw += bias
        options['bias'] = master(tmp_path, 'bias', bias, {'HBIN': 1, 'GAIN': 300})
    source = master(tmp_path, 'science', raw, {'FILTER': 'SDSSi', 'HBIN': 1, 'GAIN': 300})
    with pytest.warns(UserWarning, match='not Strehl'):
        expected = stack(truth, method=method, output_dir=tmp_path/'expected', verbose=False)
    with pytest.warns(UserWarning, match='not Strehl'):
        actual = stack(source, method=method, calibration=options, storage='cached',
                       output_dir=tmp_path/'actual', batch_size=2, verbose=False)
    assert actual.reference_index == expected.reference_index
    np.testing.assert_array_equal(actual.ranked_indices, expected.ranked_indices)
    np.testing.assert_allclose(actual.diagnostics['matrix'], expected.diagnostics['matrix'], atol=1e-12)
    np.testing.assert_allclose(actual.diagnostics['quality'], expected.diagnostics['quality'], rtol=1e-12)
    np.testing.assert_allclose(actual.all_image.data, expected.all_image.data, rtol=2e-6, atol=1e-5)
    np.testing.assert_array_equal(fits.getdata(source), raw)
    with fits.open(actual.output_dir/'data'/'calibration.fits') as hdus:
        for kind in kinds:
            expected_master = bias if kind == 'bias' else flat
            np.testing.assert_allclose(hdus[kind.upper()].data, expected_master, rtol=1e-14)
    for kind, path in options.items():
        assert actual.calibration[kind]['sha256'] == hashlib.sha256(path.read_bytes()).hexdigest()
        path.unlink()
    source.unlink()
    reopened = StackResult.open(actual.output_dir, verbose=False)
    # This group was not precomputed; calibration and raw files are now gone.
    image = reopened.group['50']
    np.testing.assert_allclose(image.data, expected.group['50'].data, rtol=2e-6, atol=1e-5)
    with fits.open(image.path) as hdus:
        assert hdus[0].header['BIASCOR'] == ('bias' in kinds)
        assert hdus[0].header['FLATCOR'] == ('flat' in kinds)
        assert hdus[0].header['BGNSUB'] is False
        assert hdus[0].header['CALFILE'] == 'calibration.fits'


def test_invalid_calibration_pixels_have_no_weight_and_negative_counts_are_kept(tmp_path):
    flat = np.ones((64, 64))
    flat[1, 1], flat[2, 2], flat[3, 3] = 0, -1, np.nan
    bias = np.full((64, 64), 100.)
    bias[4, 4] = np.inf
    options = {'bias': master(tmp_path, 'bias', bias), 'flat': master(tmp_path, 'flat', flat)}
    raw = star(background=95)[None]
    before = raw.copy()
    loaded = _load_calibration(options, (64, 64), fits.Header())
    corrected = loaded.apply(raw)
    assert corrected[0, 0, 0] == pytest.approx(-5)
    assert np.isnan(corrected[0, [1, 2, 3, 4], [1, 2, 3, 4]]).all()
    np.testing.assert_array_equal(raw, before)
    with pytest.warns(UserWarning):
        result = stack(raw, calibration=options, output_dir=tmp_path/'run', verbose=False)
    image = result.all_image
    assert image.weight[1, 1] == 0
    assert np.isnan(image.data[1, 1])
    assert image.data[0, 0] == pytest.approx(-5)
    assert result.calibration['invalid_pixels'] == 4


def test_raw_blank_frame_stays_rejected_after_bias_subtraction(tmp_path):
    bias = master(tmp_path, 'bias', np.full((64, 64), 100.))
    raw = np.stack([sparse_exposure(), star()])
    with pytest.warns(UserWarning):
        result = stack(raw, calibration={'bias': bias}, output_dir=tmp_path/'run', verbose=False)
    assert result.reference_index == 1
    assert result.ranked_indices.tolist() == [1]
    assert 'Nearly blank' in result.diagnostics['reason'][0]
    with pytest.warns(UserWarning), pytest.raises(ValueError, match='Nearly blank'):
        stack(raw, calibration={'bias': bias}, reference_index=0, verbose=False)


def test_valid_raw_frame_is_not_rejected_for_sparse_signal_after_bias_subtraction(tmp_path):
    bias = master(tmp_path, 'bias', np.full((64, 64), 100.))
    raw = (sparse_exposure()+100)[None]
    with pytest.warns(UserWarning):
        result = stack(raw, calibration={'bias': bias}, output_dir=tmp_path/'run', verbose=False)
    assert result.ranked_indices.tolist() == [0]
    assert np.mean(result.all_image.data == 0) > .99


def test_saturation_is_checked_in_raw_counts(tmp_path):
    bias = master(tmp_path, 'bias', np.full((64, 64), 1000.))
    # Both corrected peaks are below 2000, but the second raw peak exceeds it.
    raw = np.stack([star(flux=8000, background=1000), star(flux=20000, background=1000)])
    config = AlignmentConfig(model='core', core=CoreConfig(saturation=2000))
    with pytest.warns(UserWarning):
        result = stack(raw, calibration={'bias': bias}, reference_index=0, config=config,
                       output_dir=tmp_path/'run', verbose=False)
    assert result.ranked_indices.tolist() == [0]
    assert not result.diagnostics['accepted'][1]


@pytest.mark.parametrize('kind,key,science_value,master_value', [
    ('flat', 'FILTER', 'SDSSi', 'SDSSz'), ('flat', 'HBIN', 1, 2),
    ('flat', 'SUBRECT', '192,319,319,192', '0,127,127,0'),
    ('flat', 'OUTPTAMP', 'Electron Multiplying', 'Conventional'),
    ('bias', 'GAIN', 300, 100), ('bias', 'HEAD', 'camera_A', 'camera_B'),
])
def test_header_mismatches_fail_before_outputs(tmp_path, kind, key, science_value, master_value):
    path = master(tmp_path, kind, np.ones((64, 64)), {key: master_value})
    source = master(tmp_path, 'science', star()[None], {key: science_value})
    with pytest.warns(UserWarning), pytest.raises(ValueError, match=f'{kind} calibration .* mismatch'):
        stack(source, calibration={kind: path}, output_dir=tmp_path/'run', verbose=False)
    assert not (tmp_path/'run').exists()


@pytest.mark.parametrize('kind,data,message', [
    ('flat', np.ones((32, 32)), '2-D image'),
    ('bias', np.ones((2, 64, 64)), '2-D image'),
    ('flat', np.zeros((64, 64)), 'no usable'),
    ('flat', -np.ones((64, 64)), 'no usable'),
    ('bias', np.full((64, 64), np.nan), 'no usable'),
])
def test_invalid_masters_are_rejected(tmp_path, kind, data, message):
    path = master(tmp_path, kind, data)
    with pytest.warns(UserWarning), pytest.raises(ValueError, match=message):
        stack(star()[None], calibration={kind: path}, output_dir=tmp_path/'run', verbose=False)
    assert not (tmp_path/'run').exists()


@pytest.mark.parametrize('calibration', [{'dark': 'dark.fits'}, {'bias': None}, 'flat.fits'])
def test_invalid_calibration_options(tmp_path, calibration):
    with pytest.warns(UserWarning), pytest.raises(ValueError, match='calibration'):
        stack(star()[None], calibration=calibration, output_dir=tmp_path/'run', verbose=False)
    assert not (tmp_path/'run').exists()


def test_no_calibration_and_old_metadata_remain_compatible(tmp_path):
    import json
    with pytest.warns(UserWarning):
        result = stack(star()[None], calibration={}, output_dir=tmp_path/'run', verbose=False)
    assert result.calibration == {}
    assert not (result.output_dir/'data'/'calibration.fits').exists()
    metadata_file = result.output_dir/'data'/'processing.json'
    metadata = json.loads(metadata_file.read_text())
    metadata.pop('calibration')
    metadata_file.write_text(json.dumps(metadata))
    reopened = StackResult.open(result.output_dir, verbose=False)
    assert reopened.calibration == {}
    np.testing.assert_array_equal(reopened.all_image.data, result.all_image.data)


@pytest.mark.parametrize('model', ['translation', 'rigid'])
def test_other_alignment_models_also_use_calibrated_pixels(tmp_path, model):
    from test_alignment import render, STARS, DETECTION
    truth = np.stack([render(STARS), render(STARS+[1.3, -.7])])
    y, x = np.indices((128, 128))
    bias = 70+.5*x
    path = master(tmp_path, 'bias', bias)
    config = AlignmentConfig(model=model, detection=DETECTION)
    with pytest.warns(UserWarning):
        baseline = stack(truth, config=config, reference_index=0,
                         output_dir=tmp_path/'baseline', verbose=False)
    with pytest.warns(UserWarning):
        result = stack(truth+bias, calibration={'bias': path}, config=config,
                       reference_index=0, output_dir=tmp_path/'run', verbose=False)
    assert result.diagnostics['accepted'].all()
    np.testing.assert_allclose(result.diagnostics['matrix'], baseline.diagnostics['matrix'], atol=1e-12)
    np.testing.assert_allclose(result.diagnostics['quality'], baseline.diagnostics['quality'], rtol=1e-12)
    np.testing.assert_allclose(result.all_image.data, baseline.all_image.data, rtol=2e-6, atol=1e-5)


def test_scaled_integer_master_snapshot_preserves_physical_values(tmp_path):
    bias = np.full((64, 64), 40000, dtype=np.uint16)
    path = master(tmp_path, 'bias', bias)
    with pytest.warns(UserWarning):
        result = stack(star()[None]+bias, calibration={'bias': path},
                       output_dir=tmp_path/'run', verbose=False)
    with fits.open(result.output_dir/'data'/'calibration.fits', checksum=True) as hdus:
        np.testing.assert_array_equal(hdus['BIAS'].data, bias)
        assert 'BZERO' not in hdus['BIAS'].header
        assert hdus['BIAS'].verify_checksum() == 1


def test_bad_flat_in_core_cannot_silently_bias_photometry(tmp_path):
    flat = np.ones((64, 64))
    flat[32, 32] = 0
    path = master(tmp_path, 'flat', flat)
    with pytest.warns(UserWarning), pytest.raises(ValueError, match='No reliable reference'):
        stack(star()[None], calibration={'flat': path}, output_dir=tmp_path/'run', verbose=False)
    assert not (tmp_path/'run').exists()
