"""Automatic discovery and master building from controlled detector signals."""

from pathlib import Path
import json
import numpy as np
import pytest
from astropy.io import fits

from pastrastack import StackResult, stack
from pastrastack.auto_calibration import _automatic_calibration
from test_pipeline import star


@pytest.mark.parametrize('wheel,band', [(4, 'Ks'), (5, 'NB_2.12'), (6, 'H')])
def test_naco_filter_wheels_are_used_without_guessing_from_object_name(wheel, band):
    from pastrastack.auto_calibration import _effective_header
    from pastrastack.scale_calibration import context
    header = fits.Header({'INSTRUME': 'NAOS+CONICA', 'OBJECT': 'V372_Pup_AB_Ks',
        'HIERARCH ESO INS OPTI3 NAME': 'ND_Short', 'HIERARCH ESO INS OPTI3 TYPE': 'FILTER',
        'HIERARCH ESO INS OPTI4 NAME': 'empty', 'HIERARCH ESO INS OPTI5 NAME': 'empty',
        'HIERARCH ESO INS OPTI6 NAME': 'closed', f'HIERARCH ESO INS OPTI{wheel} TYPE': 'FILTER'})
    header[f'ESO INS OPTI{wheel} NAME'] = band
    result = _effective_header(header, Path('GJ2060_AB_01.fits'))
    assert result['FILTER'] == band and 'FILTER' not in header
    assert context(header)['filter'] == band
    header['FILTER'] = 'explicit'
    assert _effective_header(header, Path('image.fits'))['FILTER'] == 'explicit'


def test_naco_missing_and_conflicting_wheels_do_not_invent_a_band():
    from pastrastack.auto_calibration import _effective_header
    header = fits.Header({'INSTRUME': 'NAOS+CONICA', 'HIERARCH ESO INS OPTI3 NAME': 'Full',
                          'HIERARCH ESO INS OPTI4 NAME': 'empty', 'HIERARCH ESO INS OPTI6 NAME': 'closed'})
    assert 'FILTER' not in _effective_header(header, Path('image.fits'))
    header['ESO INS OPTI4 NAME'], header['ESO INS OPTI6 NAME'] = 'Ks', 'H'
    with pytest.raises(ValueError, match='Ambiguous NACO'):
        _effective_header(header, Path('image.fits'))
    header['INSTRUME'] = 'different instrument'
    assert 'FILTER' not in _effective_header(header, Path('image.fits'))


def test_saved_naco_sidecar_rejects_a_different_psf_band(tmp_path):
    from pastrastack.measurement_batch import psf_filter, check_psf_filters
    from pastrastack.binary_psf import PSFFitError
    directory = tmp_path/'data'; directory.mkdir()
    path = directory/'stack_0_5.fits'
    fits.writeto(path, np.ones((10, 10)))
    (directory/'processing.json').write_text('{}')
    fits.Header({'INSTRUME': 'NAOS+CONICA', 'HIERARCH ESO INS OPTI6 NAME': 'H',
                 'HIERARCH ESO INS OPTI6 TYPE': 'FILTER', 'OBJECT': 'V372_Pup_AB_Ks'}).totextfile(directory/'observation_header.txt')
    assert psf_filter(path, fits.getheader(path)) == 'H'
    with pytest.raises(PSFFitError, match='H.*Ks'):
        check_psf_filters(psf_filter(path, fits.getheader(path)), 'Ks')


def write(path, data, **header):
    fits.writeto(path, np.asarray(data), fits.Header(header))
    return path


def observing_night(tmp_path):
    folder = tmp_path/'night'
    folder.mkdir()
    y, x = np.indices((64, 64))
    response = 1+(x-31.5)/128
    bias = np.full((64, 64), 1000.)
    truth = np.stack([star(30+i*.7, 33-i*.4, sigma=1.2+i*.15, background=25) for i in range(4)])
    source = write(folder/'target_SDSSi.fits', truth*response+bias, GAIN=300, HBIN=1)
    science_bias = np.repeat(bias[None], 6, axis=0)
    science_bias[0, 5, 5] += 1e6
    write(folder/'Science_Bias.fits', science_bias, GAIN=300, HBIN=1, IMAGETYP='BIAS')
    flat_bias = np.full((6, 64, 64), 50.)
    write(folder/'Sky_SDSSi_Flat_Bias.fits', flat_bias, GAIN=1, HBIN=1, IMAGETYP='BIAS')
    levels = np.array([512, 1024, 2048, 4096, 512, 1024])
    flats = levels[:, None, None]*response+50
    flats[0, 6, 6] += 1e6
    write(folder/'Sky_SDSSi_Flat.fits', flats, GAIN=1, HBIN=1, IMAGETYP='FLAT')
    return folder, source, truth, response, bias


def automatic(folder, source):
    with fits.open(source) as hdus:
        shape, header = hdus[0].shape[-2:], hdus[0].header.copy()
    return _automatic_calibration(folder, source, shape, header, lambda *args: None)


@pytest.mark.parametrize('method', ['mean', ('drizzle', .8, .5)])
def test_folder_builds_correct_masters_before_science_processing(tmp_path, method):
    if isinstance(method, tuple):
        pytest.importorskip('drizzle')
    folder, source, truth, response, bias = observing_night(tmp_path)
    with pytest.warns(UserWarning):
        expected = stack(truth, output_dir=tmp_path/'expected', method=method, verbose=False)
    with pytest.warns(UserWarning):
        actual = stack(source, output_dir=folder/'result', calibration=folder, method=method, verbose=False, storage='cached')
    np.testing.assert_array_equal(actual.ranked_indices, expected.ranked_indices)
    np.testing.assert_allclose(actual.diagnostics['matrix'], expected.diagnostics['matrix'], atol=1e-12)
    np.testing.assert_allclose(actual.diagnostics['quality'], expected.diagnostics['quality'], rtol=1e-12)
    np.testing.assert_allclose(actual.all_image.data, expected.all_image.data, rtol=2e-6, atol=1e-5)
    with fits.open(actual.output_dir/'data'/'calibration.fits') as hdus:
        np.testing.assert_allclose(hdus['BIAS'].data, bias)
        np.testing.assert_allclose(hdus['FLAT'].data, response)
    assert len(list((folder/'PastraStack_masters').glob('*.fits'))) == 3
    provenance = actual.calibration['automatic']
    assert provenance['flat']['bias_sha256']
    assert 'Flat_Bias' in provenance['flat_bias']['inputs'][0]['path']
    assert 'Science_Bias' in provenance['bias']['inputs'][0]['path']
    for path in folder.glob('*.fits'):
        path.unlink()
    reopened = StackResult.open(actual.output_dir, verbose=False)
    np.testing.assert_allclose(reopened.group['50'].data, expected.group['50'].data, rtol=2e-6, atol=1e-5)
    assert reopened.calibration['automatic'] == provenance


def test_reuses_masters_and_invalidates_them_when_calibration_data_change(tmp_path, monkeypatch):
    import pastrastack.auto_calibration as module
    folder, source, *_ = observing_night(tmp_path)
    first = automatic(folder, source)
    paths = list((folder/'PastraStack_masters').glob('*.fits'))
    times = {p: p.stat().st_mtime_ns for p in paths}
    def forbidden(*args, **kwargs):
        pytest.fail('Cached masters must not be recomputed')
    with monkeypatch.context() as context:
        context.setattr(module, 'sigma_clip', forbidden)
        second = automatic(folder, source)
    np.testing.assert_array_equal(first.flat, second.flat)
    assert times == {p: p.stat().st_mtime_ns for p in paths}
    with fits.open(folder/'Science_Bias.fits', mode='update', memmap=False) as hdus:
        hdus[0].data += 1
    third = automatic(folder, source)
    np.testing.assert_allclose(third.bias, first.bias+1)
    assert third.metadata['bias']['path'] != first.metadata['bias']['path']


def test_tiled_master_combination_matches_full_image(tmp_path, monkeypatch):
    import pastrastack.auto_calibration as module
    folder, source, _, response, bias = observing_night(tmp_path)
    monkeypatch.setattr(module, '_TILE_BYTES', 16384)
    result = automatic(folder, source)
    np.testing.assert_allclose(result.flat, response)
    np.testing.assert_allclose(result.bias, bias)


def test_multiple_filters_do_not_mix_flat_exposures(tmp_path):
    folder, source, _, response, _ = observing_night(tmp_path)
    write(folder/'Sky_SDSSz_Flat.fits', np.full((6, 64, 64), 1000.), GAIN=1, HBIN=1)
    result = automatic(folder, source)
    np.testing.assert_allclose(result.flat, response)
    assert len(result.metadata['automatic']['flat']['inputs']) == 1


@pytest.mark.parametrize('biascor', [False, 'False'])
def test_raw_flats_need_their_own_compatible_bias(tmp_path, biascor):
    folder, source, *_ = observing_night(tmp_path)
    (folder/'Sky_SDSSi_Flat_Bias.fits').unlink()
    with fits.open(folder/'Sky_SDSSi_Flat.fits', mode='update') as hdus:
        hdus[0].header['BIASCOR'] = biascor
    with pytest.raises(ValueError, match='flat-bias'):
        automatic(folder, source)
    assert not (folder/'PastraStack_masters').exists()


def test_ambiguous_dates_or_unidentified_settings_are_not_guessed(tmp_path):
    folder, source, *_ = observing_night(tmp_path)
    with fits.open(folder/'Science_Bias.fits', mode='update') as hdus:
        hdus[0].header['DATE-OBS'] = '2026-11-01T20:00:00'
    write(folder/'Another_Bias.fits', np.full((6, 64, 64), 1000.),
          GAIN=300, HBIN=1, **{'DATE-OBS': '2026-11-02T20:00:00'})
    with pytest.raises(ValueError, match='Ambiguous bias'):
        automatic(folder, source)
    assert not (folder/'PastraStack_masters').exists()


def test_no_calibrations_found_returns_no_calibration_and_reports_it(tmp_path):
    source = write(tmp_path/'target.fits', star()[None])
    messages = []
    result = _automatic_calibration(tmp_path, source, (64,64), fits.Header(),
                                    lambda stage, *_: messages.append(stage))
    assert result is None
    assert any('continuing without calibration' in message for message in messages)
    assert not (tmp_path/'PastraStack_masters').exists()


def test_optional_calibration_uses_valid_bias_ignoring_unrelated_dark(tmp_path):
    source = write(tmp_path/'target.fits', star()[None])
    write(tmp_path/'MASTERBIAS.fits', np.full((64,64), 10.))
    write(tmp_path/'MASTERDARK.fits', np.full((16,16), 20.))
    masters = _automatic_calibration(tmp_path, source, (64,64), fits.Header(), lambda *a: None, optional=True)
    np.testing.assert_array_equal(masters.bias, np.full((64,64), 10.))
    assert masters.dark is None


def test_unknown_flat_filter_requires_identification(tmp_path):
    source = write(tmp_path/'target.fits', star()[None])
    write(tmp_path/'MASTERFLAT_i.fits', np.ones((64, 64)), FILTER='SDSSi')
    with pytest.raises(ValueError, match='FILTER'):
        automatic(tmp_path, source)


def test_existing_masters_are_used_without_rebuilding(tmp_path):
    source = write(tmp_path/'target.fits', star()[None], FILTER='SDSSi')
    write(tmp_path/'MASTERBIAS.fits', np.full((64, 64), 100.))
    write(tmp_path/'MASTERFLAT.fits', np.ones((64, 64)), FILTER='SDSSi')
    result = automatic(tmp_path, source)
    np.testing.assert_array_equal(result.bias, np.full((64, 64), 100.))
    assert result.metadata['automatic']['bias']['supplied_master']
    assert not (tmp_path/'PastraStack_masters').exists()


def test_headers_can_classify_individually_named_calibration_images(tmp_path):
    source = write(tmp_path/'target.fits', star()[None])
    for i in range(5):
        write(tmp_path/f'camera_{i}.fits', np.full((64, 64), 100.), OBSTYPE='BIAS')
    result = automatic(tmp_path, source)
    np.testing.assert_array_equal(result.bias, np.full((64, 64), 100.))


def test_conflicting_header_and_filename_are_rejected(tmp_path):
    source = write(tmp_path/'target_SDSSi.fits', star()[None])
    write(tmp_path/'Sky_SDSSi_Flat.fits', np.ones((6, 64, 64)), IMAGETYP='SCIENCE')
    with pytest.raises(ValueError, match='disagree'):
        automatic(tmp_path, source)


def test_science_output_snapshots_are_not_rediscovered(tmp_path):
    folder, source, *_ = observing_night(tmp_path)
    output = folder/'previous'/'data'
    output.mkdir(parents=True)
    (output/'processing.json').write_text(json.dumps({'format_version': 3}))
    write(output/'master_bias.fits', np.zeros((64, 64)))
    automatic(folder, source)  # The unrelated output must not introduce ambiguity.


def test_too_few_calibration_exposures_are_rejected(tmp_path):
    source = write(tmp_path/'target.fits', star()[None])
    write(tmp_path/'Bias.fits', np.full((2, 64, 64), 100.))
    with pytest.raises(ValueError, match='At least three'):
        automatic(tmp_path, source)


def test_mismatched_temperature_and_count_units_are_rejected(tmp_path):
    source = write(tmp_path/'target.fits', star()[None], TEMP=-70, BUNIT='ADU')
    bias = write(tmp_path/'Bias.fits', np.full((6, 64, 64), 100.), TEMP=-60, BUNIT='ADU')
    with pytest.raises(ValueError, match='No compatible science bias'):
        automatic(tmp_path, source)
    with fits.open(bias, mode='update') as hdus:
        hdus[0].header['TEMP'] = -70
        hdus[0].header['BUNIT'] = 'electrons'
    with pytest.raises(ValueError, match='No compatible science bias'):
        automatic(tmp_path, source)


def test_noisy_flats_with_changing_illumination_recover_detector_response(tmp_path):
    rng = np.random.default_rng(5)
    y, x = np.indices((64, 64))
    response = 1+.2*np.sin(x*.17)*np.cos(y*.12)
    response /= np.median(response)
    source = write(tmp_path/'target_SDSSi.fits', star()[None], GAIN=300)
    write(tmp_path/'Science_Bias.fits', 100+rng.normal(0,.5,(50,64,64)), GAIN=300)
    write(tmp_path/'SDSSi_Flat_Bias.fits', 50+rng.normal(0,.5,(50,64,64)), GAIN=1)
    levels = np.linspace(1000,3000,50)
    flats = 50+levels[:,None,None]*response+rng.normal(0,2,(50,64,64))
    flats[10,4,4] = 1e7
    write(tmp_path/'SDSSi_Flat.fits', flats, GAIN=1)
    result = automatic(tmp_path, source)
    assert not result.invalid.any()
    assert np.sqrt(np.mean((result.flat-response)**2)) < .0005
    assert np.sqrt(np.mean((result.bias-100)**2)) < .1
