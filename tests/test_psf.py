"""Numerical PSF checks and automatic/fallback pipeline provenance."""
import json

import numpy as np
import pytest
from astropy.io import fits
from scipy.integrate import dblquad
from scipy.ndimage import gaussian_filter
from scipy.special import j1

from pastrastack import StackResult, stack
from pastrastack.auto_calibration import _discover
from pastrastack.observation import _observation_header
from pastrastack.psf import _annular_psf, _automatic_psf
from test_pipeline import star


PROFILE = dict(diameter_m=2., obscuration=.25, pixel_scale_arcsec=.02, wavelength_nm=800.)
HEADER = fits.Header({'DIAM_M': 2., 'OBSCFRAC': .25, 'PIXSCALE': .02, 'WAVE_NM': 800.})


def test_pixel_integral_matches_independent_quadrature():
    for obstruction in (0., .25, .6):
        image, _ = _annular_psf(dict(PROFILE, obscuration=obstruction), 20)
        scale = .02*np.pi/(180*3600)
        diameter, wavelength = 2., 800e-9
        def intensity(y, x):
            r = np.pi*diameter*np.hypot(x, y)/wavelength
            amp = 1. if r == 0 else 2*(j1(r)-obstruction*j1(obstruction*r))/((1-obstruction**2)*r)
            return amp**2*np.pi*diameter**2*(1-obstruction**2)/(4*wavelength**2)
        expected = dblquad(intensity, -scale/2, scale/2, -scale/2, scale/2)[0]
        assert image[22, 22] == pytest.approx(expected, rel=.002)
        np.testing.assert_allclose(image, image[::-1], atol=1e-15)
        np.testing.assert_allclose(image, image.T, atol=1e-15)
        assert .85 < image.sum() < 1.


def test_clear_pupil_encircled_energy_and_scale_invariance():
    parameters = dict(PROFILE, obscuration=0., pixel_scale_arcsec=.005)
    image, _ = _annular_psf(parameters, 60)
    radius = 1.21966989*800e-9/2/(.005*np.pi/(180*3600))
    y, x = np.indices(image.shape)-image.shape[0]//2
    assert image[x*x+y*y <= radius**2].sum() == pytest.approx(.8378, abs=.002)
    other, _ = _annular_psf(dict(parameters, diameter_m=4., wavelength_nm=1600.), 60)
    np.testing.assert_allclose(image, other, rtol=1e-12, atol=1e-15)


def test_broadband_is_photon_weighted_not_peak_normalized():
    p = {k: v for k, v in PROFILE.items() if k != 'wavelength_nm'}
    image, metadata = _annular_psf(dict(p, wavelengths_nm=[600., 900.], photon_weights=[1., 3.]), 20)
    blue, _ = _annular_psf(dict(p, wavelength_nm=600.), 20)
    red, _ = _annular_psf(dict(p, wavelength_nm=900.), 20)
    np.testing.assert_allclose(image, .25*blue+.75*red, rtol=1e-12)
    assert metadata['photon_weights'] == [.25, .75]


@pytest.mark.parametrize('change', [
    {'diameter_m': None}, {'obscuration': None}, {'pixel_scale_arcsec': None},
    {'wavelength_nm': None}, {'obscuration': 1}, {'diameter_m': -1},
    {'pixel_scale_arcsec': float('nan')}, {'wavelength_nm': 0},
    {'unexpected': 1}, {'pixel_scale_arcsec': 1e9},
])
def test_missing_or_invalid_model_falls_back(change):
    image, info = _automatic_psf(None, fits.Header(), dict(PROFILE, **change), 20, {'issues': []})
    assert image is None
    assert info['status'] == 'fallback' and info['reason']


def test_generated_strehl_pipeline_and_reopen_without_inputs(tmp_path):
    ideal, _ = _annular_psf(PROFILE, 20)
    padded = np.pad(ideal, 18)
    cube = np.stack([padded, gaussian_filter(padded, 2.)])*100000+100
    science = tmp_path/'science'
    science.mkdir()
    source = science/'target.fits'
    fits.writeto(source, cube)
    profile_path = tmp_path/'instrument.json'
    profile_path.write_text(json.dumps(PROFILE))
    result = stack(source, output_dir=tmp_path/'run', verbose=False, reference_index=0, storage='cached')
    assert result.quality_method == 'strehl_estimate'
    assert result.diagnostics['quality'][0] == pytest.approx(1., abs=.003)
    assert result.diagnostics['quality'][1] < .6
    assert result.psf_info['status'] == 'generated'
    assert result.psf_info['profile']['path'] == str(profile_path)
    with fits.open(result.output_dir/'data'/'ideal_psf.fits') as hdus:
        np.testing.assert_allclose(hdus[0].data, ideal)
        assert hdus[0].header['OBSCFRAC'] == .25
        assert hdus['SPECTRUM'].data['wavelength'].tolist() == [800.]
    source.unlink()
    profile_path.unlink()
    reopened = StackResult.open(result.output_dir, verbose=False)
    assert reopened.psf_info == result.psf_info
    image = reopened.group['50']
    assert fits.getheader(image.path)['PSFSRC'] == 'generated'


def test_metadata_only_and_drizzle_do_not_change_ranking(tmp_path):
    pytest.importorskip('drizzle')
    cube = np.stack([star(sigma=1.5), star(sigma=2.5)])
    source = tmp_path/'target.fits'
    fits.writeto(source, cube, HEADER)
    mean = stack(source, output_dir=tmp_path/'mean', verbose=False)
    drizzle = stack(source, output_dir=tmp_path/'drizzle', method=('drizzle', .8, .5), verbose=False)
    with pytest.warns(UserWarning, match='not Strehl'):
        fallback = stack(cube, output_dir=tmp_path/'fallback', verbose=False)
    np.testing.assert_array_equal(mean.ranked_indices, fallback.ranked_indices)
    np.testing.assert_array_equal(mean.diagnostics['quality'], drizzle.diagnostics['quality'])
    np.testing.assert_allclose(mean.diagnostics['quality'],
                               fallback.diagnostics['quality']/mean._metadata['ideal_peak_fraction'])
    assert fallback.psf_info['status'] == 'fallback'
    assert not (fallback.output_dir/'data'/'ideal_psf.fits').exists()


def test_explicit_psf_overrides_bad_profile(tmp_path):
    result = stack(np.stack([star()]), output_dir=tmp_path/'run', verbose=False,
                   ideal_psf=star(background=0), instrument={'diameter_m': -1})
    assert result.psf_info['status'] == 'supplied'
    assert result.diagnostics['quality'][0] == pytest.approx(1.)


def test_invalid_spectrum_fallback_still_saves_fits(tmp_path):
    profile = {k: v for k, v in PROFILE.items() if k != 'wavelength_nm'}
    profile.update(wavelengths_nm=[600., 800.], photon_weights=[1.])
    with pytest.warns(UserWarning, match='not Strehl'):
        result = stack(np.stack([star()]), output_dir=tmp_path/'run', verbose=False, instrument=profile)
    assert result.psf_info['status'] == 'fallback'
    assert result.lucky_image.path.is_file()
    assert StackResult.open(result.output_dir).psf_info == result.psf_info


def test_external_headers_exact_match_and_preserve_raw(tmp_path):
    science, headers = tmp_path/'science', tmp_path/'headers'
    science.mkdir()
    headers.mkdir()
    source = science/'target.fits'
    fits.writeto(source, np.stack([star()]))
    companion = headers/'TELHDR_target.fits'
    fits.writeto(companion, np.zeros((2, 2)), HEADER)
    fits.PrimaryHDU(header=fits.Header({'DIAM_M': 999.})).writeto(headers/'TELHDR_other.fits')
    result = stack(source, output_dir=tmp_path/'run', verbose=False)
    assert result.psf_info['status'] == 'generated'
    assert len(result.header_info['files']) == 1
    data = result.output_dir/'data'
    raw = fits.Header.fromtextfile(data/'source_header.txt')
    merged = fits.Header.fromtextfile(data/'observation_header.txt')
    assert 'DIAM_M' not in raw and merged['DIAM_M'] == 2.
    assert merged['NAXIS'] == 3 and merged['NAXIS1'] == 64
    assert 'DIAM_M' not in fits.getheader(source)
    companion.unlink()
    assert StackResult.open(result.output_dir).psf_info == result.psf_info


def test_conflicting_or_duplicate_companions_fall_back(tmp_path):
    source = tmp_path/'target.fits'
    fits.writeto(source, np.stack([star()]), fits.Header({'DIAM_M': 3.}))
    fits.PrimaryHDU(header=HEADER).writeto(tmp_path/'TELHDR_target.fits')
    header, info = _observation_header(source, fits.getheader(source))
    assert header['DIAM_M'] == 3. and info['issues']
    model, psf_info = _automatic_psf(source, header, None, 20, info)
    assert model is None and 'Conflicting DIAM_M' in psf_info['reason']
    (tmp_path/'headers').mkdir()
    fits.PrimaryHDU(header=fits.Header({'DIAM_M': 4.})).writeto(tmp_path/'headers'/'TELHDR_target.fits')
    _, info = _observation_header(source, fits.getheader(source))
    assert 'Ambiguous' in info['issues'][0]


def test_filter_profile_filename_and_wcs():
    header = fits.Header({'CTYPE1': 'RA---TAN', 'CTYPE2': 'DEC--TAN',
                          'CDELT1': -.02/3600, 'CDELT2': .02/3600})
    profile = {'diameter_m': 2., 'obscuration': .25, 'filters': {'SDSSi': {'wavelength_nm': 800.}}}
    image, info = _automatic_psf('target_SDSSi.fits', header, profile, 20, {'issues': []})
    assert image is not None and info['filter'] == 'SDSSi'
    assert info['parameters']['pixel_scale_arcsec'] == pytest.approx([.02, .02])
    image, info = _automatic_psf('target_SDSSz.fits', header, profile, 20, {'issues': []})
    assert image is None and 'No unique wavelength' in info['reason']


def test_calibration_discovery_ignores_header_only_bias_companions(tmp_path):
    fits.PrimaryHDU(header=fits.Header({'IMAGETYP': 'BIAS'})).writeto(tmp_path/'TELHDR_Science_Bias.fits')
    assert _discover(tmp_path, None) == []
