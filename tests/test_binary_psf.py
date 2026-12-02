import threading

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.table import Table

from pastrastack.astrometry import _wcs
from pastrastack.binary_psf import (fit_binary, pair_measurements, reference_stars,
                                    export_measurements, PSFFitError)


def scene(triple=False, noise=.2):
    yy, xx = np.indices((210, 230))
    def profile(x, y):
        # Elliptical core and asymmetric wing; generated analytically, not using
        # the fitter's shift/interpolation code.
        return (np.exp(-((xx-x)**2/5+(yy-y)**2/8))
                + .12*np.exp(-((xx-x-1.3)**2/18+(yy-y+.6)**2/22)))
    xy = np.array([[63.35, 72.62], [69.72, 76.14], [59.43, 82.38]])[:3 if triple else 2]
    amps = np.array([2400., 800., 480.])[:len(xy)]
    ref = np.array([156.23, 149.65])
    image = 80.+4000*profile(*ref)
    for (x, y), amp in zip(xy, amps): image += amp*profile(x, y)
    image += np.random.default_rng(42).normal(0, noise, image.shape)
    return image, xy, amps, ref


@pytest.mark.parametrize('triple', [False, True])
@pytest.mark.parametrize('smoothing', [0., 10.])
def test_recovers_positions_flux_and_live_residual(triple, smoothing):
    image, xy, amps, ref = scene(triple)
    events = []
    result = fit_binary(image, xy+[.45, -.35], ref, radius=16, highpass_fwhm=smoothing,
                        progress=events.append)
    np.testing.assert_allclose(result.positions, xy, atol=.008)
    np.testing.assert_allclose(result.amplitudes/result.amplitudes[0], amps/amps[0], atol=.002)
    assert len(events) >= 2 and events[-1]['rms'] < events[0]['rms']*.01
    np.testing.assert_allclose(result.data-result.model, result.residual)
    assert np.isfinite(result.covariance).all()
    assert result.warnings and result.rms < .5


@pytest.mark.parametrize('parity', [-1, 1])
def test_sky_angle_parity_and_formal_error_propagation(parity):
    image, xy, amps, ref = scene()
    result = fit_binary(image, xy+.2, ref, radius=16)
    wcs = _wcs(np.array([.03, .04, 0, 0]), np.array([100, 100]), parity,
               SkyCoord(359.999*u.deg, 70*u.deg))
    sky = wcs.pixel_to_world(xy[:, 0], xy[:, 1])
    row = pair_measurements(result, wcs)[0]
    assert row['separation_arcsec'] == pytest.approx(sky[0].separation(sky[1]).arcsec, abs=.0005)
    assert row['position_angle_deg'] == pytest.approx(sky[0].position_angle(sky[1]).deg, abs=.02)
    assert row['brightness_ratio'] == pytest.approx(1/3, abs=.002)
    with_cal = pair_measurements(result, wcs, scale_std=.001, north_std=.1, calibration_scale=.05)[0]
    assert with_cal['separation_std_arcsec'] > row['separation_std_arcsec']
    assert with_cal['position_angle_std_deg'] >= .1
    assert row['pixel_origin'] == 0


def test_reference_csv_and_two_file_export_no_overwrite(tmp_path):
    image, xy, _, ref = scene(True)
    result = fit_binary(image, xy+.1, ref, radius=16)
    matches = Table(dict(image_index=[1], source_id=[6000000000000000001], gaia_ra=[20.],
                         gaia_dec=[30.], residual_arcsec=[.03]))
    refs = reference_stars([dict(x=12.3, y=54.6, sigma_px=.1)], source='test.fits', matches=matches)
    wcs = _wcs(np.array([.05, 0, 0, 0]), np.array([100, 100]), -1, SkyCoord(20*u.deg, 30*u.deg))
    folder = export_measurements(tmp_path/'measurement', result, wcs, refs, source='test.fits')
    assert sorted(p.name for p in folder.iterdir()) == ['binary_measurements.csv', 'reference_stars.csv']
    assert '6000000000000000001' in (folder/'reference_stars.csv').read_text()
    table = Table.read(folder/'binary_measurements.csv', format='ascii.csv')
    assert len(table) == 3
    assert list(table['component_1']) == ['A', 'A', 'B']
    assert list(table['component_2']) == ['B', 'C', 'C']
    with pytest.raises(FileExistsError): export_measurements(folder, result, wcs, refs)
    with pytest.raises(PSFFitError, match='Calibrate'):
        export_measurements(tmp_path/'uncalibrated', result, None, refs)
    assert not (tmp_path/'uncalibrated').exists()


def test_guards_cancellation_and_no_false_success():
    image, xy, _, ref = scene()
    cancel = threading.Event(); cancel.set()
    with pytest.raises(PSFFitError, match='cancelled'):
        fit_binary(image, xy, ref, radius=16, cancel=cancel)
    with pytest.raises(PSFFitError, match='converge'):
        fit_binary(image, xy+.9, ref, radius=16, max_nfev=1)
    with pytest.raises(PSFFitError, match='bound'):
        fit_binary(image, xy+2, ref, radius=16, search_radius=.1)
    with pytest.raises(PSFFitError, match='isolated'):
        fit_binary(image, xy, xy[0], radius=16)
    with pytest.raises(PSFFitError, match='edge'):
        fit_binary(image, xy, (2, 2), radius=16)
    image[73, 65] = np.nan
    with pytest.raises(PSFFitError, match='nonfinite'):
        fit_binary(image, xy, ref, radius=16)


def test_external_template_and_zero_background():
    image, xy, _, ref = scene(noise=0)
    template = image.copy()
    image[130:170, 140:180] = 80
    result = fit_binary(image, xy+.2, ref, psf_image=template, radius=16)
    np.testing.assert_allclose(result.positions, xy, atol=.003)
