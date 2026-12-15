from types import SimpleNamespace
import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from pastrastack import scale_calibration as sc
from pastrastack.binary_psf import pair_measurements, marker_position
from pastrastack.measurement_batch import calibration_for


def header():
    return fits.Header(dict(TELESCOP='Scope', INSTRUME='Camera', DETECTOR='CCD', FILTER='I',
                            OUTSCALE=.5, XBINNING=2, YBINNING=2,
                            **{'DATE-OBS': '2026-12-08T23:00:00'}))


def profile():
    matches = Table(dict(image_index=[1, 2, 3], source_id=[6000000000000000001, 2, 3],
                         gaia_ra=[20., 20.01, 20.02], gaia_dec=[30., 30.01, 30.02],
                         residual_arcsec=[.01, .01, .02]))
    solution = SimpleNamespace(matches=matches, scale_arcsec=.1, scale_std=.001)
    points = [dict(x=x, y=y, sigma_px=.02) for x, y in [(5, 6), (50, 30), (80, 90)]]
    return sc.create_profile(solution, header(), 'cluster.fits', points)


def test_scale_transfer_accounts_for_binning_and_drizzle(tmp_path):
    p = profile()
    target = header()
    target['XBINNING'] = target['YBINNING'] = 1
    target['OUTSCALE'] = .25
    target['DATE-OBS'] = '2026-12-09T03:00:00'
    assert sc.compatibility(p, target) == []
    errors = sc.apply_profile(p, target)
    assert errors['calibration_scale'] == pytest.approx(.025)
    assert errors['scale_std'] == pytest.approx(.00025)
    path = tmp_path/'night.pastracal.json'
    sc.save_profile(p, path)
    assert sc.load_profile(path)['reference_stars'][0]['gaia_source_id'] == '6000000000000000001'
    assert sc.discover(tmp_path, target) == [path]
    with pytest.raises(FileExistsError): sc.save_profile(p, path)
    target['DATE-OBS'] = '2026-12-10'
    assert sc.compatibility(p, target)
    assert not sc.discover(tmp_path, target)
    target['YBINNING'] = 2
    with pytest.raises(ValueError, match='equal'): sc.apply_profile(p, target)


def test_saved_scale_preserves_pixels_without_inventing_pointing(tmp_path):
    image = np.arange(100).reshape(10, 10)
    source, dest = tmp_path/'target.fits', tmp_path/'scaled.fits'
    fits.writeto(source, image, header())
    sc.save_scaled_fits(source, profile(), header(), dest)
    with fits.open(dest) as hdus:
        np.testing.assert_array_equal(hdus[0].data, image)
        assert not WCS(hdus[0].header).has_celestial
        assert hdus[0].header['ASTMODE'] == 'SCALE'
        assert len(hdus['SCALECAL'].data) == 3
    wcs, refs, errors = calibration_for(dest, fits.getheader(dest))
    assert errors['scale_only'] and len(refs) == 3
    assert refs[0]['source_file'].endswith('cluster.fits')
    assert not wcs.has_celestial
    # 3-4-5 pixel separation with correlated-independent one-pixel errors.
    result = SimpleNamespace(positions=np.array([[10., 20.], [13., 24.]]),
        amplitudes=np.array([10., 20.]), covariance=np.diag([4., 1., 1., 9., 1., 1.]),
        rms=1., highpass_fwhm=0., radius=10, method='wide_aperture', metadata={})
    row = pair_measurements(result, wcs, **errors)[0]
    assert row['separation_arcsec'] == pytest.approx(.5)
    assert row['separation_std_arcsec'] == pytest.approx(np.sqrt(2*.1**2+(5*.001)**2))
    assert np.isnan(row['position_angle_deg'])
    assert row['brightness_ratio'] == 2
    assert row['calibration_mode'] == 'cluster_scale_only'


def test_marker_does_not_jump_to_bright_primary_and_manual_is_exact():
    y, x = np.indices((80, 80))
    image = 20 + 10000*np.exp(-((x-40)**2+(y-40)**2)/5) + 60*np.exp(-((x-44)**2+(y-40)**2)/5)
    click = (44.2, 40.1)
    measured = marker_position(image, click, neighbours=[(40., 40.)])
    assert np.linalg.norm(np.array(measured)-click) <= 1.1
    assert measured[0] > 43
    assert marker_position(image, click, automatic=False) == click
    isolated = 20+1000*np.exp(-((x-40.3)**2+(y-40.1)**2)/5)
    np.testing.assert_allclose(marker_position(isolated, (40.7, 40.5)), [40.3, 40.1], atol=.02)


def test_relaxed_cluster_warning_survives_transfer(tmp_path):
    p = profile()
    p['relaxed_matches'] = 2
    source = tmp_path / 'target.fits'
    fits.writeto(source, np.zeros((10, 10)))
    loaded = sc.load_profile(sc.save_profile(p, tmp_path / 'cluster.json'))
    assert 'RUWE' in sc.compatibility(loaded, header())[0]
    output = sc.save_scaled_fits(source, loaded, header(), tmp_path / 'scaled.fits')
    assert 'RUWE' in str(fits.getheader(output)['HISTORY'])
