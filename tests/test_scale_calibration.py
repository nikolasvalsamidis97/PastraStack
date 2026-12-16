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


@pytest.mark.parametrize('half', [True, False, None])
def test_legacy_cluster_sampling_confirmed_once(monkeypatch, tmp_path, half):
    from pastrastack.gui_scale_calibration import ClusterCalibration
    controller = SimpleNamespace(owner=SimpleNamespace(root=None))
    original = profile()
    original['source'] = 'TDRIZZLE_0100_Trapezium.fits'
    original['context'].update(output_scale_known=False, binning_known=False)
    answers = iter([half])
    monkeypatch.setattr('pastrastack.gui_scale_calibration.messagebox.askyesnocancel',
                        lambda *args, **kwargs: next(answers))
    confirmed = ClusterCalibration.confirm_sampling(controller, original)
    assert original['detector_scale'] == .1
    if half is None:
        assert confirmed is None
        return
    path = tmp_path/'cluster.pastracal.json'
    sc.save_profile(confirmed, path)
    loaded = ClusterCalibration.confirm_sampling(controller, sc.load_profile(path))
    target = fits.Header(dict(OUTSCALE=1., HBIN=1, VBIN=1))
    errors = sc.apply_profile(loaded, target)
    assert errors['calibration_scale'] == pytest.approx(.2 if half else .1)
    assert errors['scale_std'] == pytest.approx(.002 if half else .001)
    assert errors['scale_only']
    target['OUTSCALE'] = .5
    assert sc.apply_profile(loaded, target)['calibration_scale'] == pytest.approx(.1 if half else .05)
    assert any('manually' in issue for issue in sc.compatibility(loaded, target))


def test_pair_guidance_after_scale_transfer():
    from pastrastack.gui_astrometry import AstrometryWorkspace
    w = object.__new__(AstrometryWorkspace)
    w.current_path = 'test'
    w.header = fits.Header()
    w.cluster = SimpleNamespace(applied={})
    w.points = [dict(x=0, y=0), dict(x=35.46, y=0)]
    assert 'Cluster pixel scale' in w._pair_guidance()
    w.cluster.applied['test'] = (None, dict(calibration_scale=.030433588))
    message = w._pair_guidance()
    assert '35.46 px' in message and '1.079″' in message
    assert 'provisional' in message and 'mirror parity' in message
    w.cluster.applied.clear()
    w.header.update(ASTMODE='SCALE', ASTSCALE=.030433588)
    assert w._pair_guidance() == message
    w.header['ASTSCALE'] = 'invalid'
    assert w._cluster_scale() is None


def test_cluster_dialog_starts_in_observation_not_generated_data(tmp_path):
    import json
    from pastrastack.gui_preferences import observation_directory
    observation=tmp_path/'observations'; observation.mkdir()
    data=observation/'PastraStack_results'/'target_hash'/'data'; data.mkdir(parents=True)
    stack=data/'stack_auto.fits'; stack.touch()
    source=observation/'target.fits'; source.touch()
    metadata=data/'processing.json'
    metadata.write_text(json.dumps({'source':str(source)}))
    assert observation_directory(stack,tmp_path) == str(observation)
    metadata.write_text(json.dumps({'source':'/missing/moved/target.fits'}))
    assert observation_directory(stack,tmp_path) == str(observation)
    metadata.write_text('{bad json')
    assert observation_directory(stack,tmp_path) == str(observation)
    assert observation_directory(observation/'cluster.fits',tmp_path) == str(observation)
    assert observation_directory(None,tmp_path) == str(tmp_path)


def test_cluster_dialog_uses_remembered_target_when_another_cluster_is_open(tmp_path):
    from unittest.mock import patch
    from pastrastack.gui_scale_calibration import ClusterCalibration
    target_dir=tmp_path/'target'; target_dir.mkdir()
    cluster_dir=tmp_path/'elsewhere'; cluster_dir.mkdir()
    picker=object.__new__(ClusterCalibration)
    picker.target=str(target_dir/'image.fits')
    picker.cluster_path=str(cluster_dir/'cluster.fits')
    picker.owner=SimpleNamespace(busy=False,root=None,current_path=picker.cluster_path,
                                 app=SimpleNamespace(history=SimpleNamespace(start=lambda _:str(tmp_path))))
    with patch('pastrastack.gui_scale_calibration.filedialog.askopenfilename',return_value='') as dialog:
        picker.open_cluster()
    assert dialog.call_args.kwargs['initialdir'] == str(target_dir)
