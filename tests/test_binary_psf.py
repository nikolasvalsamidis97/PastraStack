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


@pytest.mark.parametrize('automatic', [False, True])
def test_diagonal_displacement_uses_original_marker_and_marks_csv_for_review(automatic):
    from pastrastack.binary_psf import measurement_table
    image, xy, _, ref = scene()
    markers = xy.copy()
    markers[1] -= [1.45, 1.25]
    fit = fit_binary(image, markers, ref, automatic=automatic, search_radius=2., radius=16)
    meta = fit.metadata
    shift = fit.positions[1]-markers[1]
    assert max(abs(shift)) < .9*meta['search_radius_pixel'] < np.linalg.norm(shift)
    assert meta['marker_shifts_pixel'][1] == pytest.approx(np.linalg.norm(shift))
    assert 'B moved' in meta['quality_notes'] and 'A moved' not in meta['quality_notes']
    assert meta['fit_quality'] == 'Uncertain'
    table = measurement_table(fit, system_id='diagonal', system_type='Close binary', source='stars.fits')
    assert table['status'][0] == 'review' and 'B moved' in table['message'][0]
    np.testing.assert_allclose(fit.positions, xy, atol=.01)


def test_uncalibrated_pixel_separation_and_ratio_include_covariance():
    from types import SimpleNamespace
    from pastrastack.binary_psf import pixel_pair_measurements
    covariance = np.diag([4., 1., 1., 9., 1., 1.])
    covariance[0, 3] = covariance[3, 0] = 2.
    result = SimpleNamespace(positions=np.array([[10., 20.], [13., 24.]]),
                             amplitudes=np.array([10., 20.]), covariance=covariance)
    row = pixel_pair_measurements(result)[0]
    assert row['separation_pixel'] == pytest.approx(5)
    assert row['separation_std_pixel'] == pytest.approx(np.sqrt(2))
    assert row['brightness_ratio'] == pytest.approx(2)
    assert row['brightness_ratio_std'] == pytest.approx(np.sqrt(.17))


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
    np.testing.assert_array_equal(events[-1]['unfiltered_model'], result.unfiltered_model)
    from scipy.ndimage import gaussian_filter
    for event in events:
        raw = event['unfiltered_model']
        expected = raw - gaussian_filter(raw, smoothing / np.sqrt(8*np.log(2))) if smoothing else raw
        np.testing.assert_allclose(expected, event['model'], atol=1e-9)
    if smoothing:
        # The reference-star background is removed before fitting.
        x, y = result.origin
        h, w = result.model.shape
        np.testing.assert_allclose(result.unfiltered_model, image[y:y+h, x:x+w]-80., atol=3.)
    assert np.isfinite(result.covariance).all()
    assert result.warnings and result.rms < .5


@pytest.mark.parametrize('scale_only', [True, False])
def test_sky_flux_uncertainty_is_independent_of_count_units(scale_only):
    from dataclasses import replace
    from pastrastack.binary_psf import pixel_pair_measurements
    image, xy, _, ref = scene(True)
    fit = fit_binary(image, xy, ref, radius=16)
    wcs = _wcs(np.array([.03, .04, 0, 0]), np.array([100, 100]), 1,
               SkyCoord(359.999*u.deg, 70*u.deg))
    expected = pixel_pair_measurements(fit)
    factor = 1.e-4 / fit.amplitudes[0]
    units = np.tile([factor, 1., 1.], 3)
    faint = replace(fit, amplitudes=fit.amplitudes*factor,
                    covariance=fit.covariance*np.outer(units, units))
    with np.errstate(divide='raise', invalid='raise'):
        measured = pair_measurements(faint, wcs, scale_only=scale_only, calibration_scale=.05)
    for key in ('brightness_ratio', 'brightness_ratio_std'):
        np.testing.assert_allclose(measured[key], expected[key], rtol=1e-12)
    if scale_only:
        np.testing.assert_allclose(measured['separation_std_arcsec'], .05*expected['separation_std_pixel'])
        assert np.isnan(measured['position_angle_deg']).all()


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
    from pastrastack.binary_psf import PSFEvaluationLimitError
    with pytest.raises(PSFEvaluationLimitError, match='within 1 solver evaluations') as timeout:
        fit_binary(image, xy+.9, ref, radius=16, max_nfev=1)
    assert timeout.value.budget == 1
    with pytest.raises(PSFFitError, match='bound'):
        fit_binary(image, xy+2, ref, radius=16, search_radius=.1)
    with pytest.raises(PSFFitError, match='isolated'):
        fit_binary(image, xy, xy[0], radius=16)
    with pytest.raises(PSFFitError, match='edge'):
        fit_binary(image, xy, (2, 2), radius=16)
    image[73, 65] = np.nan
    result = fit_binary(image, xy, ref, radius=16)
    np.testing.assert_allclose(result.positions, xy, atol=.01)
    assert np.isnan(result.residual).sum() == 1
    image[150, 156] = np.nan
    with pytest.raises(PSFFitError, match='nonfinite'):
        fit_binary(image, xy, ref, radius=16)


def test_external_template_and_zero_background():
    image, xy, _, ref = scene(noise=0)
    template = image.copy()
    image[130:170, 140:180] = 80
    result = fit_binary(image, xy+.2, ref, psf_image=template, radius=16)
    np.testing.assert_allclose(result.positions, xy, atol=.003)


def width_scene(width, triple=False):
    yy, xx = np.indices((160, 170))
    ref = np.array([125.23, 120.65])
    xy = np.array([[54.35, 57.62], [59.72, 60.14], [50.43, 66.38]])[:3 if triple else 2]
    flux = np.array([80000., 28000., 12000.])[:len(xy)]
    def star(point, factor):
        sx, sy = 1.65*factor, 2.1*factor
        return np.exp(-.5*((xx-point[0])**2/sx**2+(yy-point[1])**2/sy**2))/(2*np.pi*sx*sy)
    image = 80.+400000*star(ref, 1.)
    for point, counts in zip(xy, flux): image += counts*star(point, width)
    image += np.random.default_rng(42).normal(0, .2, image.shape)
    return image, xy, flux, ref


@pytest.mark.parametrize('width', [.8, 1., 1.3])
@pytest.mark.parametrize('smoothing,triple', [(0., False), (10., False), (10., True)])
def test_shared_width_recovers_positions_flux_and_reports_covariance(width, smoothing, triple):
    image, xy, flux, ref = width_scene(width, triple)
    events=[]
    fitted=fit_binary(image,xy+[.3,-.25],ref,radius=18,highpass_fwhm=smoothing,
                      fit_psf_width=True,progress=events.append)
    assert fitted.psf_width_scale == pytest.approx(width,abs=.006)
    assert 0 < fitted.psf_width_scale_std < .005
    np.testing.assert_allclose(fitted.positions,xy,atol=.015)
    np.testing.assert_allclose(fitted.amplitudes,flux,rtol=.007)
    np.testing.assert_allclose(fitted.amplitudes/fitted.amplitudes[0],flux/flux[0],atol=.003)
    assert fitted.covariance.shape == (3*len(xy),)*2
    assert np.linalg.eigvalsh(fitted.covariance).min() > 0
    assert events[-1]['psf_width_scale'] == fitted.psf_width_scale
    if width != 1.:
        fixed=fit_binary(image,xy+[.3,-.25],ref,radius=18,highpass_fwhm=smoothing)
        assert fitted.rms < .1*fixed.rms
    wcs=_wcs(np.array([.05,0,0,0]),np.array([100,100]),-1,SkyCoord(20*u.deg,30*u.deg))
    row=pair_measurements(fitted,wcs)[0]
    assert row['psf_width_fitted']
    assert row['psf_width_scale_std'] == fitted.psf_width_scale_std
    assert 'shared-width covariance included' in row['uncertainty_model']


def test_width_bounds_validation_and_cancel():
    image,xy,flux,ref=width_scene(1.8)
    with pytest.raises(PSFFitError,match='width reached'):
        fit_binary(image,xy,ref,radius=18,fit_psf_width=True)
    with pytest.raises(PSFFitError,match='True or False'):
        fit_binary(image,xy,ref,radius=18,fit_psf_width='false')
    cancel=threading.Event()
    def progress(_): cancel.set()
    with pytest.raises(PSFFitError,match='cancelled'):
        fit_binary(image,xy,ref,radius=18,fit_psf_width=True,progress=progress,cancel=cancel)


@pytest.mark.parametrize('smoothing', [0., 10.])
@pytest.mark.parametrize('ratio', [.5, 1., 1.5])
def test_large_reference_clipped_masked_target_and_sampling(ratio, smoothing):
    # Independent Gaussian stars on the two grids. Both outer wings leave
    # the target, and a masked column crosses the fit near the primary.
    xy = np.array([[2.3, 5.2], [15.8, 12.4]])
    ref = np.array([114.1, 120.3])
    def star(shape, centre, scale):
        y, x = np.indices(shape)
        return np.exp(-((x-centre[0])**2+(y-centre[1])**2)*scale**2/12.)
    template = 300 + 1000*star((240, 230), ref, ratio)
    image = 21 + 1000*star((29, 32), xy[0], 1.) + 100*star((29, 32), xy[1], 1.)
    image[0:2] = np.nan
    image[4:12, 4] = np.inf
    events = []
    result = fit_binary(image, xy+.2, ref, psf_image=template, radius=100,
                        fit_radius=20, psf_scale_ratio=ratio, highpass_fwhm=smoothing,
                        fit_psf_width=True, progress=events.append)
    np.testing.assert_allclose(result.positions, xy, atol=.025)
    assert result.amplitudes[1]/result.amplitudes[0] == pytest.approx(.1, abs=.002)
    valid = np.isfinite(image)
    assert result.origin == (0, 0)
    assert result.metadata['valid_pixel_count'] == valid.sum()
    assert result.metadata['psf_scale_ratio'] == ratio
    assert np.isfinite(result.covariance).all()
    assert result.rms == pytest.approx(np.sqrt(np.mean(result.residual[valid]**2)))
    for event in events:
        for key in ('data', 'model', 'unfiltered_model', 'residual'):
            np.testing.assert_array_equal(np.isfinite(event[key]), valid)


def test_reference_radius_independent_of_fitting_pixels():
    image, xy, _, ref = scene()
    results = [fit_binary(image, xy, ref, psf_image=image, radius=r, fit_radius=10)
               for r in (16, 36)]
    assert results[0].origin == results[1].origin
    np.testing.assert_array_equal(results[0].data, results[1].data)
    assert 'Unknown PSF sampling' in results[0].warnings[0]
    for key, value in [('fit_radius', 0), ('psf_scale_ratio', np.nan), ('psf_scale_ratio', -1)]:
        with pytest.raises(PSFFitError):
            fit_binary(image, xy, ref, psf_image=image, **{key: value})
    with pytest.raises(PSFFitError, match='finite pixels'):
        fit_binary(np.full_like(image, np.nan), xy, ref, psf_image=image)


@pytest.mark.parametrize('triple', [False, True])
def test_automatic_selects_and_reports_fit_on_common_grid(triple):
    image, xy, amps, ref = scene(triple)
    image[71, 72] = np.nan
    events = []
    fit = fit_binary(image, xy+.2, ref, automatic=True, progress=events.append,
                     radius=500, search_radius=0, fit_radius=500)  # Hidden manual settings.
    np.testing.assert_allclose(fit.positions, xy, atol=.02)
    np.testing.assert_allclose(fit.amplitudes / fit.amplitudes[0], amps / amps[0], atol=.005)
    assert fit.metadata['fit_quality'] == 'Good'
    assert fit.metadata['sampling_source'] == 'same image'
    assert fit.metadata['min_companion_improvement'] > .95
    assert fit.metadata['successful_trials'] == fit.metadata['attempted_trials'] == 3
    details = fit.metadata['trial_details']
    assert len(details) == 3 and sum(t['selected'] for t in details) == 1
    selected = next(t for t in details if t['selected'])
    assert selected['highpass_fwhm_pixel'] == fit.highpass_fwhm
    assert selected['comparison_score'] == min(t['comparison_score'] for t in details)
    assert max(selected['core_residual_fractions']) == fit.metadata['core_residual_fraction']
    assert len(selected['core_residual_fractions']) == len(xy)
    assert [r['pair'] for r in selected['pairs']] == (['A–B', 'A–C', 'B–C'] if triple else ['A–B'])
    assert selected['pairs'][0]['brightness_ratio'] == pytest.approx(fit.amplitudes[1]/fit.amplitudes[0])
    assert len([e for e in events if e.get('stage', '').startswith('Checking component')]) == len(xy)-1
    assert len({e['highpass_fwhm'] for e in events if 'data' in e}) == 3
    assert all(e['data'].shape == fit.data.shape for e in events if 'data' in e)
    np.testing.assert_equal(events[-1]['residual'], fit.residual)
    np.testing.assert_equal(events[-1]['unfiltered_model'], fit.unfiltered_model)
    for e in events:
        if 'model' in e:
            from pastrastack.binary_psf import _highpass
            valid = np.isfinite(e['model'])
            filtered = _highpass(valid, e['highpass_fwhm'])(e['unfiltered_model'])
            np.testing.assert_allclose(filtered[valid], e['model'][valid], atol=1e-9)
    assert events[-1]['highpass_fwhm'] == fit.highpass_fwhm


@pytest.mark.parametrize('contrast', [0., .013])
def test_automatic_checks_faint_marker_against_single_star(contrast):
    y, x = np.indices((120, 130))
    a, b, ref = np.array([[40.2, 40.4], [46.2, 36.4], [64.1, 69.3]])
    rng = np.random.default_rng(0)
    sigma = rng.uniform(1.3, 2.)

    def star(point):
        return np.exp(-((x-point[0])**2+(y-point[1])**2)/(2*sigma**2))

    image = 10 + 900*(star(a) + contrast*star(b)) + rng.normal(0, .5, x.shape)
    reference = 10 + 4000*star(ref) + rng.normal(0, .5, x.shape)
    try:
        fit = fit_binary(image, [a+.2, b+.2], ref, automatic=True,
                         psf_image=reference, psf_scale_ratio=1.)
    except PSFFitError as exc:
        assert not contrast and 'No trial converged' in str(exc)
    else:
        if contrast:
            assert fit.metadata['fit_quality'] == 'Good'
            assert fit.amplitudes[1]/fit.amplitudes[0] == pytest.approx(contrast, abs=.002)
            np.testing.assert_allclose(fit.positions[1], b, atol=.15)
        else:
            assert fit.metadata['fit_quality'] == 'Unreliable'


def test_automatic_checks_edges_and_cancels_between_trials():
    image, xy, _, ref = scene()
    with pytest.raises(PSFFitError, match='isolated'):
        fit_binary(image, xy, [2, 2], automatic=True)
    cancel = threading.Event()

    def report(event):
        if event.get('stage', '').startswith('Trial 2'):
            cancel.set()

    with pytest.raises(PSFFitError, match='cancelled'):
        fit_binary(image, xy, ref, automatic=True, progress=report, cancel=cancel)


def test_resampled_width_preserves_subpixel_origin_after_stalled_trial(monkeypatch):
    from pastrastack import binary_psf

    ref = np.array([59.39, 60.41])
    xy = np.array([[45.3, 54.4], [63.6, 62.7]])
    y, x = np.indices((120, 120))

    def star(point, width):
        return np.exp(-((x-point[0])**2 + (y-point[1])**2)/(2*width**2))

    reference = 2500 * star(ref, 2.)
    image = 900 * star(xy[0], 5.2) + 180 * star(xy[1], 5.2)
    solve = binary_psf.least_squares
    budgets = []

    def stall_first(fun, initial, **options):
        budgets.append(options['max_nfev'])
        if len(budgets) == 1:
            options['max_nfev'] = 1
        return solve(fun, initial, **options)

    monkeypatch.setattr(binary_psf, 'least_squares', stall_first)
    result, _ = binary_psf._fit_components(
        image, xy+.2, ref, psf_image=reference, psf_scale_ratio=2.,
        radius=17, fit_radius=25, highpass_fwhm=12., search_radius=5.,
        fit_psf_width=True, max_nfev=100, progress=None, cancel=None,
        comparison_region=(np.array([10, 15]), np.array([100, 105])))
    assert len(budgets) == 2 and 0 < budgets[1] < 99
    assert result.metadata['width_profile_restart']
    np.testing.assert_allclose(result.positions, xy, atol=.01)
    assert result.psf_width_scale == pytest.approx(1.3, abs=.005)
    assert result.amplitudes[1]/result.amplitudes[0] == pytest.approx(.2, abs=.001)


def test_automatic_reports_each_rejected_trial_without_accepting_partial_fit():
    image, xy, _, ref = scene()
    with pytest.raises(PSFFitError, match='No trial converged') as error:
        fit_binary(image, xy+.2, ref, automatic=True, max_nfev=1)
    assert str(error.value).count('High-pass') == 2
    assert 'Unfiltered' in str(error.value)


def test_isolated_reference_recentres_without_pulling_companion_markers():
    from pastrastack.binary_psf import marker_position

    y, x = np.indices((120, 120))
    ref = np.array([60.23, 63.4])
    image = 10 + 4000*np.exp(-((x-ref[0])**2+(y-ref[1])**2)/(2*3.8**2))
    click = ref - 4
    np.testing.assert_allclose(marker_position(image, click, reference=True), ref, atol=.1)
    np.testing.assert_equal(marker_position(image, click, reference=True, automatic=False), tuple(click))
    np.testing.assert_equal(marker_position(image, click), tuple(click))


def test_automatic_seeds_offset_clicks_with_rescaled_psf_and_mask():
    y, x = np.indices((120, 130))
    xy = np.array([[40.2, 40.4], [54.3, 36.4]])
    ref = np.array([64.1, 69.3])

    def star(point, width):
        return np.exp(-((x-point[0])**2+(y-point[1])**2)/(2*width**2))

    image = 10 + 900*star(xy[0], 2.1) + 72*star(xy[1], 2.1)
    image[38:40, 55] = np.nan
    reference = 10 + 4000*star(ref, 1.5)
    clicks = xy + [[1.4, -1.7], [-2.4, 2.5]]
    fit = fit_binary(image, clicks, ref, automatic=True, psf_image=reference, psf_scale_ratio=1.)
    seed = np.asarray(fit.metadata['initial_positions'])
    assert np.all(abs(seed-clicks) <= fit.metadata['search_radius_pixel'])
    np.testing.assert_allclose(seed, xy, atol=.5)
    assert fit.metadata['initial_psf_width'] == pytest.approx(1.4)
    np.testing.assert_allclose(fit.positions, xy, atol=.02)
    assert fit.amplitudes[1]/fit.amplitudes[0] == pytest.approx(.08, abs=.001)


def test_measurement_log_preserves_repeats_and_sorts_whole_fits(tmp_path):
    import csv
    from astropy.wcs import WCS
    from pastrastack.binary_psf import measurement_table, write_measurement_csv
    image, xy, _, ref = scene(True)
    result = fit_binary(image, xy+.1, ref, radius=16)
    result.metadata['fit_quality'] = 'Uncertain'
    options = dict(system_id='Zeta', system_type='Real triple', source='a,b.fits', observation_folder='Natt ö')
    pixels = measurement_table(result, WCS(naxis=2), **options)
    path = tmp_path/'stars.csv'
    write_measurement_csv(path, pixels)
    options['system_id'] = 'alpha'
    scaled = measurement_table(result, calibration_scale=.02, scale_only=True, **options)
    write_measurement_csv(path, scaled, append=True)
    write_measurement_csv(path, pixels, append=True)
    with path.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    assert [r['system_id'] for r in rows] == ['alpha']*3 + ['Zeta']*6
    assert [r['component_1']+r['component_2'] for r in rows] == ['AB', 'AC', 'BC']*3
    assert float(rows[0]['separation_arcsec']) == pytest.approx(.02 * pixels['separation_pixel'][0])
    assert rows[-1]['separation_arcsec'] == rows[0]['position_angle_deg'] == ''
    assert rows[-1]['source_file'] == 'a,b.fits' and rows[0]['observation_folder'] == 'Natt ö'
    assert all(r['status'] == 'review' and float(r['separation_std_pixel']) > 0 for r in rows)


def test_append_existing_measurements_and_reject_invalid_files(tmp_path):
    import csv
    from pastrastack.binary_psf import measurement_table, write_measurement_csv
    image, xy, _, ref = scene()
    result = fit_binary(image, xy+.1, ref, radius=16)
    table = measurement_table(result, system_id='alpha', system_type='Close binary', source='stack.fits')
    path = tmp_path/'existing.csv'
    header = 'system_id,source_file,component_1,component_2,separation_pixel,brightness_ratio,notes\n'
    for text in ('', 'reference,x,y\n1,2,3\n', header+'broken,row\n', header+'"oops'):
        path.write_text(text)
        with pytest.raises(PSFFitError):
            write_measurement_csv(path, table, append=True)
        assert path.read_text() == text
    path.write_text(header+'Beta,file.fits,A,B,10.0000,0.5,"test, note"\n', encoding='utf-8-sig')
    write_measurement_csv(path, table, append=True)
    with path.open(encoding='utf-8-sig', newline='') as stream:
        first, second = csv.DictReader(stream)
    assert first['system_id'] == 'alpha' and first['notes'] == ''
    assert second['notes'] == 'test, note' and second['separation_pixel'] == '10.0000'


def test_one_surviving_trial_exports_unknown_stability(tmp_path, monkeypatch):
    import csv
    from pastrastack import auto_psf
    from pastrastack.binary_psf import measurement_table, write_measurement_csv
    original = auto_psf._fit_components
    attempts = 0
    def one_trial(image, components, *args, **kwargs):
        nonlocal attempts
        if len(components) == 2:
            attempts += 1
            if attempts > 1:
                raise PSFFitError('Rejected trial for this regression case.')
        return original(image, components, *args, **kwargs)
    monkeypatch.setattr(auto_psf, '_fit_components', one_trial)
    image, xy, _, ref = scene()
    result = fit_binary(image, xy, ref, automatic=True)
    assert result.metadata['successful_trials'] == 1
    chosen, second, third = result.metadata['trial_details']
    assert chosen['selected'] and not second['selected'] and not third['selected']
    assert second['reason'] == third['reason'] == 'Rejected trial for this regression case.'
    assert third['highpass_fwhm_pixel'] == 0 and 'pairs' not in third
    assert result.metadata['fit_quality'] == 'Uncertain'
    assert np.isnan(result.metadata['separation_range_pixel'])
    assert np.isnan(result.metadata['flux_ratio_range_fraction'])
    assert 'stability across trials is unknown' in result.metadata['quality_notes'].lower()
    table = measurement_table(result, system_id='one_trial', system_type='Close binary', source='stack.fits')
    path = tmp_path/'measurements.csv'; write_measurement_csv(path, table)
    with path.open() as stream: row = next(csv.DictReader(stream))
    assert row['separation_range_pixel'] == row['flux_ratio_range_fraction'] == ''
    assert row['status'] == 'review'
