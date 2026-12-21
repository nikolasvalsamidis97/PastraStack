import csv
import threading
from pathlib import Path

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.table import Table

from pastrastack.astrometry import _wcs
from pastrastack.binary_psf import PSFFitError
from pastrastack.wide_pairs import measure_wide
from pastrastack.measurement_batch import (DEFAULTS, file_stamp, read_jobs, save_jobs,
                                         run_measurements, system_type, fit_system)


def image_fixture(tmp_path, wide=True, calibrated=True):
    yy, xx = np.indices((240, 260))
    xy = np.array([[60.3, 70.7], [145.6, 135.2]]) if wide else np.array([[63.35, 72.62], [69.72, 76.14]])
    ref = (200.3, 190.6)
    image = 80.+.03*xx-.02*yy
    for (x, y), amplitude in zip([*xy, ref], [2400, 800, 4000]):
        image += amplitude*np.exp(-((xx-x)**2+(yy-y)**2)/8)
    image += np.random.default_rng(42).normal(0, .3, image.shape)
    wcs = _wcs(np.array([.03, .04, 0, 0]), np.array([100, 100]), -1,
               SkyCoord(20*u.deg, 30*u.deg))
    header = wcs.to_header() if calibrated else fits.Header()
    path = tmp_path/('wide.fits' if wide else 'close.fits')
    fits.writeto(path, image, header)
    job = dict(system_id='wide' if wide else 'close', source_file=str(path),
               system_type='wide_binary' if wide else 'close_binary', pixel_origin=0,
               x1=xy[0, 0]+.2, y1=xy[0, 1]-.2, x2=xy[1, 0]+.2, y2=xy[1, 1]-.2,
               psf_x=ref[0], psf_y=ref[1], **DEFAULTS)
    return image, xy, job


def test_wide_recovers_centres_and_background_subtracted_flux(tmp_path):
    image, xy, job = image_fixture(tmp_path)
    result = measure_wide(image, xy+[.3, -.3])
    np.testing.assert_allclose(result.positions, xy, atol=.005)
    assert result.amplitudes[1]/result.amplitudes[0] == pytest.approx(1/3, abs=.0003)
    assert result.method == 'wide_aperture' and result.model.size == 0
    assert np.isnan(result.rms)  # No fabricated PSF residual for aperture photometry.
    assert result.covariance[0, 0] > 0 and result.covariance[3, 3] > 0
    assert 'source shot noise' in result.warnings[0]
    # Absolute background changes should not change measured fluxes.
    other = measure_wide(image+1000, xy)
    np.testing.assert_allclose(result.amplitudes, other.amplitudes, rtol=2e-6)
    noiseless = image-np.random.default_rng(42).normal(0, .3, image.shape)
    assert measure_wide(noiseless, xy).amplitudes[1]/measure_wide(noiseless, xy).amplitudes[0] == pytest.approx(1/3, abs=.0001)


def test_wide_rejects_overlap_edges_nonfinite_and_cancellation(tmp_path):
    image, xy, _ = image_fixture(tmp_path)
    with pytest.raises(PSFFitError, match='overlap'): measure_wide(image, xy, sky_outer=60)
    with pytest.raises(PSFFitError, match='edge'): measure_wide(image[:, 36:], xy-[36, 0])
    with pytest.raises(PSFFitError): measure_wide(image, xy, aperture_radius=20, sky_inner=15)
    cancel = threading.Event(); cancel.set()
    with pytest.raises(PSFFitError, match='cancelled'): measure_wide(image, xy, cancel=cancel)
    image[71, 61] = np.nan
    with pytest.raises(PSFFitError, match='Missing pixels'): measure_wide(image, xy)


def test_mixed_batch_failures_export_and_cancel(tmp_path):
    _, _, wide = image_fixture(tmp_path)
    _, _, close = image_fixture(tmp_path, wide=False)
    unsupported = {**wide, 'system_id': 'fake', 'system_type': 'W3'}
    missing = {**wide, 'system_id': 'missing', 'source_file': str(tmp_path/'missing.fits')}
    outcome = run_measurements([wide, unsupported, missing, close])
    assert [r['status'] for r in outcome.statuses] == ['ok', 'error', 'error', 'ok']
    assert 'unverified' in outcome.statuses[1]['message']
    assert set(outcome.references['system_id']) == {'wide', 'close'}
    assert len(outcome.measurements) == 4
    folder = outcome.save(tmp_path/'combined')
    assert sorted(p.name for p in folder.iterdir()) == ['binary_measurements.csv', 'reference_stars.csv']
    table = Table.read(folder/'binary_measurements.csv', format='ascii.csv')
    assert list(table['status']) == ['ok', 'error', 'error', 'ok']
    assert table['separation_arcsec'].mask[1]  # Failed rows do not acquire a zero separation.
    with pytest.raises(FileExistsError): outcome.save(folder)
    cancel = threading.Event()
    def report(event):
        if event['status'] == 'ok': cancel.set()
    cancelled = run_measurements([wide, close], cancel=cancel, progress=report)
    assert [r['status'] for r in cancelled.statuses] == ['ok', 'not_run']
    assert len(cancelled.references) == 2


def test_batch_csv_pixel_origin_relative_paths_and_snapshot(tmp_path):
    _, _, job = image_fixture(tmp_path)
    path = tmp_path/'input.csv'
    original = {**job, 'source_file': Path(job['source_file']).name, 'pixel_origin': 1}
    for key in ('x1', 'y1', 'x2', 'y2', 'psf_x', 'psf_y'): original[key] += 1
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(original)); writer.writeheader(); writer.writerow(original)
    loaded = read_jobs(path)
    assert loaded[0]['x1'] == job['x1'] and loaded[0]['psf_x'] == job['psf_x']
    assert loaded[0]['source_file'] == job['source_file']
    assert loaded[0]['fit_psf_width'] is False
    loaded[0]['source_stamp'] = file_stamp(job['source_file'])
    header = fits.getheader(job['source_file'])
    loaded[0]['calibration_header'] = header.tostring(sep='\n')
    loaded[0]['calibration_references'] = [dict(source_file=job['source_file'], role='astrometric_reference',
        reference='1', x_pixel=120., y_pixel=110., pixel_origin=0, sigma_pixel=.1,
        gaia_source_id='6000000000000000001', matched=True, gaia_ra_deg=20., gaia_dec_deg=30., residual_arcsec=.01)]
    save_jobs(tmp_path/'saved.csv', loaded)
    reloaded = read_jobs(tmp_path/'saved.csv')
    assert reloaded[0]['calibration_references'] == loaded[0]['calibration_references']
    result = run_measurements(reloaded)
    assert result.statuses[0]['status'] == 'ok'
    assert '6000000000000000001' in result.references['gaia_source_id']
    with pytest.raises(FileExistsError): save_jobs(path, loaded)
    fits.setval(job['source_file'], 'CHANGED', value=True)
    assert 'changed' in run_measurements(reloaded).statuses[0]['message']


def test_batch_preserves_shared_width_setting_and_rejects_invalid_values(tmp_path):
    _, _, job = image_fixture(tmp_path, wide=False)
    job['fit_psf_width'] = True
    path = tmp_path/'width.csv'
    save_jobs(path, [job])
    loaded = read_jobs(path)
    assert loaded[0]['fit_psf_width'] is True
    result = run_measurements(loaded)
    assert result.statuses[0]['status'] == 'ok'
    assert result.measurements[0]['psf_width_fitted']
    assert result.measurements[0]['psf_width_scale'] == pytest.approx(1., abs=.002)
    job['fit_psf_width'] = 'perhaps'
    path = tmp_path/'invalid-width.csv'
    save_jobs(path, [job])
    with pytest.raises(PSFFitError, match='fit_psf_width'):
        read_jobs(path)


def test_batch_pixel_only_and_scale_only_fit_and_export(tmp_path):
    from pastrastack.binary_psf import write_measurement_csv
    _, xy, job = image_fixture(tmp_path, wide=False, calibrated=False)
    header = fits.getheader(job['source_file'])
    job['calibration_header'] = header.tostring(sep='\n')
    header['ASTMODE'], header['ASTSCALE'] = 'SCALE', .05
    scaled = dict(job, system_id='scaled', calibration_header=header.tostring(sep='\n'))
    missing = dict(job, system_id='missing', source_file=str(tmp_path/'missing.fits'))
    outcome = run_measurements([scaled, job, missing])
    assert [s['status'] for s in outcome.statuses] == ['ok', 'ok', 'error']
    path = tmp_path/'log.csv'
    write_measurement_csv(path, outcome.measurements)
    with path.open() as stream:
        pixel, failure, scale = csv.DictReader(stream)
    assert pixel['calibration_mode'] == 'pixel_only'
    assert pixel['separation_arcsec'] == pixel['position_angle_deg'] == ''
    for row in (pixel, scale):
        assert float(row['separation_pixel']) == pytest.approx(np.linalg.norm(xy[1]-xy[0]), abs=.01)
        assert float(row['brightness_ratio']) == pytest.approx(1/3, abs=.002)
        assert float(row['separation_std_pixel']) > 0
        assert float(row['brightness_ratio_std']) > 0
    assert scale['calibration_mode'] == 'cluster_scale_only'
    assert float(scale['separation_arcsec']) == pytest.approx(.05*float(scale['separation_pixel']))
    assert scale['position_angle_deg'] == ''
    assert failure['status'] == 'error' and failure['separation_pixel'] == failure['brightness_ratio'] == ''


def test_queue_edits_preserve_completed_rows_and_clear_replaced_values(tmp_path):
    from pastrastack.measurement_batch import update_queue
    _, _, job = image_fixture(tmp_path, calibrated=False)
    second = dict(job, system_id='other')
    result = run_measurements([job])
    added = update_queue([job, second], result, changed_id='other')
    assert [s['status'] for s in added.statuses] == ['ok', 'queued']
    assert added.measurements[0]['separation_pixel'] == result.measurements[0]['separation_pixel']
    assert np.ma.is_masked(added.measurements[1]['brightness_ratio'])
    completed = run_measurements([second])
    updated = update_queue([job, second], added, changed_id='other',
                           measured=(completed.measurements, completed.references))
    assert list(updated.measurements['system_id']) == ['wide', 'other']
    assert len(updated.references) == 4
    edited = update_queue([job, second], updated, changed_id='wide')
    assert list(edited.references['system_id']) == ['other', 'other']
    assert np.ma.is_masked(edited.measurements[0]['separation_pixel'])
    removed = update_queue([second], edited)
    assert list(removed.measurements['system_id']) == ['other']
    assert update_queue([second], removed, changed_id='other') is None
    assert update_queue([], removed) is None


def test_unsupported_systems_are_explicit(tmp_path):
    _, _, job = image_fixture(tmp_path, calibrated=False)
    outcome = run_measurements([dict(job, system_type='W3')])
    assert outcome.statuses[0]['status'] == 'error'
    assert len(outcome.references) == 0
    outcome.save(tmp_path/'all_failed')
    for kind in ('W3', 'I3'):
        with pytest.raises(PSFFitError, match='unverified'): system_type(kind)
    with pytest.raises(PSFFitError, match='classification'):
        fit_system(np.zeros((100, 100)), 'close_binary', [[30, 30], [40, 40], [50, 50]])


def test_invalid_batch_lists_fail_before_processing(tmp_path):
    _, _, job = image_fixture(tmp_path)
    with pytest.raises(PSFFitError, match='unique'): run_measurements([job, job])
    path = tmp_path/'bad.csv'; path.write_text('foo,bar\n1,2\n')
    with pytest.raises(PSFFitError, match='named columns'): read_jobs(path)


def test_real_triple_all_pairs_and_legacy_pair_selection(tmp_path):
    image, _, job = image_fixture(tmp_path, wide=False)
    yy, xx = np.indices(image.shape)
    third = (57.4, 82.1)
    image += 480*np.exp(-((xx-third[0])**2+(yy-third[1])**2)/8)
    header = fits.getheader(job['source_file'])
    fits.writeto(job['source_file'], image, header, overwrite=True)
    triple = {**job, 'system_id': 'triple', 'system_type': 'real_triple', 'x3': third[0]+.1, 'y3': third[1]-.1}
    pair = {**triple, 'system_id': 'AC_only', 'system_type': 'R3AC'}
    result = run_measurements([triple, pair])
    assert [r['status'] for r in result.statuses] == ['ok', 'ok']
    assert len(result.measurements) == 4
    assert (result.measurements[-1]['component_1'], result.measurements[-1]['component_2']) == ('A', 'C')



def test_external_sampling_and_independent_fit_radius(tmp_path):
    _, xy, job = image_fixture(tmp_path, wide=False)
    y, x = np.indices((210, 210))
    psf = 2000*np.exp(-((x-100.)**2+(y-101.)**2)/32)
    header = fits.Header({'ASTSCALE': .025})
    path = tmp_path/'ref.fits'
    fits.writeto(path, psf, header)
    job.update(psf_x=100., psf_y=101., psf_radius=90, fit_radius=12,
               psf_source_file=str(path), fit_psf_width=True)
    save_jobs(tmp_path/'sample.csv', [job])
    jobs = read_jobs(tmp_path/'sample.csv')
    result = run_measurements(jobs)
    assert result.statuses[0]['status'] == 'ok', result.statuses
    row = result.measurements[0]
    assert row['psf_scale_ratio'] == pytest.approx(.5)
    assert row['fit_radius_pixel'] == 12
    assert row['psf_radius_pixel'] == 90
    assert row['separation_pixel'] == pytest.approx(np.linalg.norm(xy[0]-xy[1]), abs=.02)
    assert row['brightness_ratio'] == pytest.approx(1/3, abs=.004)
    assert jobs[0]['psf_scale_ratio'] is None
    job['psf_scale_ratio'] = .49
    save_jobs(tmp_path/'manual.csv', [job])
    assert read_jobs(tmp_path/'manual.csv')[0]['psf_scale_ratio'] == .49


def test_sampling_requires_explicit_metadata_and_consistent_axes():
    from pastrastack.measurement_batch import psf_sampling
    reference = fits.Header({'PIXSCALE': .015})
    assert psf_sampling(fits.Header(), reference) is None
    assert psf_sampling(fits.Header(), reference, target_scale=.03) == pytest.approx(.5)
    wcs = fits.Header(dict(CTYPE1='RA---TAN', CTYPE2='DEC--TAN',
                           CDELT1=-.03/3600, CDELT2=.03/3600, PIXSCALE=.05))
    assert psf_sampling(wcs, reference) == pytest.approx(.5)
    wcs['CDELT2'] = .04/3600
    with pytest.raises(PSFFitError, match='x and y'):
        psf_sampling(wcs, reference)


def test_automatic_batch_preserves_estimate_warning_and_review_status(tmp_path):
    _, xy, job = image_fixture(tmp_path, wide=False)
    y, x = np.indices((210, 210))
    reference = tmp_path/'ref.fits'
    fits.writeto(reference, 2000*np.exp(-((x-100.)**2+(y-101.)**2)/32))
    job.update(psf_source_file=str(reference), psf_x=100., psf_y=101., automatic=True)
    save_jobs(tmp_path/'auto.csv', [job])
    jobs = read_jobs(tmp_path/'auto.csv')
    assert jobs[0]['automatic'] is True
    result = run_measurements(jobs)
    assert result.statuses[0]['status'] == 'review', result.statuses
    folder = result.save(tmp_path/'out')
    table = Table.read(folder/'binary_measurements.csv', format='ascii.csv')
    assert len(table) == 1
    row = table[0]
    assert row['status'] == 'review' and row['fit_quality'] == 'Uncertain'
    assert 'estimated' in row['quality_notes']
    assert row['sampling_source'] == 'profile estimate'
    assert row['psf_scale_ratio'] == pytest.approx(.5)
    assert row['separation_pixel'] == pytest.approx(np.linalg.norm(xy[0]-xy[1]), abs=.02)
    assert row['brightness_ratio'] == pytest.approx(1/3, abs=.004)


def test_saved_group_checks_original_filter_in_batch_and_worker(tmp_path):
    import json
    from pastrastack.gui_worker import run_job
    from pastrastack.measurement_batch import psf_filter

    data, xy, job = image_fixture(tmp_path, wide=False)
    target = tmp_path/'stack_0_5.fits'
    Path(job['source_file']).rename(target)
    reference = tmp_path/'TDRIZZLE_0100_0439_J045041_SDSSi__000.fits'
    fits.writeto(reference, data)
    metadata = tmp_path/'processing.json'
    metadata.write_text(json.dumps({'source': '/moved/HIP_16945_SDSSz.fits'}))
    assert psf_filter(target, fits.getheader(target)) == 'SDSSz'
    job.update(source_file=str(target), psf_source_file=str(reference))
    outcome = run_measurements([job])
    message = outcome.statuses[0]['message']
    assert 'SDSSz' in message and 'SDSSi' in message
    with pytest.raises(PSFFitError, match='SDSSz.*SDSSi'):
        run_job(dict(action='binary_psf', path=str(target), psf_path=str(reference),
                     components=xy.tolist(), psf_xy=[200, 190], options=dict(automatic=True)))


def test_reference_filter_fallbacks(tmp_path):
    from pastrastack.measurement_batch import psf_filter, check_psf_filters

    target = tmp_path/'stack_auto.fits'
    (tmp_path/'processing.json').write_text('{"source": "<array>"}')
    fits.Header({'FILTER1': 'SDSS z'}).totextfile(tmp_path/'observation_header.txt')
    assert psf_filter(target, fits.Header()) == 'SDSSz'
    ref = tmp_path/'REF_SDSSz__000.fits'
    check_psf_filters('SDSSz', psf_filter(ref, fits.Header()))
    assert psf_filter(tmp_path/'unlabelled.fits', fits.Header()) == ''
    check_psf_filters('SDSSz', '')
    with pytest.raises(ValueError, match='disagree'):
        psf_filter(ref, fits.Header({'FILTER': 'SDSSi'}))


def fake_triple_fixture(tmp_path):
    _, xy, job = image_fixture(tmp_path, wide=False)
    peaks = np.array([xy[0], xy[1], 2*xy[0] - xy[1]])
    ref = (job['psf_x'], job['psf_y'])
    y, x = np.indices((240, 260))
    data = np.full(x.shape, 70.)
    # True binary 3000 + 1800. Alignment lands on the primary 80% of the time.
    for (cx, cy), amp in zip([*peaks, ref], [2760, 1440, 600, 4000]):
        data += amp*np.exp(-((x-cx)**2+(y-cy)**2)/8)
    data += np.random.default_rng(42).normal(0, .3, data.shape)
    fits.writeto(job['source_file'], data, fits.getheader(job['source_file']), overwrite=True)
    job.update(system_type='C3', x3=peaks[2, 0], y3=peaks[2, 1])
    return data, peaks, ref, job


@pytest.mark.parametrize('automatic', [False, True])
def test_fake_triple_one_binary_and_correlated_errors(tmp_path, automatic):
    from pastrastack.binary_psf import pixel_pair_measurements, pair_measurements
    data, peaks, ref, _ = fake_triple_fixture(tmp_path)
    for order in ([0, 1, 2], [0, 2, 1], [1, 0, 2]):
        fit = fit_system(data, 'Fake triple', peaks[order], ref, options=dict(automatic=automatic))
        np.testing.assert_allclose(fit.positions, peaks[:2], atol=.01)
        assert fit.covariance.shape == (6, 6)
        assert len(fit.metadata['peak_positions']) == 3
        if automatic:
            assert all('pairs' not in trial for trial in fit.metadata['trial_details'])
        assert '180°' in fit.metadata['quality_notes']
        assert fit.metadata.get('fit_quality') != 'Good'
        table = pixel_pair_measurements(fit)
        assert len(table) == 1
        assert table['brightness_ratio'][0] == pytest.approx(.6, abs=.002)
        assert 0 < table['brightness_ratio_std'][0] < .01
        row = pair_measurements(fit, None, calibration_scale=.05, scale_only=True)[0]
        assert row['separation_arcsec'] == pytest.approx(.05*np.linalg.norm(peaks[0]-peaks[1]), abs=.001)
        assert np.isnan(row['position_angle_deg'])


def test_fake_triple_c3_export_is_always_for_review(tmp_path):
    from pastrastack.binary_psf import export_measurements, reference_stars
    from astropy.wcs import WCS
    data, peaks, ref, job = fake_triple_fixture(tmp_path)
    save_jobs(tmp_path/'list.csv', [job])
    batch = run_measurements(read_jobs(tmp_path/'list.csv'))
    assert batch.statuses[0]['status'] == 'review', batch.statuses
    result = fit_system(data, 'fake_triple', peaks, ref)
    refs = reference_stars([dict(x=ref[0], y=ref[1])])
    export_measurements(tmp_path/'direct', result, WCS(fits.getheader(job['source_file'])), refs)
    for table in (batch.measurements, Table.read(tmp_path/'direct'/'binary_measurements.csv', format='ascii.csv')):
        assert len(table) == 1
        row = table[0]
        assert row['measurement_method'] == 'fake_triple_psf'
        assert row['status'] == 'review'
        assert row['position_angle_ambiguous']
        assert np.isnan(row['position_angle_deg']) and np.isnan(row['position_angle_std_deg'])
        assert row['brightness_ratio'] == pytest.approx(.6, abs=.002)


def test_fake_triple_rejects_bad_geometry_and_impossible_fluxes(tmp_path):
    from pastrastack.measurement_batch import _correct_fake_triple
    from dataclasses import replace
    data, peaks, ref, _ = fake_triple_fixture(tmp_path)
    fit = fit_system(data, 'real_triple', peaks, ref)
    with pytest.raises(PSFFitError, match='symmetric'):
        _correct_fake_triple(replace(fit, positions=np.array([[0, 0], [1, 0], [0, 1]])))
    for flux in ([1., .5, .5], [1., .6, .5], [1., .9, .15]):
        with pytest.raises(PSFFitError, match='flux'):
            _correct_fake_triple(replace(fit, amplitudes=np.array(flux)))


def test_changed_external_psf_is_rejected_after_csv_roundtrip(tmp_path):
    data, _, job = image_fixture(tmp_path, wide=False)
    reference = tmp_path/'reference.fits'
    fits.writeto(reference, data)
    job.update(psf_source_file=str(reference), psf_stamp=file_stamp(reference))
    save_jobs(tmp_path/'jobs.csv', [job])
    loaded = read_jobs(tmp_path/'jobs.csv')
    assert loaded[0]['psf_stamp'] == job['psf_stamp']
    fits.setval(reference, 'CHANGED', value=True)
    result = run_measurements(loaded)
    assert result.statuses[0]['status'] == 'error'
    assert 'PSF reference FITS changed' in result.statuses[0]['message']


def test_provisional_calibration_survives_batch_and_exports(tmp_path):
    from pastrastack.measurement_batch import calibration_for
    from pastrastack.binary_psf import reference_stars, export_measurements
    data, xy, job = image_fixture(tmp_path, wide=False)
    header = fits.getheader(job['source_file'])
    # Even a contradictory old celestial WCS cannot supply provisional PA.
    header['ASTPROV'], header['ASTSCALE'] = True, .05
    job['calibration_header'] = header.tostring(sep='\n')
    matches = Table(rows=[dict(image_index=1, source_id='1234567890123456789',
                              gaia_ra=20., gaia_dec=30., residual_arcsec=0.)])
    refs = reference_stars([dict(x=10., y=20.), dict(x=30., y=40.)],
                           matches=matches, provisional=True)
    assert list(refs['match_status']) == ['provisional', 'unmatched']
    job['calibration_references'] = [
        {key: row[key].item() if hasattr(row[key], 'item') else row[key] for key in refs.colnames}
        for row in refs]
    save_jobs(tmp_path/'jobs.csv', [job])
    loaded = read_jobs(tmp_path/'jobs.csv')
    result = run_measurements(loaded)
    row = result.measurements[0]
    assert row['status'] == 'review' and row['calibration_provisional']
    assert row['calibration_mode'] == 'provisional_pair_scale_only'
    assert np.isnan(row['position_angle_deg'])
    assert row['separation_arcsec'] == pytest.approx(.05*row['separation_pixel'])
    assert 'candidate identification' in row['message']
    assert result.references['match_status'][0] == 'provisional'
    wcs, _, errors = calibration_for(job['source_file'], fits.getheader(job['source_file']),
                                    snapshot=job['calibration_header'])
    assert not wcs.has_celestial
    fit = fit_system(data, 'close_binary', xy, (200.3, 190.6))
    export_measurements(tmp_path/'export', fit, wcs, refs, system_id='candidate', **errors)
    exported = Table.read(tmp_path/'export/binary_measurements.csv', format='ascii.csv')
    assert exported['status'][0] == 'review'
    assert exported['calibration_mode'][0] == 'provisional_pair_scale_only'
