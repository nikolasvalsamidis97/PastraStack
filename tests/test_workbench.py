"""Scientific diagnostics and unattended file readiness regressions."""

import json
from pathlib import Path
import numpy as np
import pytest
from astropy.io import fits

from pastrastack import stack, AlignmentConfig, CoreConfig, ProcessingConfig, StackResult
from pastrastack.diagnostics import star_width, quality_summary, comparison_summary
from pastrastack.watch import CubeWatcher, complete_science_cube


def star(shape=(80, 80), xy=(40., 40.), sigma=(1.5, 1.5)):
    yy, xx = np.indices(shape)
    return 100+2000*np.exp(-.5*(((xx-xy[0])/sigma[0])**2+((yy-xy[1])/sigma[1])**2))


@pytest.mark.parametrize('method', ['mean', ('drizzle', .8, .5)])
def test_unaligned_mean_uses_same_accepted_frames_and_opens_without_source(tmp_path, method):
    if method != 'mean':
        pytest.importorskip('drizzle')
    shifts = np.arange(-3, 4)
    cube = np.stack([star(xy=(40.+dx, 40.)) for dx in shifts]+[np.zeros((80,80))])
    with pytest.warns(UserWarning):
        result = stack(cube, output_dir=tmp_path/'out', method=method, verbose=False,
                       reference_index=3, groups=[100], processing=ProcessingConfig(bad_pixels=False))
    assert len(result.ranked_indices) == 7
    saved = fits.getdata(result.output_dir/'data/unaligned.fits', memmap=False)
    np.testing.assert_allclose(saved, cube[result.ranked_indices].mean(axis=0), rtol=1e-7)
    assert np.all(fits.getdata(result.output_dir/'data/unaligned.fits', 'COVERAGE', memmap=False) == 7)
    info = quality_summary(result, '5,43,50-100')
    assert sum(info['histogram']) == 7
    assert [row['count'] for row in info['thresholds']] == [1,4,3]
    assert sum(info['rejections'].values()) == 1
    comparison = comparison_summary(result, info)
    raw, aligned = (image['width'] for image in comparison['images'])
    assert raw['major'] > aligned['major']*1.3
    assert aligned['minor'] == pytest.approx(1.5*np.sqrt(8*np.log(2)), rel=.08)
    result.close()
    with StackResult.open(tmp_path/'out', verbose=False) as reopened:
        assert comparison_summary(reopened, quality_summary(reopened, '100'))['images']
        (tmp_path/'out/data/unaligned.fits').unlink()
        assert not comparison_summary(reopened, quality_summary(reopened, '100'))['images']


def test_elliptical_widths_and_no_signal():
    fit = star_width(star(sigma=(2., 3.)), (40,40))
    assert fit['minor'] == pytest.approx(2*np.sqrt(8*np.log(2)), rel=1e-5)
    assert fit['major'] == pytest.approx(3*np.sqrt(8*np.log(2)), rel=1e-5)
    assert fit['ellipticity'] == pytest.approx(1/3, abs=1e-5)
    assert 'error' in star_width(np.zeros((40,40)), (20,20))
    assert 'error' in star_width(np.full((40,40), np.nan), (20,20))
    # Pixel widths convert back to native units on a finer output grid.
    fine = star(shape=(160,160), xy=(80,80), sigma=(4,6))
    measured = star_width(fine, (80,80), scale=.5)
    assert measured['major'] == pytest.approx(fit['major'], rel=1e-5)


def test_watcher_stability_baseline_truncation_and_duplicate_suppression(tmp_path):
    now = [0.]
    fits.writeto(tmp_path/'existing.fits', np.ones((3,16,16)))
    watcher = CubeWatcher(tmp_path, tmp_path/'output', clock=lambda: now[0], quiet_seconds=20)
    source = tmp_path/'new.fits'
    fits.writeto(source, np.ones((3,16,16)))
    complete = source.read_bytes()
    source.write_bytes(complete[:4000])
    with pytest.raises(Exception):
        complete_science_cube(source)
    assert not watcher.poll()[0]
    now[0] = 21
    ready, messages, pending = watcher.poll()
    assert not ready and messages and pending == 1
    assert not watcher.poll()[1]  # No repeated error log while unchanged.
    source.write_bytes(complete)
    assert not watcher.poll()[0]
    now[0] = 42
    assert watcher.poll()[0] == [str(source)]
    assert not watcher.poll()[0]
    fits.writeto(tmp_path/'flat.fits', np.ones((3,16,16)), fits.Header({'IMAGETYP': 'FLAT'}))
    fits.writeto(tmp_path/'single.fits', np.ones((16,16)))
    (tmp_path/'output').mkdir()
    fits.writeto(tmp_path/'output/result.fits', np.ones((3,16,16)))
    assert not watcher.poll()[0]
    now[0] = 65
    ready, messages, pending = watcher.poll()
    assert not ready and len(messages) == 2 and not pending


def test_browser_lists_only_supported_entries_and_identifies_results(tmp_path):
    from pastrastack.gui_browser import list_directory
    (tmp_path/'result/data').mkdir(parents=True)
    (tmp_path/'result/data/processing.json').write_text('{}')
    (tmp_path/'science').mkdir()
    (tmp_path/'star.FITS').touch()
    (tmp_path/'ignore.txt').touch()
    (tmp_path/'.hidden.fits').touch()
    rows = {Path(path).name: kind for path, kind in list_directory(tmp_path)}
    assert rows == {'result': 'Result', 'science': 'Folder', 'star.FITS': 'FITS'}


def test_fourier_refinement_and_unit_psf_ratio(tmp_path):
    from pastrastack.optics_filter import refine_peak, psf_kernel, filtered_ideal_fraction
    from scipy.signal import fftconvolve
    response = star((65,65), (32.37,31.76))-100
    offset, peak = refine_peak(response, 32,32)
    np.testing.assert_allclose(offset, [.37,-.24], atol=.004)
    assert peak == pytest.approx(response.max(), rel=.05)
    psf = star((65,65), (32,32))-100
    kernel = psf_kernel(psf, 12.)
    assert kernel.sum() == pytest.approx(1.)
    assert np.allclose(fftconvolve(np.ones((100,100)), kernel, mode='same')[30:70,30:70], 1.)
    fraction = filtered_ideal_fraction(psf, kernel, 12.)
    assert 0 < fraction < psf.max()/psf.sum()
    cube = np.stack([star(), star(xy=(40.37,39.76))])
    config = AlignmentConfig(model='core', core=CoreConfig(aperture_radius=12., optics_filter=True))
    result = stack(cube, output_dir=tmp_path/'filtered', storage='cached', config=config, ideal_psf=psf, reference_index=0,
                   processing=ProcessingConfig(bad_pixels=False), verbose=False)
    assert result.quality_method == 'filtered_peak_ratio'
    np.testing.assert_allclose(result.diagnostics['matrix'][1][:2,2], [-.37,.24], atol=.01)
    assert result.diagnostics['quality'][0] == pytest.approx(1., abs=1e-6)
    # Identity reconstruction must contain original, unfiltered science pixels.
    from pastrastack.resampling import resample_frame
    position = np.flatnonzero(result.ranked_indices == 0)[0]
    expected, weights = resample_frame(cube[0], np.eye(3), result._metadata['output_shape'], result._metadata['origin_xy'])
    np.testing.assert_allclose(result._values[position], expected, rtol=1e-6)
    np.testing.assert_allclose(result._weights[position], weights)
    result.close()


def test_experimental_filter_falls_back_without_psf(tmp_path):
    cube = np.stack([star(), star(xy=(40.4,40.2))])
    for enabled in (False, True):
        with pytest.warns(UserWarning):
            result = stack(cube, output_dir=tmp_path/str(enabled), reference_index=0, verbose=False, storage='cached',
                           config=AlignmentConfig(model='core', core=CoreConfig(optics_filter=enabled)))
        result.close()
    for name in ('aligned_values.npy', 'aligned_weights.npy'):
        np.testing.assert_array_equal(np.load(tmp_path/'True/data'/name), np.load(tmp_path/'False/data'/name))
    metadata = json.loads((tmp_path/'True/data/processing.json').read_text())
    assert metadata['quality_method'] == 'peak_fraction'
    assert 'unavailable' in metadata['psf_info']['measurement_filter']
