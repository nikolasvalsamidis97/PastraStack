"""Independent conservation checks for the benchmark's truth machinery."""
import importlib.util
from pathlib import Path

import numpy as np

from pastrastack.resampling import AlignedStack

spec = importlib.util.spec_from_file_location('photon_benchmark', Path(__file__).parents[1]/'validation/photon_reconstruction.py')
benchmark = importlib.util.module_from_spec(spec)
spec.loader.exec_module(benchmark)


def test_truth_integrates_pixel_areas_without_interpolation():
    high = np.zeros((benchmark.SIZE*4, benchmark.SIZE*4))
    high[4:8, 4:8] = 100/16
    native = benchmark.grid_truth(high, 1, (128, 128), (0, 0), 1)
    assert native[1, 1] == 100 and native.sum() == 100
    fine = benchmark.grid_truth(high, 1, (256, 256), (-.25, -.25), .5)
    np.testing.assert_array_equal(fine[2:4, 2:4], np.full((2, 2), 25))
    assert fine.sum() == 100
    phase_shifted = benchmark.grid_truth(high, 1, (256, 256), (0, 0), .5)
    np.testing.assert_array_equal(phase_shifted[1:4, 1:4], 100*np.outer([.25, .5, .25], [.25, .5, .25]))


def test_photon_partition_conserves_counts_and_keeps_anchors(tmp_path):
    result = benchmark.generate(tmp_path, 20, 1234, ['partition', 'rotation'])
    from astropy.io import fits
    original = fits.getdata(tmp_path/'truth.fits', memmap=False)
    with fits.open(tmp_path/'partition/exposures.fits', memmap=False) as hdus:
        np.testing.assert_array_equal(hdus[0].data.sum(axis=0, dtype=np.int64), original)
    assert min(result['minimum_anchor_core_photons_per_exposure']) > 0
    assert result['escaped_photons'] == {'partition': 0, 'rotation': 0}


def test_exact_fine_truth_has_zero_error_at_both_comparison_scales(tmp_path):
    high = benchmark.scene_density()/16*100
    truth = benchmark.grid_truth(high, 100, (256, 256), (0, 0), .5)
    image = AlignedStack(truth, np.full(truth.shape, 100), np.ones(truth.shape), (0, 0),
                         np.arange(100), pixel_scale=.5, method='drizzle', pixfrac=.8)
    metrics = benchmark.image_metrics(image, high, 100, tmp_path, 'exact_truth')
    assert metrics['relative_l2'] == 0
    assert metrics['native_grid_relative_l2'] < 1e-14


def test_atmospheric_psf_conserves_flux_and_spreads_the_core(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from atmospheric_photons import atmospheric_psf, sample_displacements
    ideal = atmospheric_psf(np.random.default_rng(10), 0.)
    disturbed = atmospheric_psf(np.random.default_rng(10), 4.)
    for psf in (ideal, disturbed):
        assert np.isfinite(psf).all() and (psf >= 0).all()
        np.testing.assert_allclose(psf.sum(), 1., atol=1e-14)
    assert disturbed.max() < ideal.max()*.2
    offsets = sample_displacements(np.random.default_rng(11), disturbed, 100000, 4., .7)
    assert offsets.shape == (100000, 2)
    np.testing.assert_allclose(offsets.mean(axis=0), 0., atol=.05)


def test_atmospheric_generator_accounts_for_every_source_photon(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from astropy.io import fits
    result = benchmark.generate(tmp_path, 20, 1234, ['atmosphere'], photon_scale=.35, atmosphere_profile='severe')
    assert result['exact_partition_conservation']
    assert 0 <= result['escaped_photons']['atmosphere'] < result['total_photons']*.01
    with fits.open(tmp_path/'atmosphere/psfs.fits') as hdus:
        np.testing.assert_allclose(hdus[0].data.sum(axis=(1, 2)), 1., atol=2e-7)
    with np.load(tmp_path/'known_movements.npz') as movement:
        assert movement['atmosphere_phase_rms'].max() > 3
        assert movement['atmosphere_trail_length'].max() > 3
        assert movement['atmosphere'].shape == (20, 3, 3)
    assert fits.getdata(tmp_path/'atmosphere/exposures.fits').shape == (20, 128, 128)


def test_moderate_atmosphere_has_one_narrow_population_including_reference(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from atmospheric_photons import atmosphere_parameters
    moderate = atmosphere_parameters(1000, 20261130, 'moderate')
    severe = atmosphere_parameters(1000, 20261130, 'severe')
    for key in ('phase_rms', 'trail_length'):
        values = moderate[key]
        assert values.min() > 0  # No pristine reference outlier.
        assert np.ptp(values) < np.ptp(severe[key])/3
        assert np.percentile(values, 25) < values[0] < np.percentile(values, 75)
    repeat = atmosphere_parameters(1000, 20261130, 'moderate')
    for key in moderate:
        np.testing.assert_array_equal(moderate[key], repeat[key])
