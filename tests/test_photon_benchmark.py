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
