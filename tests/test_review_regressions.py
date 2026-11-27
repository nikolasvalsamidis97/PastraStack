"""Regression checks for saved results, previews, and reused alignment work."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from threading import Barrier

import numpy as np
import pytest
from astropy.io import fits

from pastrastack import AlignmentConfig, align, stack
from pastrastack.single_image import load_strongest_images
from pastrastack.selection import strongest_frames
from pastrastack.visualization import image_display_norm
from test_pipeline import star


@pytest.mark.parametrize('is_file', [False, True])
def test_existing_output_fails_before_reading_cube(tmp_path, monkeypatch, is_file):
    import pastrastack.pipeline as pipeline
    target = tmp_path/'existing'
    if is_file:
        target.write_text('keep')
    else:
        target.mkdir()
        (target/'data.txt').write_text('keep')
    def forbidden(*args, **kwargs):
        pytest.fail('An occupied destination must fail before reading/alignment')
    monkeypatch.setattr(pipeline, '_source', forbidden)
    with pytest.raises(FileExistsError):
        stack('cube.fits', output_dir=target, verbose=False)


def test_concurrent_group_writes_have_independent_temporary_files(tmp_path, monkeypatch):
    with pytest.warns(UserWarning):
        result = stack(np.stack([star(sigma=1.2+i*.1) for i in range(8)]),
                       output_dir=tmp_path/'run', verbose=False)
    barrier = Barrier(2)
    original = fits.HDUList.writeto
    written = []
    def synchronized_write(hdus, fileobj, *args, **kwargs):
        written.append(Path(fileobj))
        original(hdus, fileobj, *args, **kwargs)
        barrier.wait(timeout=10)
    monkeypatch.setattr(fits.HDUList, 'writeto', synchronized_write)
    with ThreadPoolExecutor(max_workers=2) as pool:
        outputs = list(pool.map(lambda _: result.group['50'], range(2)))
    assert len(set(written)) == 2
    np.testing.assert_array_equal(outputs[0].data, outputs[1].data)
    assert not any(path.exists() for path in written)
    with fits.open(outputs[0].path) as hdus:
        assert hdus[0].header['NCOMBINE'] == 4


def test_failed_group_write_leaves_no_partial_product_and_can_retry(tmp_path, monkeypatch):
    with pytest.warns(UserWarning):
        result = stack(np.stack([star(sigma=1.2+i*.1) for i in range(8)]),
                       output_dir=tmp_path/'run', verbose=False)
    def broken_write(hdus, fileobj, *args, **kwargs):
        Path(fileobj).write_bytes(b'partial FITS')
        raise OSError('Simulated full disk')
    with monkeypatch.context() as context:
        context.setattr(fits.HDUList, 'writeto', broken_write)
        with pytest.raises(OSError, match='full disk'):
            result.group['50']
    assert not (result.output_dir/'data'/'stack_0_50.fits').exists()
    assert not list((result.output_dir/'data').glob('*.tmp'))
    assert len(result.group['50'].frame_indices) == 4


def test_reused_tracking_reference_and_statistics_preserve_results(monkeypatch):
    import pastrastack.alignment as alignment
    cube = np.stack([star(), star(34.2, 30.7), star(31.4, 33.1)])
    cube[1, 0, 0] = np.nan
    config = AlignmentConfig(model='core')
    optimized = align(cube, reference_index=0, config=config)
    original = alignment.core_translation
    def uncached(*args, **kwargs):
        return original(*args)  # Recompute reference filter and moving statistics.
    monkeypatch.setattr(alignment, 'core_translation', uncached)
    baseline = align(cube, reference_index=0, config=config)
    assert optimized.accepted.all()
    for expected, actual in zip(baseline.diagnostics, optimized.diagnostics):
        np.testing.assert_array_equal(expected.matrix, actual.matrix)
        assert expected.quality == actual.quality
        assert expected.core_snr == actual.core_snr


def test_plot_scale_reports_empty_data_and_ignores_masked_outliers():
    for data in [np.full((8, 8), np.nan), np.ma.masked_all((8, 8))]:
        with pytest.raises(ValueError, match='no finite unmasked pixels'):
            image_display_norm(data)
    data = np.ma.array([1., 2., 3., 1e12], mask=[False, False, False, True])
    norm = image_display_norm(data)
    assert 1 <= norm.vmin < norm.vmax <= 3


def test_preview_accepts_current_stack_metadata_without_legacy_keys(tmp_path):
    cube = np.stack([star(flux=10000), star(flux=20000)])
    source = tmp_path/'cube.fits'
    fits.writeto(source, cube)
    folder = tmp_path/'saved'/'data'
    folder.mkdir(parents=True)
    (folder/'processing.json').write_text(json.dumps({'format_version': 2, 'source': str(source)}))
    frames, header, indices = load_strongest_images(source, count=1, selection_folder=folder.parent)
    assert indices.tolist() == [1]
    np.testing.assert_array_equal(frames[0], cube[1])


def test_preview_ranking_excludes_zero_filled_frames(tmp_path):
    cube = np.stack([star(), np.zeros((64, 64))])
    cube[1, 30:35, 30:35] = 1e6
    source = tmp_path/'cube.fits'
    fits.writeto(source, cube)
    indices, scores = strongest_frames(source, count=1)
    assert indices.tolist() == [0]
    assert np.isneginf(scores[1])


def test_result_context_releases_cache_for_folder_removal(tmp_path):
    import shutil
    from pastrastack import StackResult
    with pytest.warns(UserWarning):
        result = stack(np.stack([star(), star()]), output_dir=tmp_path/'run', verbose=False)
    with result as opened:
        image = opened.all_image
    result.close()  # Idempotent.
    with pytest.raises(ValueError, match='closed'):
        result.group['50']
    with StackResult.open(result.output_dir, verbose=False) as reopened:
        np.testing.assert_array_equal(reopened.all_image.data, image.data)
    shutil.rmtree(result.output_dir)
    assert np.isfinite(image.data).any()


def test_group_publish_permission_error_without_completed_file_is_reported(tmp_path, monkeypatch):
    with pytest.warns(UserWarning):
        result = stack(np.stack([star(), star()]), output_dir=tmp_path/'run', verbose=False)
    original = Path.replace
    def blocked_replace(source, destination):
        if str(destination).endswith('stack_0_50.fits'):
            raise PermissionError('Simulated unwritable destination')
        return original(source, destination)
    monkeypatch.setattr(Path, 'replace', blocked_replace)
    with pytest.raises(PermissionError, match='unwritable'):
        result.group['50']
    assert not list((result.output_dir/'data').glob('*.tmp'))
    result.close()
