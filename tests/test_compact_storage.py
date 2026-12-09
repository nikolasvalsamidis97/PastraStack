"""Compact runs must reproduce cached science pixels without expanded cubes."""
import shutil
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from pastrastack import ProcessingConfig, StackResult, stack
from test_pipeline import star

pytestmark = pytest.mark.filterwarnings('ignore:Ranking by flux-normalized peak fraction')


def frames(n=40):
    return np.stack([star(32+np.sin(i)*.8, 32+np.cos(i)*.6, sigma=1.5+i*.006)
                     for i in range(n)])


def same(a, b):
    for key in ('data', 'weight', 'coverage', 'frame_indices'):
        np.testing.assert_array_equal(getattr(a, key), getattr(b, key))
    with fits.open(a.path) as ah, fits.open(b.path) as bh:
        np.testing.assert_array_equal(ah['REJECTED'].data, bh['REJECTED'].data)


@pytest.mark.parametrize('method', ['mean', ('drizzle', .8, .5)])
@pytest.mark.parametrize('clipping', [None, 4.])
def test_exact_equivalence_and_disk_saving(tmp_path, method, clipping):
    cube = frames()
    cube[:, 3, 3] = np.nan
    cube[4, 5, 5] = 100000  # Isolated transient, outside the alignment aperture.
    source = tmp_path/'input.fits'
    fits.writeto(source, cube)
    opts = dict(reference_index=0, verbose=False, method=method,
                processing=ProcessingConfig(bad_pixels=False, clip_sigma=clipping))
    compact = stack(source, output_dir=tmp_path/'compact', **opts)
    cached = stack(source, output_dir=tmp_path/'cached', storage='cached', **opts)
    assert compact.storage == 'compact'
    assert not list((compact.output_dir/'data').glob('*.npy'))
    np.testing.assert_array_equal(compact.diagnostics['matrix'], cached.diagnostics['matrix'])
    compact = StackResult.open(compact.output_dir, verbose=False)
    for group in ('5', '100', '43', '50-100'):
        same(compact.group[group], cached.group[group])
    size = lambda folder: sum(p.stat().st_size for p in folder.rglob('*') if p.is_file())
    assert size(compact.output_dir) < size(cached.output_dir)/3


def test_source_checks_relink_move_and_saved_images(tmp_path, monkeypatch):
    import pastrastack.pipeline as pipeline
    parent = tmp_path/'night'; parent.mkdir()
    source = parent/'input.fits'
    fits.writeto(source, frames(10).astype(np.uint16))
    result = stack(source, output_dir=parent/'result', verbose=False, groups=[5, 100])
    # Moving the complete tree is supported through relative source references.
    moved = tmp_path/'relocated'
    shutil.move(parent, moved)
    def forbidden(*args, **kwargs):
        raise AssertionError('New groups must not repeat alignment or quality measurements')
    monkeypatch.setattr(pipeline, 'align', forbidden)
    monkeypatch.setattr(pipeline, 'locate_core', forbidden)
    result = StackResult.open(moved/'result', verbose=False)
    assert len(result.group['43'].frame_indices) == 5
    original = moved/'input.fits'
    replacement = tmp_path/'replacement.fits'
    original.rename(replacement)
    assert result.lucky_image.data.size
    assert result.all_image.data.size
    with pytest.raises(FileNotFoundError, match='unchanged original'):
        result.group['60']
    result = StackResult.open(moved/'result', source=replacement, verbose=False)
    assert len(result.group['60'].frame_indices) == 6
    # Same dimensions and byte count are insufficient: verify the content too.
    with fits.open(replacement, mode='update', memmap=False) as hdus:
        hdus[0].data[0, 0, 0] += 1
    with pytest.raises(FileNotFoundError, match='unchanged original'):
        result.group['70']
    assert result.group['60'].data.size
    result.close()
    with pytest.raises(ValueError, match='closed'): result.group['60']


def test_array_snapshot_is_native_lossless_and_independent(tmp_path):
    cube = frames(10).astype(np.uint16)
    compact = stack(cube, output_dir=tmp_path/'compact', verbose=False)
    cached = stack(cube, output_dir=tmp_path/'cached', storage='cached', verbose=False)
    snapshot = np.load(compact.output_dir/'data/source.npy')
    assert snapshot.dtype == cube.dtype
    np.testing.assert_array_equal(snapshot, cube)
    cube[:] = 0
    with StackResult.open(compact.output_dir, verbose=False) as reopened:
        same(reopened.group['50'], cached.group['50'])


@pytest.mark.parametrize('file_list', [False, True])
def test_file_lists_hdu_and_selected_indices(tmp_path, file_list):
    cube = frames(10).astype(np.uint16)
    if file_list:
        source = []
        for i, frame in enumerate(cube):
            path = tmp_path/f'frame{i}.fits'; source.append(path)
            fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(frame, name='SCI')]).writeto(path)
    else:
        source = tmp_path/'cube.fits'
        fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(cube, name='SCI')]).writeto(source)
    options = dict(hdu='SCI', frame_indices=[1, 3, 5, 7, 9], reference_index=1, verbose=False)
    a = stack(source, output_dir=tmp_path/'compact', **options)
    b = stack(source, output_dir=tmp_path/'cached', storage='cached', **options)
    same(StackResult.open(a.output_dir, verbose=False).group['60'], b.group['60'])


def test_replays_saved_calibration_bayer_crop_and_saturation(tmp_path):
    cube = np.repeat(np.repeat(frames(10), 2, axis=1), 2, axis=2)
    bias = np.full((128,128), 13.)
    dark = np.full((128,128), 2.)
    flat = np.linspace(.8, 1.2, 128)[None,:]*np.ones((128,1))
    raw = cube*flat+bias+dark
    raw[:, 2, 2] = 20000
    raw[:, 10, 10] = np.nan
    source = tmp_path/'science.fits'
    fits.writeto(source, raw, fits.Header({'BAYERPAT':'RGGB', 'EXPTIME':1.}))
    masters = {}
    for name, data in [('bias',bias), ('dark',dark), ('flat',flat)]:
        path = tmp_path/(name+'.fits')
        fits.writeto(path, data, fits.Header({'EXPTIME':1., 'BIASCOR': True}))
        masters[name] = path
    opts = dict(calibration=masters, reference_index=0, verbose=False,
                method=('drizzle', .8, .5),
                processing=ProcessingConfig(crop=(1,1,63,63), saturation=10000))
    a = stack(source, output_dir=tmp_path/'compact', **opts)
    b = stack(source, output_dir=tmp_path/'cached', storage='cached', **opts)
    for path in masters.values(): path.unlink()
    a = StackResult.open(a.output_dir, verbose=False)
    same(a.group['60'], b.group['60'])


def test_compact_budget_allows_small_disk_while_cached_does_not(tmp_path, monkeypatch):
    import pastrastack.pipeline as pipeline
    from collections import namedtuple
    source = tmp_path/'input.fits'; fits.writeto(source, frames())
    usage = namedtuple('usage', 'total used free')
    monkeypatch.setattr(pipeline.shutil, 'disk_usage', lambda path: usage(100000000, 0, 67*1024**2))
    opts = dict(method=('drizzle',.8,.5), verbose=False)
    stack(source, output_dir=tmp_path/'compact', **opts)
    with pytest.raises(OSError, match='Cached output needs'):
        stack(source, output_dir=tmp_path/'cached', storage='cached', **opts)


def test_invalid_storage_fails_before_reading_input():
    with pytest.raises(ValueError, match='storage must'):
        stack('missing.fits', storage='unknown')


def test_clipping_tiles_reuse_resampling_with_bounded_memory(monkeypatch):
    from types import SimpleNamespace
    from pastrastack import compact
    n, h, w = 12, 24, 16
    rng = np.random.default_rng(42)
    values = rng.normal(size=(n,h,w)).astype(np.float32)
    weights = rng.uniform(size=values.shape).astype(np.float32)
    calls = []
    def resampled(result, read, position):
        calls.append(position)
        return values[position], weights[position]
    monkeypatch.setattr(compact, 'resampled', resampled)
    budget = n*8*w*8  # Eight cached rows, while clipping requests two at a time.
    monkeypatch.setattr(compact, '_TILE_CACHE_BYTES', budget)
    result = SimpleNamespace(ranked_indices=np.arange(n), _metadata={'output_shape':(h,w)},
                             _report=lambda *a: None)
    tiles = compact._Tiles(result, None)
    for y in range(0,h,2):
        a,b = tiles.get(slice(0,n), slice(y,y+2))
        np.testing.assert_array_equal(a,values[:,y:y+2])
        np.testing.assert_array_equal(b,weights[:,y:y+2])
        assert sum(part.nbytes for part in tiles.pair) <= budget
    assert len(calls) == n*3  # Previously n*12 full-frame resampling calls.
    a,b = tiles.get(slice(3,8), slice(0,2))
    np.testing.assert_array_equal(a,values[3:8,:2])
    np.testing.assert_array_equal(b,weights[3:8,:2])


def test_progress_names_group_and_each_compact_clipping_pass(monkeypatch, capsys):
    import json
    from types import SimpleNamespace
    from pastrastack import compact
    from pastrastack._progress import _listener, _progress_reporter, _progress_scope
    from pastrastack.gui_worker import JobProgress, PROGRESS_PREFIX
    n, h, w = 20, 10, 10
    monkeypatch.setattr(compact, '_TILE_CACHE_BYTES', n*w*8*5)
    monkeypatch.setattr(compact, 'resampled', lambda *args: (np.zeros((h,w),np.float32), np.ones((h,w),np.float32)))
    result=SimpleNamespace(ranked_indices=np.arange(n), _metadata={'output_shape':(h,w)},
                           _report=_progress_reporter(False))
    listener=JobProgress(True)
    token=_listener.set(listener)
    try:
        tiles=compact._Tiles(result, None)
        with _progress_scope(group='0–5%', group_index=2, group_count=2):
            for start in range(0,h,3):
                tiles.get(slice(0,n), slice(start,min(start+3,h)))
                result._report('Rejecting science outliers', min(start+3,h), h)
    finally:
        _listener.reset(token)
    messages=[json.loads(line[len(PROGRESS_PREFIX):]) for line in capsys.readouterr().out.splitlines()]
    passes=[m for m in messages if m.get('passes') and m['done']==1]
    assert [m['pass_index'] for m in passes] == [1,2,3,4]
    assert {m['passes'] for m in passes} == {4}
    assert [(m['row_start'],m['row_stop']) for m in passes] == [(0,3),(3,6),(6,9),(9,10)]
    assert all('Group 2/2' in m['label'] and '0–5%' in m['label'] and 'exposure 1/20' in m['label'] for m in passes)
    assert [m['percent'] for m in messages] == sorted(m['percent'] for m in messages)
