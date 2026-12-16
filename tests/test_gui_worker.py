"""Exercise the desktop process boundary without requiring a display server."""

import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest
from astropy.io import fits

from pastrastack.gui_worker import ERROR_PREFIX, RESULT_PREFIX, PROGRESS_PREFIX, load_jobs, parse_groups


@pytest.mark.parametrize('text', ['', 'nan', 'inf', '-5', '30-20', '0', '101', '1-2-3', ','.join(['5']*10)])
def test_invalid_groups_fail_before_processing(text):
    with pytest.raises(ValueError):
        parse_groups(text)


def test_group_selection_syntax():
    assert parse_groups(' lucky, 12, 10-20 ') == ['lucky', '12', '10-20']


def worker(job, expect_success=True):
    completed = subprocess.run([sys.executable, '-m', 'pastrastack.gui_worker'],
                               input=json.dumps(job), capture_output=True, text=True, timeout=60)
    if not expect_success:
        assert completed.returncode != 0
        assert ERROR_PREFIX in completed.stdout
        return completed
    assert completed.returncode == 0, completed.stdout + completed.stderr
    payloads = [line[len(RESULT_PREFIX):] for line in completed.stdout.splitlines()
                if line.startswith(RESULT_PREFIX)]
    assert len(payloads) == 1
    return json.loads(payloads[0]), completed.stdout


@pytest.mark.parametrize('method', ['mean', ['drizzle', .8, .5]])
def test_desktop_stack_then_open_arbitrary_groups_without_source(tmp_path, method):
    if method != 'mean':
        pytest.importorskip('drizzle')
    yy, xx = np.indices((64, 64))
    cube = np.stack([100 + 2000*np.exp(-((xx-32-i*.12)**2+(yy-32+i*.08)**2)/(2*(1.5+i*.1)**2))
                     for i in range(10)])
    source = tmp_path/'science.fits'
    fits.writeto(source, cube)
    destination = tmp_path/'saved'
    result, log = worker({'action': 'stack', 'source': str(source), 'groups': 'lucky,30,100',
                         'options': {'output_dir': str(destination), 'method': method, 'storage': 'cached',
                                     'alignment': 'core', 'core': {}, 'reference_index': 0,
                                     'processing': {'bad_pixels': False}}})
    assert 'PastraStack:' in log
    progress = [json.loads(line[len(PROGRESS_PREFIX):]) for line in log.splitlines() if line.startswith(PROGRESS_PREFIX)]
    values = [item['percent'] for item in progress]
    assert values == sorted(values)
    assert values[-1] == 100
    assert progress[-1]['completed'] == progress[-1]['total'] == 6
    assert all(value < 100 for value in values[:-1])
    np.testing.assert_allclose(result['reference_xy'], [32, 32], atol=.01)
    np.testing.assert_allclose(result['anchors'], [[32, 32]], atol=.01)
    assert result['accepted'] == result['total'] == 10
    assert [image['frames'] for image in result['images']] == [1, 3, 10]
    assert all(Path(image['path']).is_file() for image in result['images'])
    source.unlink()
    reopened, _ = worker({'action': 'open', 'path': str(destination), 'groups': '43,50-100', 'create_groups': True})
    assert [image['frames'] for image in reopened['images']] == [5, 5]
    assert load_jobs(destination/'data') == load_jobs(destination)
    with fits.open(reopened['images'][0]['path']) as hdus:
        assert hdus[0].header['OUTSCALE'] == (1 if method == 'mean' else .5)


def test_batch_reopens_after_move(tmp_path):
    job = tmp_path/'target'/'data'
    job.mkdir(parents=True)
    (job/'processing.json').write_text('{}')
    (tmp_path/'batch.json').write_text(json.dumps({'target': '/old/location/target'}))
    assert load_jobs(tmp_path) == {'target': str(job.parent)}


def test_open_result_never_builds_missing_groups_or_comparisons(tmp_path, monkeypatch):
    from pastrastack import stack, ProcessingConfig, compact
    from pastrastack.gui_worker import run_job
    from test_compact_storage import frames
    source = tmp_path/'input.fits'
    fits.writeto(source, frames(12))
    result = stack(source, output_dir=tmp_path/'saved', verbose=False,
                   groups=[5, 100], processing=ProcessingConfig(bad_pixels=False, clip_sigma=5.))
    folder = result.output_dir
    result.close()
    (folder/'data/stack_0_100.fits').unlink()  # Incomplete original run.
    source.unlink()  # Saved images must open even if originals are unavailable.
    before = {p.name:p.stat().st_mtime_ns for p in (folder/'data').iterdir()}
    def forbidden(*args, **kwargs):
        raise AssertionError('Opening saved images must never replay science exposures')
    monkeypatch.setattr(compact, 'prepared_source', forbidden)
    opened = run_job({'action':'open','path':str(folder),'groups':'5,30,100'})
    assert opened['groups'] == ['5']
    assert opened['missing_groups'] == ['30','100']
    assert opened['clip_sigma'] == 5.
    assert opened['comparison']['images'] == []
    assert len(opened['images']) == 1
    assert before == {p.name:p.stat().st_mtime_ns for p in (folder/'data').iterdir()}
    # If none of the requested percentages exist, show available saved groups.
    opened = run_job({'action':'open','path':str(folder),'groups':'43'})
    assert opened['groups'] == ['0-5']


def test_automatic_collection_appends_without_overwriting_or_reprocessing_outputs(tmp_path):
    from pastrastack.inputs import discover_science
    root = tmp_path/'Alopeke'
    science = root/'2021-10-25'/'science'
    science.mkdir(parents=True)
    yy, xx = np.indices((48, 48))
    cube = np.stack([100+2000*np.exp(-((xx-24-i*.1)**2+(yy-24)**2)/5)
                     for i in range(3)])
    source = science/'target.fits'
    fits.writeto(source, cube)
    collection = root/'PastraStack_results'
    job = {'action': 'stack', 'source': str(root), 'groups': '100',
           'automatic_output': True,
           'options': {'output_dir': str(collection), 'method': 'mean',
                       'alignment': 'core', 'core': {}, 'reference_index': 0,
                       'processing': {'bad_pixels': False}}}
    planned = discover_science(root)
    first, _ = worker(job)
    first_path = Path(first['jobs'][first['selected']])
    original = (first_path/'data/processing.json').read_bytes()
    # Also leave a partial output: it must never become science input.
    partial = collection/'interrupted'
    partial.mkdir()
    fits.writeto(partial/'partial.fits', cube)
    second, _ = worker(job)
    second_path = Path(second['jobs'][second['selected']])
    assert first_path.parent == second_path.parent == collection
    assert second_path.name == first_path.name+'_002'
    assert (first_path/'data/processing.json').read_bytes() == original
    assert discover_science(root) == planned
    assert set(load_jobs(collection)) == {first_path.name, second_path.name}
    # Single-cube input can append to the same collection and keeps the index.
    job['source'] = str(source)
    third, _ = worker(job)
    third_path = Path(third['jobs'][third['selected']])
    assert third_path == collection/'target'
    assert len(load_jobs(collection)) == 3
    reopened, _ = worker({'action': 'open', 'path': str(second_path), 'groups': 'lucky,100'})
    assert [image['frames'] for image in reopened['images']] == [3]
    assert reopened['missing_groups'] == ['lucky']
    # Custom destinations retain their existing nonempty-folder protection.
    job.update(source=str(root), automatic_output=False)
    failed = worker(job, expect_success=False)
    assert 'Batch output is not empty' in failed.stdout


def test_worker_errors_are_reported(tmp_path):
    completed = worker({'action': 'open', 'path': str(tmp_path), 'groups': '5'}, expect_success=False)
    assert 'Choose a saved result folder' in completed.stdout


@pytest.mark.parametrize('folder_input', [False, True])
@pytest.mark.parametrize('unrelated_bias', [False, True])
@pytest.mark.parametrize('method', ['mean', ['drizzle', .8, .5]])
def test_missing_automatic_calibration_stacks_without_correction(tmp_path, folder_input, unrelated_bias, method):
    from pastrastack import stack
    if method != 'mean':
        pytest.importorskip('drizzle')
    night = tmp_path/'night'
    (night/'science').mkdir(parents=True)
    calibration = night/'calibration'
    calibration.mkdir()
    if unrelated_bias:
        fits.writeto(calibration/'Other_Bias.fits', np.ones((16,16)), fits.Header({'IMAGETYP':'BIAS'}))
    yy,xx = np.indices((64,64))
    cube = np.stack([100+2000*np.exp(-((xx-32-i*.1)**2+(yy-32)**2)/5) for i in range(4)])
    source = night/'science'/'target.fits'
    fits.writeto(source, cube)
    result, log = worker({'action':'stack', 'source':str(night if folder_input else source), 'groups':'100',
                         'automatic_calibration': True,
                         'options':{'output_dir':str(tmp_path/'actual'), 'method':method,
                                    'calibration':str(calibration), 'alignment':'core', 'core':{},
                                    'reference_index':0, 'processing':{'bad_pixels':False}}})
    assert result['accepted'] == 4
    assert 'continuing without calibration' in log
    metadata = json.loads((Path(next(iter(result['jobs'].values())))/'data/processing.json').read_text())
    assert metadata['calibration'] is None
    assert not (calibration/'PastraStack_masters').exists()
    with pytest.warns(UserWarning):
        expected = stack(source, output_dir=tmp_path/'expected',
                         method=tuple(method) if isinstance(method,list) else method,
                         reference_index=0, verbose=False)
    np.testing.assert_allclose(fits.getdata(result['images'][0]['path']), expected.all_image.data, equal_nan=True)


def test_preview_bayer_crop_and_frame_navigation(tmp_path):
    cube = np.arange(3*80*80, dtype=float).reshape(3,80,80)
    path = tmp_path/'input.fits'
    fits.writeto(path, cube, fits.Header({'BAYERPAT': 'RGGB'}))
    preview_path = tmp_path/'preview.npy'
    job = {'action': 'preview', 'source': str(path), 'index': 2,
           'preview_path': str(preview_path), 'processing': {'bayer': 'auto', 'crop': [4,5,30,32]}}
    result, _ = worker(job)
    expected = (cube[2,0::2,1::2]+cube[2,1::2,0::2])/2
    np.testing.assert_array_equal(np.load(preview_path), expected[5:32,4:30])
    assert result['index'] == 2 and result['count'] == 3
    job['index'] = 3
    worker(job, expect_success=False)


@pytest.mark.parametrize('subset', [False, True])
def test_folder_manual_anchors_are_scoped_and_progress_is_monotonic(tmp_path, subset):
    from pastrastack.inputs import discover_science
    folder = tmp_path/'observations'
    (folder/'science').mkdir(parents=True)
    yy,xx = np.indices((80,80))
    for name,point in [('A', (30,30)), ('B', (45,45))]:
        cube = np.stack([100+1000*np.exp(-((xx-point[0]-i*.1)**2+(yy-point[1])**2)/5)
                         for i in range(3)])
        fits.writeto(folder/'science'/f'{name}.fits', cube, fits.Header({'OBJECT': name}))
    jobs = discover_science(folder)
    chosen = [list(jobs)[-1]] if subset else None
    selections = {key: {'reference_index': 1, 'anchors': [[30.1,30]] if key.startswith('A_') else [[45.1,45]]}
                  for key in jobs}
    result, log = worker({'action': 'stack', 'source': str(folder), 'groups': '100',
                         'selections': selections,
                         'selected_observations': chosen,
                         'options': {'output_dir': str(tmp_path/'output'), 'method': 'mean',
                                     'alignment': 'core', 'core': {'aperture_radius': 10},
                                     'processing': {'bad_pixels': False}}})
    progress = [json.loads(line[len(PROGRESS_PREFIX):]) for line in log.splitlines() if line.startswith(PROGRESS_PREFIX)]
    values = [item['percent'] for item in progress]
    assert values == sorted(values)
    assert progress[-1]['completed'] == progress[-1]['total'] == (6 if subset else 11)
    assert set(result['jobs']) == set(chosen if subset else jobs)
    assert set(load_jobs(tmp_path/'output')) == set(result['jobs'])
    assert {path.name for path in (tmp_path/'output').iterdir() if path.is_dir()} == set(result['jobs'])
    for name,path in result['jobs'].items():
        meta = json.loads((Path(path)/'data/processing.json').read_text())
        assert meta['reference_index'] == 1
        np.testing.assert_allclose(meta['reference_xy'], selections[name]['anchors'][0], atol=.02)
    preview, _ = worker({'action': 'preview', 'source': str(folder), 'index': 1,
                        'preview_path': str(tmp_path/'preview.npy')})
    assert preview['preview_jobs'] == jobs


@pytest.mark.parametrize('selected', [[], ['missing_observation']])
def test_unavailable_observation_selection_creates_no_outputs(tmp_path, selected):
    from pastrastack.inputs import stack_folder
    folder = tmp_path/'science'
    folder.mkdir()
    fits.writeto(folder/'cube.fits', np.ones((3, 32, 32)))
    output = tmp_path/'output'
    with pytest.raises(ValueError, match='[Ss]elect'):
        stack_folder(folder, {'output_dir': output}, _selected_observations=selected, _append=True)
    assert not output.exists()


def test_selected_rigid_anchors_drive_alignment(tmp_path):
    pytest.importorskip('drizzle')
    from test_alignment import STARS, render, make_matrix
    from pastrastack.registration import transform_points
    matrix = make_matrix(8, (2,-1))
    source = tmp_path/'input.fits'
    fits.writeto(source, np.stack([render(STARS), render(transform_points(STARS, matrix))]))
    # Deliberately omit two of the detected stars from the manual reference set.
    chosen = STARS[:3].tolist()
    result, _ = worker({'action': 'stack', 'source': str(source), 'groups': '100',
                       'selections': {'input': {'reference_index': 0, 'anchors': chosen}},
                       'options': {'output_dir': str(tmp_path/'output'), 'method': ['drizzle',.8,.5],
                                   'alignment': 'rigid', 'core': {'aperture_radius': 10},
                                   'processing': {'bad_pixels': False}}})
    assert result['accepted'] == 2
    np.testing.assert_allclose(result['anchors'], chosen, atol=.05)
    with fits.open(tmp_path/'output/data/ranking.fits') as hdus:
        assert hdus[1].data['n_matched'].tolist() == [3,3]
        np.testing.assert_allclose(hdus[1].data['matrix'][1], np.linalg.inv(matrix), atol=.05)


def test_only_requested_groups_saved_for_every_observation(tmp_path):
    from pastrastack import StackResult
    from test_compact_storage import frames
    source = tmp_path/'science'
    source.mkdir()
    for name in ('one', 'two'):
        fits.writeto(source/f'{name}.fits', frames(20))
    result, log = worker({'action':'stack', 'source':str(source), 'groups':'1,5',
        'options':{'output_dir':str(tmp_path/'saved'), 'method':'mean', 'alignment':'core',
                   'core':{}, 'reference_index':0, 'processing':{'bad_pixels':False}}})
    for path in result['jobs'].values():
        with StackResult.open(path, verbose=False) as saved:
            assert saved.saved_groups == [(0.,1.), (0.,5.)]
            assert not (Path(path)/'data/unaligned.fits').exists()
    progress = [json.loads(line[len(PROGRESS_PREFIX):]) for line in log.splitlines()
                if line.startswith(PROGRESS_PREFIX)]
    assert [p['percent'] for p in progress] == sorted(p['percent'] for p in progress)
    assert progress[-1]['percent'] == 100
    group_events = [p for p in progress if p.get('group')]
    assert {p['group'] for p in group_events} == {'0–1%', '0–5%'}
    assert any('Group 2/2' in p['label'] and '0–5%' in p['label'] for p in group_events)
    assert not any('100% comparison' in p['label'] for p in progress)


def test_folder_labels_follow_source_even_when_results_move(tmp_path):
    import os
    from pastrastack.gui_worker import stack_display_label
    path = tmp_path/'night_1'/'PastraStack_results'/'HIP_28719_SDSSz_a491d066_002'/'data'/'stack_0_5.fits'
    path.parent.mkdir(parents=True)
    metadata = path.parent/'processing.json'
    metadata.write_text(json.dumps({'source': r'D:\test\raw data 3\target.fits'}))
    assert stack_display_label(path, 'Top 5%') == 'raw data 3 / HIP_28719_SDSSz_002 · Top 5%'
    original_stat = metadata.stat()
    metadata.write_text(json.dumps({'source': '<array>', 'source_manifest': {
        'files': [{'path': '/observations/night_2/science/one.fits'}]}}))
    # Reproduce filesystems where rapid successive writes share a timestamp.
    os.utime(metadata, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    assert stack_display_label(path).startswith('night_2 / HIP_28719')
    metadata.write_text('broken')
    assert stack_display_label(path).startswith('night_1 / HIP_28719')
    assert stack_display_label(tmp_path/'other'/'a.fits') == 'other / a.fits'
