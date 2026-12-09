import numpy as np
import pytest
from astropy.io import fits
from pastrastack import AlignmentConfig, ProcessingConfig, StackResult, align, stack
from pastrastack.diagnostics import quality_summary, comparison_summary
from pastrastack.gui_worker import selected_options, run_job


def star(x=32, sigma=1.5):
    y, xx = np.indices((64, 64))
    return 100 + 2000*np.exp(-((xx-x)**2+(y-32)**2)/(2*sigma**2))


def test_none_alignment_needs_no_detection_and_retains_integrity_checks(monkeypatch):
    import pastrastack.alignment as module
    def forbidden(*args, **kwargs):
        raise AssertionError('No alignment must not detect or match stars')
    monkeypatch.setattr(module, 'detect_stars', forbidden)
    frames = np.stack([np.full((32,32), 100.), np.full((32,32), 110.), np.zeros((32,32))])
    result = align(frames, config=AlignmentConfig(model='none'))
    assert result.accepted.tolist() == [True, True, False]
    for d in result.diagnostics[:2]:
        np.testing.assert_array_equal(d.matrix, np.eye(3))
        assert d.n_matched == 0 and np.isnan(d.rms_pixels)
    np.testing.assert_array_equal(result.stack().data, np.full((32,32),105.))


@pytest.mark.parametrize('storage', ['compact','cached'])
def test_no_alignment_keeps_unscored_frames_and_reopens(tmp_path, storage):
    cube = np.stack([star(32,3), star(35,1.5), np.full((64,64),120.)])
    with pytest.warns(UserWarning):
        result = stack(cube, output_dir=tmp_path/storage, config=AlignmentConfig(model='none'),
                       reference_index=0, storage=storage, verbose=False, groups=[100],
                       processing=ProcessingConfig(bad_pixels=False))
    assert result.ranked_indices.tolist() == [1,0,2]
    assert result.diagnostics['accepted'].tolist() == [True,True,True]
    assert np.isnan(np.ma.filled(result.diagnostics['quality'], np.nan)[2])
    np.testing.assert_array_equal(result.diagnostics['matrix'], np.broadcast_to(np.eye(3),(3,3,3)))
    np.testing.assert_allclose(result.all_image.data, cube.mean(axis=0), rtol=1e-7)
    np.testing.assert_allclose(result.lucky_image.data, cube[1], rtol=1e-7)
    with StackResult.open(result.output_dir, verbose=False) as reopened:
        np.testing.assert_allclose(reopened.group['50-100'].data,cube[2],rtol=1e-7)
        info=quality_summary(reopened,'5,100')
        assert info['unranked']==1 and info['rejections']=={}
        assert info['positions']==[]
        assert len(comparison_summary(reopened,info)['images'])==2
    header=fits.getheader(result.all_image.path)
    assert header['ALIGNMOD']=='none' and header['NUNRANK']==1
    assert header['NCOMBINE']==3
    result.close()


def test_no_stars_stacks_without_inventing_lucky_ranking(tmp_path):
    cube=np.full((20,32,32),100.)
    cube += np.arange(20)[:,None,None]
    with pytest.warns(UserWarning):
        result=stack(cube,output_dir=tmp_path/'unranked',config=AlignmentConfig(model='none'),verbose=False, groups=[5,100],
                     processing=ProcessingConfig(bad_pixels=False))
    assert result.quality_method=='unranked'
    assert result.ranked_indices.tolist()==list(range(20))
    assert result._metadata['reference_xy'] is None
    np.testing.assert_allclose(result.all_image.data,cube.mean(axis=0))
    with pytest.raises(ValueError,match='Not enough quality-ranked'):
        result.lucky_image
    info=quality_summary(result,'100')
    assert info['unranked']==20 and info['rejections']=={}
    assert len(comparison_summary(result,info)['images'])==2
    payload=run_job({'action':'open','path':str(result.output_dir),'groups':'5,100'})
    assert payload['anchors']==[]
    assert 'unranked' in payload['images'][0]['title']
    assert 'no alignment' in payload['images'][1]['title']
    result.close()


def test_no_alignment_drizzle_and_manual_anchor_override(tmp_path):
    cube=np.stack([star(32),star(35)])
    config=AlignmentConfig(model='none')
    options=selected_options({'config':config},{'reference_index':0,'anchors':[[32,32],[44,44]]})
    assert options['config'].model=='none'
    with pytest.warns(UserWarning):
        result=stack(cube,output_dir=tmp_path/'drizzle',method=('drizzle',1.,1.),config=config,
                     processing=ProcessingConfig(bad_pixels=False),verbose=False)
    np.testing.assert_allclose(result.all_image.data,cube.mean(axis=0),rtol=1e-6)
    result.close()
