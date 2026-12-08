"""Numerical regression checks for reuse and finite-data fast paths."""
import warnings
from unittest.mock import patch
import numpy as np
import pytest
from pastrastack.processing import _sample_median, clipped_combine


@pytest.mark.parametrize('count', [1,2,7,64,601])
@pytest.mark.parametrize('missing', [0., .1, 1.])
def test_sample_median_matches_nanmedian_without_mutating_input(count, missing):
    rng=np.random.default_rng(92)
    samples=rng.normal(size=(count,7,9))
    samples[rng.random(samples.shape)<missing]=np.nan
    original=samples.copy()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        np.testing.assert_array_equal(_sample_median(samples),np.nanmedian(samples,axis=0))
    np.testing.assert_array_equal(samples,original)


@pytest.mark.parametrize('count', [8,33,610])
def test_clip_results_exactly_match_original_nanmedian_path(count):
    rng=np.random.default_rng(1)
    values=rng.normal(size=(count,9,13));weights=rng.uniform(.01,1,values.shape)
    values[::5,4,7]=1e6;values[:,0,0]=np.nan;weights[:3,1,:]=0
    with patch('pastrastack.processing._sample_median',lambda a:np.nanmedian(a,axis=0)):
        expected=clipped_combine(values,weights,0,count,5,8,lambda *a:None)
    actual=clipped_combine(values,weights,0,count,5,8,lambda *a:None)
    for a,b in zip(actual,expected):np.testing.assert_array_equal(a,b)


def test_owned_read_preparation_does_not_modify_source_cube():
    from astropy.io.fits import Header
    from pastrastack.inputs import exposure_source
    from pastrastack.processing import prepare,ProcessingConfig
    original=np.arange(3*16*16,dtype=float).reshape(3,16,16)
    cube=original.copy()
    with exposure_source(cube) as (_,read,_):
        raw=read([2,0])
        raw[raw>500]=np.nan
        data=prepare(raw,Header(),ProcessingConfig(bayer='none'),_copy=False)
        data[:,0,0]=np.nan
        np.testing.assert_array_equal(cube,original)
    independent=prepare(cube,Header(),ProcessingConfig(bayer='none'))
    independent[:]=0
    np.testing.assert_array_equal(cube,original)


@pytest.mark.parametrize('gib,expected_mib', [(2,128),(8,256),(16,512),(128,512)])
def test_tile_budget_is_bounded(monkeypatch,gib,expected_mib):
    from pastrastack import compact
    monkeypatch.setattr(compact.os,'sysconf',lambda key:4096 if key=='SC_PAGE_SIZE' else gib*1024**3//4096,
                        raising=False)  # Windows does not expose sysconf.
    assert compact._tile_cache_budget()==expected_mib*1024**2


