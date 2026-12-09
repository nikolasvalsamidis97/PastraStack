"""Protect low-count structure without disabling real transient rejection."""
from types import SimpleNamespace
import numpy as np
import pytest
from astropy.io import fits
from pastrastack import stack, StackResult, AlignmentConfig, ProcessingConfig
from pastrastack.processing import clipped_combine, _calibrated_quantization_step
from pastrastack.inputs import exposure_source
from test_pipeline import star


def test_quantized_background_and_faint_signal_survive_but_spikes_do_not():
    rng=np.random.default_rng(20261209)
    y,x=np.indices((40,40))
    # A sub-count faint source over a quantized sky. Test against the actual
    # sampled mean: rounding itself is not an unbiased detector model.
    scene=1.25+.3*np.exp(-((x-20)**2+(y-20)**2)/18)
    clean=np.round(scene+rng.normal(0,.35,(246,40,40)))
    values=clean.copy(); values[5,10,10]+=100; values[8,30,30]-=100
    weights=rng.uniform(.25,1,values.shape)
    weights[:12,0,0]=0
    values[3,0,1]=np.nan
    total,weight,count,rejected=clipped_combine(values*weights,weights,0,246,5,8,
                                               lambda *a:None,quantization_step=1)
    keep=(weights>0)&np.isfinite(values)
    keep[5,10,10]=False;keep[8,30,30]=False
    np.testing.assert_array_equal(rejected[10,10],1)
    assert rejected.sum()==2
    np.testing.assert_allclose(total/weight,np.sum(np.where(keep,clean*weights,0),axis=0)/np.sum(np.where(keep,weights,0),axis=0))
    np.testing.assert_array_equal(count,keep.sum(axis=0))


def test_quantization_floor_does_not_change_broad_continuous_noise():
    rng=np.random.default_rng(8)
    values=rng.normal(100,10,(100,12,12)); values[5,5,5]+=1000
    weights=np.ones_like(values)
    old=clipped_combine(values,weights,0,100,5,8,lambda *a:None)
    new=clipped_combine(values,weights,0,100,5,8,lambda *a:None,quantization_step=1)
    for a,b in zip(old,new):np.testing.assert_array_equal(a,b)


def test_input_encoding_scaled_fits_arrays_and_mixed_sequence(tmp_path):
    h=fits.PrimaryHDU(np.arange(32,dtype=np.int16).reshape(2,4,4))
    h.header['BSCALE']=.25;h.header['BZERO']=10.
    path=tmp_path/'scaled.fits';h.writeto(path)
    with exposure_source(path) as (_,read,_):
        assert read.quantization_step==.25
        np.testing.assert_array_equal(read([0])[0],np.arange(16).reshape(4,4)*.25+10)
        assert read.quantization_step==.25
    for dtype,step in [(np.uint8,1),(np.int16,1),(float,0)]:
        with exposure_source(np.ones((8,4,4),dtype=dtype)) as (_,read,_):
            assert read.quantization_step==step
    paths=[]
    for i,step in enumerate((.25,2.)):
        h=fits.PrimaryHDU(np.ones((4,4),dtype=np.int16));h.header['BSCALE']=step
        p=tmp_path/f'{i}.fits';h.writeto(p);paths.append(p)
    with exposure_source(paths) as (_,read,_):assert read.quantization_step==2.


def test_flat_field_amplification_uses_only_valid_pixels():
    masters=SimpleNamespace(flat=np.array([[.5,2],[0.,np.nan]]),invalid=np.array([[False,False],[True,True]]))
    assert _calibrated_quantization_step(.25,masters)==.5
    assert _calibrated_quantization_step(0,masters)==0
    assert _calibrated_quantization_step(1,None)==1


@pytest.mark.parametrize('method,scale',[('mean',1.),(('drizzle',.8,.5),.5)])
def test_floor_persists_and_compact_equals_cached(tmp_path,method,scale):
    rng=np.random.default_rng(15)
    cube=np.round(star(background=1,flux=2000)[None]+rng.normal(0,.35,(30,64,64))).clip(0,255).astype(np.uint8)
    cube[5,10,10]=250
    opts=dict(method=method,config=AlignmentConfig(model='none'),reference_index=0,
              verbose=False,processing=ProcessingConfig(bad_pixels=False,clip_sigma=5))
    results=[]
    for storage in ('compact','cached'):
        with pytest.warns(UserWarning):
            r=stack(cube,output_dir=tmp_path/storage,storage=storage,**opts)
        r.close()
        r=StackResult.open(tmp_path/storage,verbose=False)
        assert r.processing['quantization_step']==scale**2
        image=r.group['100']
        assert fits.getheader(image.path)['CLIPQ']==scale**2
        results.append(image)
        r.close()
    for attr in ('data','coverage','weight'):
        np.testing.assert_array_equal(getattr(results[0],attr),getattr(results[1],attr))
    rejection=fits.getdata(results[0].path,'REJECTED')
    assert rejection.max()==1
    assert rejection.sum()>0
