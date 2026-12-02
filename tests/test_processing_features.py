"""Adversarial tests of detector correction, input grouping and science rejection."""
import json
import numpy as np
import pytest
from astropy.io import fits
from astropy.stats import sigma_clip
from pastrastack import stack, StackResult, ProcessingConfig
from pastrastack.calibration import _load_calibration
from pastrastack.processing import persistent_bad_pixels, prepare, clipped_combine
from pastrastack.inputs import exposure_source
from test_pipeline import star


def write(path,data,**header):
    fits.writeto(path,np.asarray(data),fits.Header(header));return path


@pytest.mark.parametrize('with_bias',[False,True])
def test_raw_dark_is_subtracted_exactly_once(tmp_path,with_bias):
    bias=write(tmp_path/'bias.fits',np.full((64,64),100.),GAIN=2)
    dark=write(tmp_path/'dark.fits',np.full((64,64),130.),EXPTIME=10.,GAIN=2,TEMP=-20.)
    opts={'dark':dark}
    if with_bias:opts['bias']=bias
    c=_load_calibration(opts,(64,64),fits.Header({'EXPTIME':10.,'GAIN':2,'TEMP':-19.}))
    truth=star()[None]
    np.testing.assert_allclose(c.apply(truth+130),truth,atol=1e-12)


def test_corrected_dark_requires_bias_and_checks_units_time_temperature(tmp_path):
    p=write(tmp_path/'dark.fits',np.full((3,3),3.),EXPTIME=10.,BIASCOR=True,TEMP=-20.,GAIN=2)
    with pytest.raises(ValueError,match='science bias'):
        _load_calibration({'dark':p},(3,3),fits.Header({'EXPTIME':10.}))
    h=fits.Header({'EXPOSURE':10000,'BIASCOR':True});h.comments['EXPOSURE']='[ms] exposure'
    c=_load_calibration({'dark':p},(3,3),h)
    np.testing.assert_array_equal(c.apply(np.full((1,3,3),13.)),10.)
    for changes,match in [({'EXPTIME':20},'exposure'),({'TEMP':0},'temperature'),({'GAIN':3},'mismatch')]:
        header=fits.Header({'EXPTIME':10,'BIASCOR':True,**changes})
        with pytest.raises(ValueError,match=match):_load_calibration({'dark':p},(3,3),header)


def test_automatic_dark_build_snapshot_and_reopen(tmp_path):
    bias=write(tmp_path/'Bias.fits',np.full((5,64,64),100.),IMAGETYP='BIAS')
    dark=write(tmp_path/'Dark.fits',np.full((5,64,64),130.),IMAGETYP='DARK',EXPTIME=10.)
    source=write(tmp_path/'target.fits',np.stack([star(),star(33,32)])+130,EXPTIME=10.)
    with pytest.warns(UserWarning):
        r=stack(source,calibration=tmp_path,output_dir=tmp_path/'out',verbose=False,storage='cached')
    with fits.open(r.output_dir/'data/calibration.fits') as hdus:
        np.testing.assert_array_equal(hdus['DARK'].data,30.)
    assert fits.getheader(r.all_image.path)['DARKCOR']
    source.unlink();bias.unlink();dark.unlink()
    assert StackResult.open(r.output_dir,verbose=False).group['50'].data.shape==r.all_image.data.shape


@pytest.mark.parametrize('pattern',['RGGB','BGGR','GRBG','GBRG'])
def test_green_conversion_all_patterns_and_nan_propagation(pattern):
    data=np.zeros((2,16,20))
    for i,c in enumerate(pattern):data[:,i//2::2,i%2::2]=10 if c=='G' else 1000
    out=prepare(data,fits.Header({'BAYERPAT':pattern}),ProcessingConfig(crop=(1,1,6,7)))
    assert out.shape==(2,6,5)
    np.testing.assert_array_equal(out,10)
    i=pattern.index('G');data[0,i//2,i%2]=np.nan
    assert np.isnan(prepare(data,fits.Header({'BAYERPAT':pattern}),ProcessingConfig())[0,0,0])


def test_persistent_isolated_pixels_are_masked_but_resolved_star_survives():
    rng=np.random.default_rng(4)
    frames=np.stack([star(30+i*.2,32)+rng.normal(0,2,(64,64)) for i in range(25)])
    frames[:,8,9]=9000;frames[:,9,12]=-9000;frames[3,16,15]=90000
    mask=persistent_bad_pixels(lambda ids:frames[ids],np.arange(25),(64,64),ProcessingConfig(),lambda *a:None)
    assert mask[8,9] and mask[9,12] and not mask[16,15]
    assert not mask[20:45,20:45].any()
    assert mask.sum()==2


def test_weighted_clipping_matches_independent_astropy_reference_and_coverage():
    rng=np.random.default_rng(11)
    data=rng.normal(100,2,(30,8,10));data[4,2,3]=1e5;data[8,4,5]=-1e5
    weights=rng.uniform(.2,1,data.shape);weights[:10,0,0]=0
    nums=data*weights
    total,weight,count,rejected=clipped_combine(nums,weights,0,30,5,8,lambda *a:None)
    reference=sigma_clip(np.ma.array(data,mask=weights==0),sigma=5,maxiters=1,axis=0,cenfunc='median',stdfunc='mad_std')
    valid=~reference.mask
    np.testing.assert_allclose(total,np.sum(np.where(valid,nums,0),axis=0))
    np.testing.assert_allclose(weight,np.sum(np.where(valid,weights,0),axis=0))
    np.testing.assert_array_equal(count,valid.sum(0));assert rejected[2,3]==1
    assert rejected[4,5]==1


def test_pixel_mask_and_clipping_persist_for_new_groups(tmp_path):
    frames=np.stack([star() for _ in range(20)])
    frames[:,8,9]=9000;frames[2,12,11]=9000
    with pytest.warns(UserWarning):
        r=stack(frames,output_dir=tmp_path/'run',reference_index=0,
                processing=ProcessingConfig(clip_sigma=5),verbose=False)
    assert r.processing['masked_pixels']==1
    assert np.isnan(r.all_image.data[8,9])
    assert r.all_image.data[12,11]==pytest.approx(100,abs=1e-4)
    assert fits.getdata(r.all_image.path,'REJECTED')[12,11]==1
    reopened=StackResult.open(r.output_dir,verbose=False)
    assert fits.getheader(reopened.group['90'].path)['SIGCLIP']


def test_file_sequence_checks_and_batch_target_separation(tmp_path):
    science=tmp_path/'science';science.mkdir()
    for target in ['M51','M81']:
        for i in range(3):write(science/f'{target}_{i}.fits',star(30+i*.2),OBJECT=target,EXPTIME=10.)
    files=sorted(science.glob('M51*.fits'))
    with exposure_source(files) as (shape,read,h):
        assert shape==(3,64,64);assert read([2,0]).shape==(2,64,64)
    with pytest.raises(ValueError,match='OBJECT'):
        with exposure_source([files[0],next(science.glob('M81*.fits'))]):pass
    with pytest.warns(UserWarning):
        results=stack(tmp_path,output_dir=tmp_path/'results',verbose=False)
    assert len(results)==2
    assert all(len(r.ranked_indices)==3 for r in results.values())
    assert (tmp_path/'results/batch.json').exists()
    assert len(json.loads((next(iter(results.values())).output_dir/'data/input_files.json').read_text()))==3


def test_bayer_calibration_happens_before_green_conversion(tmp_path):
    truth=star();raw=np.repeat(np.repeat(truth,2,0),2,1)[None]
    y,x=np.indices(raw.shape[1:]);flat=1+.2*((x%2)+(y%2));flat/=np.median(flat)
    bias=100+x*.1
    source=write(tmp_path/'raw.fits',raw*flat+bias,BAYERPAT='BGGR')
    b=write(tmp_path/'bias.fits',bias,BAYERPAT='BGGR')
    f=write(tmp_path/'flat.fits',flat,BAYERPAT='BGGR')
    with pytest.warns(UserWarning):
        r=stack(source,calibration={'bias':b,'flat':f},output_dir=tmp_path/'run',verbose=False)
    np.testing.assert_allclose(r.all_image.data,truth,rtol=1e-6)
    assert r.processing['bayer_pattern']=='BGGR'


def test_automatic_dark_corrects_flat_without_separate_bias(tmp_path):
    y,x=np.indices((64,64));response=1+(x-31.5)/128
    write(tmp_path/'Dark.fits',np.full((5,64,64),130.),IMAGETYP='DARK',EXPTIME=10.)
    write(tmp_path/'Flat.fits',np.repeat((1000*response+130)[None],5,axis=0),
          IMAGETYP='FLAT',EXPTIME=10.,FILTER='r')
    source=write(tmp_path/'target.fits',star()[None]*response+130,EXPTIME=10.,FILTER='r')
    with pytest.warns(UserWarning):
        result=stack(source,calibration=tmp_path,output_dir=tmp_path/'run',verbose=False)
    np.testing.assert_allclose(result.all_image.data,star(),rtol=1e-6)
    header=fits.getheader(result.all_image.path)
    assert header['DARKCOR'] and header['BIASCOR'] and header['FLATCOR']
    assert fits.getheader(result.calibration['flat']['path'])['DARKCOR']


def test_supplied_bad_pixel_mask_is_used_and_saved(tmp_path):
    mask=np.zeros((64,64));mask[5,8]=1
    p=write(tmp_path/'mask.fits',mask)
    with pytest.warns(UserWarning):
        r=stack(star()[None],calibration={'bad_pixels':p},output_dir=tmp_path/'run',verbose=False)
    assert np.isnan(r.all_image.data[5,8])
    assert fits.getdata(r.output_dir/'data/calibration.fits','BADPIX')[5,8]==1


def test_folder_builds_dark_once_for_multiple_cubes(tmp_path):
    science=tmp_path/'science';science.mkdir()
    cal=tmp_path/'calibration';cal.mkdir()
    write(cal/'Dark.fits',np.full((5,64,64),130.),IMAGETYP='DARK',EXPTIME=10.)
    for target in ['A','B']:
        write(science/f'{target}.fits',np.stack([star(),star(33,32)])+130,OBJECT=target,EXPTIME=10.)
    with pytest.warns(UserWarning):
        runs=stack(tmp_path,verbose=False)
    assert len(runs)==2
    assert len(list((tmp_path/'PastraStack_masters').glob('MASTERDARK*.fits')))==1
    for r in runs.values():assert r.calibration['dark']


def test_sequence_rejects_different_exposures_and_repeated_paths(tmp_path):
    a=write(tmp_path/'a.fits',star(),EXPTIME=10.)
    b=write(tmp_path/'b.fits',star(),EXPTIME=20.)
    with pytest.raises(ValueError,match='times'):
        with exposure_source([a,b]):pass
    with pytest.raises(ValueError,match='Duplicate'):
        with exposure_source([a,a]):pass


def test_dark_readout_signature_does_not_mix_unknown_science_settings(tmp_path):
    from pastrastack.auto_calibration import _automatic_calibration
    source=write(tmp_path/'target.fits',star()[None],EXPTIME=10.)
    for i in range(2):
        write(tmp_path/f'Dark_{i}.fits',np.full((5,64,64),100.),IMAGETYP='DARK',EXPTIME=10.,HSSPEED=10+i)
    with pytest.raises(ValueError,match='Ambiguous dark'):
        _automatic_calibration(tmp_path,source,(64,64),fits.getheader(source),lambda *a:None)


def test_numerical_validation_report_passes(tmp_path):
    from pastrastack.validation import validate
    report=validate(tmp_path)
    assert report['passed']
    assert (tmp_path/'validation.json').is_file()
