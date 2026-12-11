"""Independent SER fixtures and exact parity with the same pixels in FITS."""
from datetime import datetime
from pathlib import Path
import struct
import numpy as np
import pytest
from astropy.io import fits
from pastrastack import stack, StackResult, ProcessingConfig
from pastrastack.inputs import exposure_source, discover_science
from pastrastack.ser import inspect_ser
from pastrastack.io import read_cube
from pastrastack.gui_preview import preview
from pastrastack.gui_browser import list_directory
from pastrastack.watch import CubeWatcher, complete_science_cube
from test_pipeline import star


def write_ser(path, frames, *, color=0, depth=8, endian=0, ticks=0, timestamps=None):
    n,h,w=frames.shape[:3]
    raw=struct.pack('<14s7I40s40s40sQQ',b'LUCAM-RECORDER',0,color,endian,w,h,depth,n,
                    b'Test observer',b'Test camera',b'Test telescope',0,ticks)
    dtype='u1' if depth<=8 else ('<u2' if endian==0 else '>u2')
    with Path(path).open('wb') as f:
        f.write(raw);f.write(np.asarray(frames,dtype=dtype).tobytes())
        if timestamps is not None:f.write(np.asarray(timestamps,dtype='<u8').tobytes())
    return path


@pytest.mark.parametrize('depth,endian',[(8,0),(8,1),(12,0),(12,1),(16,0),(16,1)])
def test_exact_random_access_and_owned_reads(tmp_path,depth,endian):
    data=(np.arange(5*9*8).reshape(5,9,8)*3)%(2**depth)
    path=write_ser(tmp_path/'sample.SER',data,depth=depth,endian=endian)
    with exposure_source(path) as (shape,read,header):
        assert shape==data.shape
        assert header['SERDEPTH']==depth and header['SRCFMT']=='SER'
        assert read.quantization_step==1
        selected=read([4,0,2,2]);np.testing.assert_array_equal(selected,data[[4,0,2,2]])
        selected[0]=0;np.testing.assert_array_equal(read([4])[0],data[4])
        for bad in ([-1],[5],[1.5]):
            with pytest.raises(ValueError):read(bad)
    # Arrays survive closing the memory map.
    np.testing.assert_array_equal(selected[1],data[0])
    with pytest.raises(ValueError,match='extensions'):
        with exposure_source(path,hdu=1):pass
    a,indices=read_cube(path,[3,1]);np.testing.assert_array_equal(a,data[[3,1]])


@pytest.mark.parametrize('color,pattern',[(8,'RGGB'),(9,'GRBG'),(10,'GBRG'),(11,'BGGR')])
def test_bayer_preview_uses_existing_green_superpixels(tmp_path,color,pattern):
    data=np.arange(3*16*16).reshape(3,16,16)%255
    source=write_ser(tmp_path/'bayer.ser',data,color=color)
    assert inspect_ser(source).header['BAYERPAT']==pattern
    job=dict(source=str(source),index=1,preview_path=str(tmp_path/'preview.npy'))
    result=preview(job)
    green=[data[1,i//2::2,i%2::2] for i,c in enumerate(pattern) if c=='G']
    np.testing.assert_array_equal(np.load(result['path']),(green[0]+green[1])/2)
    assert result['shape']==[8,8] and result['count']==3


@pytest.mark.parametrize('color',[100,101])
def test_rgb_bgr_reads_green_without_averaging_channels(tmp_path,color):
    data=np.zeros((3,8,10,3),np.uint16);data[...,0]=100;data[...,1]=1234;data[...,2]=5000
    path=write_ser(tmp_path/'rgb.ser',data,color=color,depth=16)
    with exposure_source(path) as (shape,read,h):
        assert shape==(3,8,10) and h['SERCHAN']=='GREEN'
        assert 'BAYERPAT' not in h
        np.testing.assert_array_equal(read([2]),data[[2],...,1])


def test_utc_metadata_and_optional_timestamp_trailer(tmp_path):
    elapsed=datetime(2026,3,20,17,9,54)-datetime(1,1,1)
    ticks=(elapsed.days*86400+elapsed.seconds)*10_000_000
    path=write_ser(tmp_path/'time.ser',np.ones((2,8,8)),ticks=ticks,timestamps=[ticks+10_000_000,ticks+20_000_000])
    h=inspect_ser(path).header
    assert h['DATE-OBS']=='2026-03-20T17:09:55.000000'
    assert h['DATE-END']=='2026-03-20T17:09:56.000000'
    assert h['TIMESYS']=='UTC' and h['SERTIMES']
    assert h['INSTRUME']=='Test camera' and h['TELESCOP']=='Test telescope'
    for key in ('EXPTIME','PIXSCALE','RA','DEC'):assert key not in h
    path=write_ser(tmp_path/'unknown.ser',np.ones((2,8,8)))
    assert 'DATE-OBS' not in inspect_ser(path).header


@pytest.mark.parametrize('cut',[1,177,200,178+128+5])
def test_incomplete_files_fail_before_preview_or_stacking(tmp_path,cut):
    path=write_ser(tmp_path/'partial.ser',np.ones((2,8,8)),timestamps=[0,0])
    path.write_bytes(path.read_bytes()[:cut])
    with pytest.raises(ValueError,match='incomplete'):inspect_ser(path)


def test_bad_signature_and_unsupported_layout(tmp_path):
    path=tmp_path/'wrong.ser';path.write_bytes(b'X'*178)
    with pytest.raises(ValueError,match='LUCAM'):inspect_ser(path)
    write_ser(path,np.ones((2,8,8)),color=16)
    with pytest.raises(ValueError,match='colour layout'):inspect_ser(path)


@pytest.mark.parametrize('method',['mean',('drizzle',.8,.5)])
@pytest.mark.parametrize('storage',['compact','cached'])
def test_ser_matches_fits_stack_and_reopened_groups(tmp_path,method,storage):
    cube=np.round(np.stack([star(32+np.sin(i)*.5,32+np.cos(i)*.5,background=5,flux=2000) for i in range(20)])).astype(np.uint8)
    ser=write_ser(tmp_path/'input.ser',cube)
    fits_path=tmp_path/'input.fits';fits.writeto(fits_path,cube)
    options=dict(verbose=False,method=method,storage=storage,reference_index=0,
                 processing=ProcessingConfig(bad_pixels=False,clip_sigma=5),groups=[50])
    with pytest.warns(UserWarning):a=stack(ser,output_dir=tmp_path/'ser_result',**options)
    with pytest.warns(UserWarning):b=stack(fits_path,output_dir=tmp_path/'fits_result',**options)
    np.testing.assert_array_equal(a.ranked_indices,b.ranked_indices)
    np.testing.assert_array_equal(a.diagnostics['matrix'],b.diagnostics['matrix'])
    if storage=='compact':assert a._metadata['source_manifest']['kind']=='ser'
    a.close();a=StackResult.open(tmp_path/'ser_result',verbose=False)
    for group in ('50','75'):
        ai,bi=a.group[group],b.group[group]
        for key in ('data','coverage','weight'):np.testing.assert_array_equal(getattr(ai,key),getattr(bi,key))
        np.testing.assert_array_equal(fits.getdata(ai.path,'REJECTED'),fits.getdata(bi.path,'REJECTED'))
    if storage=='compact':
        assert not list((a.output_dir/'data').glob('*.npy'))
        ser.rename(tmp_path/'moved.ser')
        assert a.group['50'].data.size
        with pytest.raises(FileNotFoundError):a.group['90']
    a.close();b.close()


def test_folder_browser_and_preview_switch_exposures(tmp_path):
    cube=np.stack([star(30),star(34)]).astype(np.uint16)
    ser=write_ser(tmp_path/'recording.ser',cube,depth=16)
    write_ser(tmp_path/'dark.ser',cube,depth=16)
    jobs=discover_science(tmp_path)
    assert list(jobs.values())==[str(ser)]
    assert (str(ser),'SER') in list_directory(tmp_path)
    for i in (0,1):
        result=preview(dict(source=str(ser),index=i,preview_path=str(tmp_path/f'preview{i}.npy')))
        assert result['index']==i and result['count']==2
        np.testing.assert_array_equal(np.load(result['path']),cube[i])
    with pytest.raises(ValueError,match='parent folder'):
        with exposure_source([str(ser)]):pass


def test_watcher_waits_for_complete_ser(tmp_path):
    clock=[0.];watcher=CubeWatcher(tmp_path,tmp_path/'results',quiet_seconds=1,clock=lambda:clock[0])
    p=write_ser(tmp_path/'new.ser',np.ones((2,8,8)))
    full=p.read_bytes();p.write_bytes(full[:200])
    assert watcher.poll()[0]==[]
    clock[0]=2;assert watcher.poll()[0]==[]
    p.write_bytes(full);clock[0]=3;assert watcher.poll()[0]==[]
    clock[0]=5;assert watcher.poll()[0]==[str(p)]
    assert complete_science_cube(p)
