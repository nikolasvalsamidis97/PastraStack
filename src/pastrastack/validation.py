"""Reproducible numerical acceptance checks, independent of downloaded observations.

Run: python -m pastrastack.validation /path/to/new/report_folder
This is not certification against an observatory's reference reduction.
"""
from pathlib import Path
import json
import sys
import tempfile
import warnings
import platform
import numpy as np
from scipy.ndimage import shift
from astropy.stats import sigma_clip
from . import stack, AlignmentConfig, CoreConfig, DetectionConfig, ProcessingConfig
from .processing import clipped_combine
from .psf import _annular_psf
from .core import ideal_peak_fraction


def validate(output_dir):
    output=Path(output_dir);output.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(843)
    points=np.array([[25,25],[80,28],[41,78],[95,90],[76,58]],float)
    fluxes=np.array([10000,8000,14000,6000,9000.])
    yy,xx=np.indices((128,128));frames=[];truth=[]
    for i in range(16):
        angle=np.radians(i*.17);c,s=np.cos(angle),np.sin(angle)
        m=np.eye(3);m[:2,:2]=[[c,-s],[s,c]]
        m[:2,2]=np.array([63.5,63.5])-m[:2,:2]@[63.5,63.5]+[i*.13,-i*.19]
        xy=points@m[:2,:2].T+m[:2,2];data=np.full((128,128),100.)
        for (x,y),flux in zip(xy,fluxes):
            data+=flux/(2*np.pi*1.7**2)*np.exp(-((xx-x)**2+(yy-y)**2)/(2*1.7**2))
        frames.append(data+rng.normal(0,.1,data.shape));truth.append(m)
    frames=np.stack(frames)
    config=AlignmentConfig(model='rigid',detection=DetectionConfig(smoothing_sigma=1.2,min_separation=9,centroid_radius=6),
                           core=CoreConfig(reference_xy=(41,78),aperture_radius=12))
    report={'scope':'Numerical regression benchmark; not an instrument certification',
            'python':platform.python_version(),'numpy':np.__version__,'checks':{}}
    with tempfile.TemporaryDirectory() as folder:
        for method in ['mean',('drizzle',.8,.5)]:
            name=method if isinstance(method,str) else method[0]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',UserWarning)
                result=stack(frames,output_dir=Path(folder)/name,method=method,config=config,
                             reference_index=0,verbose=False,processing=ProcessingConfig(clip_sigma=None))
            with result:
                errors=[]
                for row in result.diagnostics:
                    i=int(row['frame_index']);fitted=np.asarray(row['matrix']).reshape(3,3)
                    restored=np.c_[points,np.ones(len(points))]@(fitted@truth[i]).T
                    errors.extend(np.linalg.norm(restored[:,:2]-points,axis=1))
                im=result.all_image;oy,ox=np.indices(im.data.shape)
                x=im.origin_xy[0]+ox*im.pixel_scale;y=im.origin_xy[1]+oy*im.pixel_scale
                flux_errors=[]
                for (cx,cy),flux in zip(points,fluxes):
                    aperture=(x-cx)**2+(y-cy)**2<12**2
                    measured=np.nansum(im.data[aperture]-100*im.pixel_scale**2)
                    flux_errors.append(abs(measured/flux-1))
                report['checks'][name]={'accepted':len(result.ranked_indices),
                        'max_alignment_error_input_pixels':float(max(errors)),
                        'max_aperture_flux_relative_error':float(max(flux_errors)),
                        'passed':bool(len(result.ranked_indices)==16 and max(errors)<.1 and max(flux_errors)<.02)}
    # Independent pupil-FFT image versus the package's annular Bessel model.
    n=2048;radius=64;gy,gx=np.indices((n,n));pupil=(gx-n//2)**2+(gy-n//2)**2<=radius**2
    intensity=np.abs(np.fft.fftshift(np.fft.fft2(pupil)))**2
    intensity/=intensity.sum()
    intensity=shift(intensity,(-.5,-.5),order=1,mode='constant')
    size=45;factor=4;start=n//2-(size//2)*factor-factor//2
    fft_psf=intensity[start:start+size*factor,start:start+size*factor].reshape(size,factor,size,factor).sum((1,3))
    params={'diameter_m':1.,'obscuration':0.,'wavelength_nm':600.,'pixel_scale_arcsec':.25*600e-9*206264.806247}
    analytic,_=_annular_psf(params,20)
    relative=abs(ideal_peak_fraction(fft_psf,20)/ideal_peak_fraction(analytic,20)-1)
    report['checks']['psf_fft_reference']={'relative_peak_fraction_difference':float(relative),
                                         'passed':relative<.02}
    # Verify science rejection against Astropy rather than against our own mask.
    samples=rng.normal(100,2,(40,10,10));samples[4,3,3]=1e5
    weights=rng.uniform(.2,1,samples.shape)
    total,weight,_,_=clipped_combine(samples*weights,weights,0,40,5,8,lambda *a:None)
    reference=sigma_clip(samples,sigma=5,maxiters=1,axis=0,cenfunc='median',stdfunc='mad_std')
    keep=~reference.mask
    expected=np.sum(np.where(keep,samples*weights,0),axis=0)/np.sum(np.where(keep,weights,0),axis=0)
    error=float(np.max(np.abs(total/weight-expected)))
    report['checks']['astropy_clipping_reference']={'max_absolute_difference':error,'passed':error<1e-10}
    report['passed']=all(check['passed'] for check in report['checks'].values())
    report['limitations']=['No external AstraLux reduction of the same raw data was available.',
                          'FFT comparison tests an unobscured monochromatic pupil, not calibrated absolute on-sky Strehl.',
                          'No photometric calibration, distortion solution or uncertainty propagation is certified.']
    (output/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__=='__main__':
    result=validate(sys.argv[1] if len(sys.argv)>1 else 'pastrastack_validation')
    print(json.dumps(result,indent=2))
    raise SystemExit(0 if result['passed'] else 1)
