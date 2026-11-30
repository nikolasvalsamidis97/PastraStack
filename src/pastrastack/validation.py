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


def validate_strehl(output_dir):
    """Compare the full estimator to independent aberrated pupil FFTs.

    This tests detector-sampled, finite-aperture estimates. It separately reports
    the optical peak ratio, which need not equal that finite-aperture quantity.
    No on-sky calibration is implied.
    """
    n, radius, size, aperture = 2048, 64, 45, 20
    yy, xx = np.indices((n, n))
    rho2 = ((xx-n//2)**2+(yy-n//2)**2)/radius**2
    rows = []
    for obstruction in (0., .3, .5):
        pupil = (rho2 <= 1) & (rho2 >= obstruction**2)
        intensity = []
        for defocus in (0., .4, .8):
            field = pupil*np.exp(1j*defocus*(2*rho2-1))
            psf = np.abs(np.fft.fftshift(np.fft.fft2(field)))**2
            psf /= psf.sum()
            intensity.append(psf)
        optical = [float(im[n//2, n//2]/intensity[0][n//2, n//2]) for im in intensity]
        for factor in (4, 8):
            sampled = []
            start = n//2-(size//2)*factor-factor//2
            for im in intensity:
                centred = shift(im, (-.5, -.5), order=1, mode='constant')
                sampled.append(centred[start:start+size*factor, start:start+size*factor]
                               .reshape(size, factor, size, factor).sum((1, 3)))
            y, x = np.indices((size, size))
            mask = (x-size//2)**2+(y-size//2)**2 <= aperture**2
            peak_fractions = [float(im.max()/im[mask].sum()) for im in sampled]
            expected = np.asarray(peak_fractions)/peak_fractions[0]
            profile = dict(diameter_m=1., obscuration=obstruction, wavelength_nm=600.,
                           pixel_scale_arcsec=factor*2*radius/n*600e-9*206264.806247)
            cube = np.stack([np.pad(im, 18) for im in sampled])*1e6+100
            with stack(cube, output_dir=Path(output_dir)/f'fft_{obstruction}_{factor}',
                       instrument=profile, config=AlignmentConfig(model='core'), reference_index=0, verbose=False,
                       processing=ProcessingConfig(bad_pixels=False)) as result:
                measured = np.asarray(result.diagnostics['quality'], dtype=float)
                error = float(np.max(np.abs(measured-expected)))
                rows.append(dict(obscuration=obstruction, pixel_width_lambda_over_d=factor*2*radius/n,
                                 defocus_radians=[0., .4, .8], optical_strehl=optical,
                                 expected_finite_aperture_strehl=expected.tolist(),
                                 measured_strehl=measured.tolist(), max_absolute_error=error,
                                 passed=bool(len(result.ranked_indices)==3 and
                                             result.quality_method=='strehl_estimate' and error < .02)))
    return {'cases': rows, 'absolute_error_limit': .02,
            'passed': all(row['passed'] for row in rows),
            'scope': 'Independent noiseless pupil FFTs; no on-sky Strehl calibration'}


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
    with tempfile.TemporaryDirectory() as folder:
        report['checks']['strehl_aberrated_fft'] = validate_strehl(folder)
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
                          'FFT comparisons test monochromatic clear/obscured pupils and defocus, not calibrated absolute on-sky Strehl.',
                          'No photometric calibration, distortion solution or uncertainty propagation is certified.']
    (output/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__=='__main__':
    result=validate(sys.argv[1] if len(sys.argv)>1 else 'pastrastack_validation')
    print(json.dumps(result,indent=2))
    raise SystemExit(0 if result['passed'] else 1)
