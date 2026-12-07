"""Independent, pixel-integrated PSFs: compare fixed and fitted common widths.

Run from the repository root. No input files are changed. Writes numerical JSON
and CSV reports, plus an optional comparison plot; real data have no external astrometric truth.
"""
from pathlib import Path
import csv
import json
import time
import platform
import numpy as np
from astropy.io import fits
from pastrastack.binary_psf import fit_binary


def profile(dx, dy, kind):
    def gaussian(x, y, sx, sy):
        return np.exp(-.5*((x/sx)**2+(y/sy)**2))/(2*np.pi*sx*sy)
    if kind == 'moffat':
        a, b, beta = 2.8, 3.3, 3.5
        return (beta-1)/(np.pi*a*b)*(1+(dx/a)**2+(dy/b)**2)**-beta
    if kind == 'core_halo':
        return .8*gaussian(dx,dy,1.35,1.7)+.2*gaussian(dx,dy,4.5,5.)
    return .92*gaussian(dx,dy,1.5,1.9)+.08*gaussian(dx-1.4,dy+.6,3.,3.4)


def integrated(shape, xy, kind, width):
    y,x=np.indices(shape,dtype=float)
    result=np.zeros(shape)
    # Direct quadrature of analytic profiles, independent of fit interpolation.
    for dy in (np.arange(5)+.5)/5-.5:
        for dx in (np.arange(5)+.5)/5-.5:
            result += profile((x+dx-xy[0])/width,(y+dy-xy[1])/width,kind)/width**2/25
    return result


def scene(kind, width, separation, seed):
    rng=np.random.default_rng(seed)
    xy=np.array([[54.35,57.62],[54.35+separation*.9,57.62+separation*np.sqrt(.19)]])
    ref=np.array([32.23,31.65])
    data=80.+80000*integrated((120,120),xy[0],kind,width)+28000*integrated((120,120),xy[1],kind,width)
    psf=80.+400000*integrated((65,65),ref,kind,1.)
    data=rng.poisson(data).astype(float)+rng.normal(0,3,data.shape)
    psf=rng.poisson(psf).astype(float)+rng.normal(0,3,psf.shape)
    return data,psf,xy,ref


def run(plot=False):
    rows=[]
    # Warm scipy/FFT imports before timed fits.
    data,psf,xy,ref=scene('elliptical',1.,6.,0)
    fit_binary(data,xy+.2,ref,psf_image=psf,radius=20)
    for kind in ('elliptical','moffat','core_halo'):
        for width in (.8,1.,1.2,1.4):
            for separation in (3.5,7.):
                for seed in range(3):
                    data,psf,xy,ref=scene(kind,width,separation,seed)
                    for enabled in (False,True):
                        t=time.perf_counter()
                        row=dict(profile=kind,true_width=width,true_separation=separation,seed=seed,fit_width=enabled)
                        try:
                            result=fit_binary(data,xy+[.3,-.25],ref,psf_image=psf,radius=20,fit_psf_width=enabled)
                            ratio=result.amplitudes[1]/result.amplitudes[0]
                            row.update(status='ok',rms=result.rms,seconds=time.perf_counter()-t,
                                       separation_error=float(abs(np.linalg.norm(np.diff(result.positions,axis=0))-separation)),
                                       ratio_error=float(abs(ratio-.35)),width=result.psf_width_scale,
                                       width_std=result.psf_width_scale_std,evaluations=result.evaluations)
                        except ValueError as exc:
                            row.update(status=str(exc),seconds=time.perf_counter()-t)
                        rows.append(row)
    summary=[]
    for matched in (True,False):
        for enabled in (False,True):
            selected=[r for r in rows if (r['true_width']==1.)==matched and r['fit_width']==enabled]
            good=[r for r in selected if r['status']=='ok']
            summary.append(dict(reference='matched' if matched else 'mismatched',fit_width=enabled,
                successful=len(good),total=len(selected),**{k:float(np.median([r[k] for r in good]))
                for k in ('rms','seconds','separation_error','ratio_error')}))
    real=[]
    real_fits=[]
    base=Path('../Test_files')
    target=base/'GJ3305_2012-11-25/PastraStack_results/GJ3305_ad7adf33_003/data/stack_0_5.fits'
    reference=base/'PSF_reference_HD49245/HD49245_reference_psf.fits'
    if target.exists() and reference.exists():
        from pastrastack.astrometry import centroid
        data=fits.getdata(target); psf=fits.getdata(reference)
        point=centroid(psf,(24.,24.)); ref=(point['x'],point['y'])
        for enabled in (False,True):
            runs=[]
            for repeat in range(3):
                t=time.perf_counter()
                try:
                    r=fit_binary(data,[[370.99,384.84],[377.41,363.59]],ref,psf_image=psf,
                                 radius=20,fit_psf_width=enabled)
                    runs.append(time.perf_counter()-t)
                except ValueError as exc:
                    real.append(dict(fit_width=enabled,status=str(exc))); break
            else:
                real_fits.append(r)
                real.append(dict(fit_width=enabled,status='ok',rms=r.rms,seconds=float(np.median(runs)),
                    width=r.psf_width_scale,width_std=r.psf_width_scale_std,
                    separation_pixel=float(np.linalg.norm(np.diff(r.positions,axis=0))),
                    brightness_ratio=float(r.amplitudes[1]/r.amplitudes[0]),positions=r.positions.tolist()))
    report=dict(date='2026-12-07',platform=platform.platform(),summary=summary,real=real,rows=rows,
                limitations=['Analytic synthetic profiles only; empirical PSF width dilation also scales the pixel response.',
                             'Real GJ3305 comparison has no independent reference truth; lower residual is not proof of accurate parameters.',
                             'A scalar width cannot correct a different asymmetric shape, saturation, filter or sampling.'])
    path=Path(__file__).with_name('psf-width-report.json'); path.write_text(json.dumps(report,indent=2)+'\n')
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with path.with_suffix('.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    if plot and len(real_fits) == 2:
        comparison_plot(real_fits)
    print(json.dumps(dict(summary=summary,real=real),indent=2))


def comparison_plot(results):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from astropy.visualization import ImageNormalize, AsinhStretch
    fig,axs=plt.subplots(1,3,figsize=(11,6),layout='constrained')
    d=results[0].data
    axs[0].imshow(d,origin='lower',cmap='gray',norm=ImageNormalize(vmin=np.percentile(d,5),vmax=np.percentile(d,99.9),stretch=AsinhStretch()))
    axs[0].set_title('GJ3305 fit data\nHigh-pass FWHM 10 pixels')
    lim=max(np.percentile(abs(r.residual),99) for r in results)
    for ax,r,title in zip(axs[1:],results,['Fixed reference width','Fitted shared width']):
        im=ax.imshow(r.residual,origin='lower',cmap='RdBu_r',vmin=-lim,vmax=lim)
        ax.set_title(f'{title}: {r.psf_width_scale:.3f}×\nResidual RMS {r.rms:.2f}')
    for ax in axs:
        ax.set_xlabel('Cutout x (pixels)')
    axs[0].set_ylabel('Cutout y (pixels)')
    fig.colorbar(im,ax=list(axs[1:]),label='Residual counts (same scale) ',shrink=.6)
    fig.suptitle('Shared PSF width: real-data comparison\nLower residuals do not independently validate separation or brightness ratio.',fontsize=12)
    fig.savefig('validation/psf-width-gj3305.png',dpi=180)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot',action='store_true',help='Also save the GJ3305 residual comparison PNG.')
    run(plot=parser.parse_args().plot)
