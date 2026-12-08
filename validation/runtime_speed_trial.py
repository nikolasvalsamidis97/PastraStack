"""Deterministic timing/equivalence fixture; run against either source checkout.

PYTHONPATH=/path/to/src python validation/runtime_speed_trial.py OUTPUT_PREFIX
Outputs measurements and scientific arrays. Temporary processing files are removed.
UI draws use Agg so identical sizes can be compared independent of desktop state.
"""
import cProfile
import json
from pathlib import Path
import pstats
import sys
import tempfile
from time import perf_counter
import warnings

import numpy as np
from astropy.io import fits
from pastrastack import stack, ProcessingConfig
from pastrastack.drizzling import drizzle_frame
from pastrastack.resampling import output_canvas


def profile(fn):
    p = cProfile.Profile()
    p.enable(); value = fn(); p.disable()
    stats = pstats.Stats(p)
    top = sorted(stats.stats.items(), key=lambda item: item[1][3], reverse=True)[:18]
    return value, [dict(function=f'{k[0]}:{k[1]}:{k[2]}', calls=v[1], seconds=v[3]) for k,v in top]


def main():
    prefix = Path(sys.argv[1]); prefix.parent.mkdir(parents=True, exist_ok=True)
    report, arrays = {}, {}
    rng = np.random.default_rng(42)
    frame = rng.normal(100, 5, (1024, 1024)); frame[1, 2] = np.nan
    matrix = np.eye(3); matrix[:2, 2] = [.37, -.21]
    shape, origin = output_canvas(frame.shape, [matrix], .5)
    def drizzle(): return drizzle_frame(frame, matrix, shape, origin, .5, .8)
    drizzle()
    times = []
    for _ in range(5):
        started = perf_counter(); pair = drizzle(); times.append(perf_counter()-started)
    report['drizzle_1024_seconds'] = times
    arrays['drizzle_values'], arrays['drizzle_weights'] = pair
    _, report['drizzle_profile'] = profile(drizzle)
    yy, xx = np.indices((192,192))
    frames = []
    for i in range(64):
        dx,dy = rng.uniform(-1.5,1.5,2)
        f = rng.normal(100,2,xx.shape)
        for x,y,a in ((92,93,2000),(45,60,900),(140,130,600)):
            f += a*np.exp(-((xx-x-dx)**2+(yy-y-dy)**2)/(2*(1.8+i%4*.1)**2))
        if i%7 == 0: f[130,50] += 300
        frames.append(f)
    with tempfile.TemporaryDirectory() as td, warnings.catch_warnings():
        warnings.simplefilter('ignore', UserWarning)
        source = Path(td)/'source.fits'; fits.writeto(source,np.asarray(frames))
        for method in ('mean','drizzle'):
            for clip in (False,True):
                name = f'{method}_clip_{clip}'
                times = []
                def pipeline():
                    with tempfile.TemporaryDirectory(dir=td) as dest:
                        with stack(source, output_dir=dest, verbose=False,
                                   method=method if method=='mean' else ('drizzle',.8,.5),
                                   processing=ProcessingConfig(bad_pixels=False,clip_sigma=5 if clip else None)) as result:
                            for label, im in (('all',result.all_image),('lucky',result.lucky_image),('30',result.group['30'])):
                                for field in ('data','weight','coverage'):
                                    arrays[f'{name}_{label}_{field}'] = getattr(im,field).copy()
                            for field in ('matrix','quality','accepted'):
                                arrays[f'{name}_{field}'] = np.asarray(result.diagnostics[field]).copy()
                            arrays[f'{name}_ranked'] = result.ranked_indices.copy()
                for _ in range(2):
                    started=perf_counter(); pipeline(); times.append(perf_counter()-started)
                report[name+'_seconds'] = times
                _,report[name+'_profile'] = profile(pipeline)
                print(name,times,flush=True)
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from astropy.visualization import ImageNormalize,AsinhStretch
    from pastrastack.gui_plot_gestures import install_plot_gestures
    from types import SimpleNamespace
    for panels in (1,3):
        fig=Figure(figsize=(14,8),dpi=140,layout='constrained'); canvas=FigureCanvasAgg(fig)
        for i in range(panels):
            ax=fig.add_subplot(1,panels,i+1)
            ax.imshow(frame,origin='lower',norm=ImageNormalize(vmin=85,vmax=115,stretch=AsinhStretch()))
            ax.set(xlabel='Stack x (pixels)',ylabel='Stack y (pixels)',title='Image')
        canvas.draw(); gestures=install_plot_gestures(canvas)
        times=[]
        for i in range(12):
            started=perf_counter()
            gestures.scroll(SimpleNamespace(inaxes=ax,step=1 if i%2 else -1,xdata=500,ydata=500))
            times.append(perf_counter()-started)
        report[f'zoom_{panels}_panels_seconds']=times
        _, report[f'zoom_{panels}_profile']=profile(lambda: gestures.scroll(
            SimpleNamespace(inaxes=ax,step=1,xdata=500,ydata=500)))
    np.savez(prefix.with_suffix('.npz'),**arrays)
    prefix.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Saved',prefix,flush=True)


if __name__=='__main__': main()
