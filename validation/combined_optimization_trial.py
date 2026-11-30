"""Time the two reversible optimizations together, checking exact outputs."""
from pathlib import Path
from time import perf_counter
import argparse,json,tempfile
import numpy as np
from multiframe_reference_trial import config_for
from processing_time_trial import run_pipeline,equality
from background_reuse_experiment import reuse_background_statistics


def main():
    p=argparse.ArgumentParser();p.add_argument('--trial',type=Path,required=True);p.add_argument('--original',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();report={'scenes':{},'conditions':'Sequential warm-cache runs; comparison order alternates between scene/method pairs. No plotting or simulations running.'}
    with tempfile.TemporaryDirectory(dir=a.output,prefix='combined-timing-') as tmp:
        for index,name in enumerate(('original','double_galaxy','ring_filament')):
            root=a.original if name=='original' else a.trial/name/'input'
            source=root/'atmosphere/exposures.fits';cal={k:root/'detector_masters'/(k+'.fits') for k in ('bias','flat','bad_pixels')}
            config=config_for(np.asarray(json.loads((a.trial/name/'report.json').read_text())['anchors']))
            scene={}
            for j,method in enumerate(('mean','drizzle')):
                setting=method if method=='mean' else ('drizzle',.8,.5)
                times={};pixels={}
                order=['baseline','combined'] if (index+j)%2==0 else ['combined','baseline']
                for variant in order:
                    print(name,method,variant,flush=True)
                    if variant=='combined':
                        with reuse_background_statistics():times[variant],pixels[variant]=run_pipeline(source,config,cal,setting,True,tmp)
                    else:times[variant],pixels[variant]=run_pipeline(source,config,cal,setting,False,tmp)
                checks=equality(pixels['baseline'],pixels['combined'])
                scene[method]={'times':times,'bitwise_equivalence':checks,'speedup':times['baseline']['seconds']/times['combined']['seconds']}
                print(' seconds',{k:v['seconds'] for k,v in times.items()},'all exact',all(checks.values()),flush=True)
            report['scenes'][name]=scene
            (a.output/'combined_processing_times.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
