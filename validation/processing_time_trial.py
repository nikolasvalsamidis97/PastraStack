"""Sequential warm-cache timing and equivalence checks, validation only."""
import argparse
from pathlib import Path
from time import perf_counter
from contextlib import nullcontext
from unittest.mock import patch
import tempfile
import warnings
import cProfile,pstats
import json,platform,importlib.metadata
import numpy as np
from astropy.io import fits
from pastrastack import stack,ProcessingConfig
from pastrastack._progress import _listener
from pastrastack.detection import detect_stars
from pastrastack.alignment import _selected_catalog
from pastrastack.registration import match_rigid
from multiframe_reference_trial import config_for
from registration_memo_experiment import match_rigid_memo


def run_pipeline(source,config,calibration,method,optimized,temp_root):
    timings={};last=[None,None]
    def listener(stage,done,total):
        now=perf_counter()
        if last[0] is not None:timings[last[0]]=timings.get(last[0],0.)+now-last[1]
        last[:]=[stage,now]
    with tempfile.TemporaryDirectory(dir=temp_root,prefix='pipeline-') as td:
        context=patch('pastrastack.alignment.match_rigid',match_rigid_memo) if optimized else nullcontext()
        with context,warnings.catch_warnings():
            warnings.simplefilter('ignore',UserWarning)
            token=_listener.set(listener)
            start=perf_counter()
            try:
                result=stack(source,output_dir=td,method=method,config=config,reference_index=0,
                             calibration=calibration,processing=ProcessingConfig(bad_pixels=False,clip_sigma=None,bayer='none'),verbose=False)
            finally:_listener.reset(token)
            elapsed=perf_counter()-start
        with result:
            all_image=result.all_image;lucky=result.lucky_image
            values={'ranked':result.ranked_indices.copy(),'accepted':np.asarray(result.diagnostics['accepted']),
                    'matrices':np.asarray(result.diagnostics['matrix']).copy(),
                    'all':all_image.data.copy(),'lucky':lucky.data.copy(),
                    'origin':np.asarray(all_image.origin_xy),'weight':all_image.weight.copy(),
                    'coverage':all_image.coverage.copy(),'lucky_weight':lucky.weight.copy(),
                    **{field:np.asarray(result.diagnostics[field]).copy()
                       for field in ('quality','core_snr','peak_ratio','peak','flux','background')}}
        return {'seconds':elapsed,'stages_seconds':timings},values


def equality(before,after):
    return {k:bool(np.array_equal(before[k],after[k],equal_nan=True)) for k in before}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trial',type=Path,required=True);p.add_argument('--original',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();out=a.output;out.mkdir(parents=True,exist_ok=True)
    report={'machine':platform.platform(),'processor':platform.processor(),'python':platform.python_version(),
            'versions':{n:importlib.metadata.version(n) for n in ('pastrastack','numpy','scipy','astropy','drizzle')},
            'conditions':'Sequential warm OS file cache; plotting, simulation and setup excluded. Default batch size 32. Temporary aligned caches are written and then deleted. No concurrent benchmark jobs.',
            'scenes':{}}
    with tempfile.TemporaryDirectory(dir=out,prefix='timing-cache-') as temporary:
        for name in ('original','double_galaxy','ring_filament'):
            sr=json.loads((a.trial/name/'report.json').read_text());config=config_for(np.asarray(sr['anchors']))
            root=a.original if name=='original' else a.trial/name/'input'
            source=root/'atmosphere/exposures.fits'
            cal={k:root/'detector_masters'/(k+'.fits') for k in ('bias','flat','bad_pixels')}
            raw=fits.getdata(source,memmap=False).astype(float)
            flat=fits.getdata(cal['flat']).astype(float);flat/=np.median(flat)
            raw=(raw-fits.getdata(cal['bias']))/flat;raw[:,fits.getdata(cal['bad_pixels']).astype(bool)]=np.nan
            start=perf_counter();catalogs=[detect_stars(f,config.detection) for f in raw];detection=perf_counter()-start
            del raw
            reference=_selected_catalog(catalogs[0],config)
            options=dict(min_matches=config.min_matches,tolerance=config.match_tolerance,max_rms=config.max_rms,max_rotation=config.max_rotation_deg)
            results=[];matching_times={};equivalent=True
            for label,fn in [('baseline',match_rigid),('memoized',match_rigid_memo)]:
                started=perf_counter();values=[]
                for cat in catalogs:
                    try:
                        m,si,ri,rms=fn(cat,reference,**options);values.append((m,si,ri,rms))
                    except ValueError:values.append(None)
                matching_times[label]=perf_counter()-started;results.append(values)
            for b,c in zip(*results):
                if b is None or c is None:equivalent&=b is None and c is None
                else:equivalent&=all(np.array_equal(x,y) for x,y in zip(b,c))
            # Alternate ordering over repeats on an evenly spaced 100-frame sample.
            micro={'baseline':[],'memoized':[]};subset=catalogs[::10]
            for repeat in range(4):
                order=[('baseline',match_rigid),('memoized',match_rigid_memo)]
                if repeat%2:order.reverse()
                for label,fn in order:
                    start=perf_counter()
                    for cat in subset:
                        try:fn(cat,reference,**options)
                        except ValueError:pass
                    micro[label].append(perf_counter()-start)
            scene={'source_detection_1000_seconds':detection,'matching_1000_seconds':matching_times,
                   'matching_bitwise_equivalent_all_1000':bool(equivalent),'matching_microbenchmark_100_frames_seconds':micro,'pipelines':{}}
            print(name,'matcher times',matching_times,'exact',equivalent,flush=True)
            for method in ('mean','drizzle'):
                setting=method if method=='mean' else ('drizzle',.8,.5)
                runs=[]
                for repeat in range(2 if name=='original' else 1):
                    measured={};pixels={}
                    order=[False,True] if repeat%2==0 else [True,False]
                    for optimized in order:
                        label='memoized' if optimized else 'baseline'
                        print(name,method,label,'run',repeat+1,flush=True)
                        measured[label],pixels[label]=run_pipeline(source,config,cal,setting,optimized,temporary)
                    checks=equality(pixels['baseline'],pixels['memoized'])
                    runs.append({'times':measured,'bitwise_equivalence':checks})
                    print('  seconds',{k:v['seconds'] for k,v in measured.items()},'all exact',all(checks.values()),flush=True)
                scene['pipelines'][method]=runs
            report['scenes'][name]=scene
            (out/'processing_times.json').write_text(json.dumps(report,indent=2)+'\n')
        # Profile separately: its wall time is deliberately excluded from timings.
        root=a.original;source=root/'atmosphere/exposures.fits'
        config=config_for(np.asarray(json.loads((a.trial/'original/report.json').read_text())['anchors']))
        cal={k:root/'detector_masters'/(k+'.fits') for k in ('bias','flat','bad_pixels')}
        profiler=cProfile.Profile();profiler.enable()
        run_pipeline(source,config,cal,'mean',False,temporary)
        profiler.disable();profiler.dump_stats(str(out/'baseline_mean.prof'))
        stats=pstats.Stats(profiler)
        top=sorted(stats.stats.items(),key=lambda item:item[1][3],reverse=True)[:35]
        report['profile_top_cumulative']=[{'function':f'{key[0]}:{key[1]}:{key[2]}','calls':v[1],'self_seconds':v[2],'cumulative_seconds':v[3]} for key,v in top]
        (out/'processing_times.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Processing-time trial complete.',flush=True)


if __name__=='__main__':main()
