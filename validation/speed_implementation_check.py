"""Compare optimized production with exact pre-optimization code from Git.

Run from the checkout. Both sides include the signed-radius-8 centroid; the
baseline pipeline is loaded from 7188a12 and uses its original rigid matcher.
"""
import argparse,importlib.util,json,subprocess,sys,tempfile
from contextlib import ExitStack
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pastrastack.alignment as alignment
from legacy_registration import match_rigid as legacy_match
from adaptive_centroid_trial import SCENES,calibrated
from multiframe_reference_trial import config_for
from pastrastack.detection import detect_stars
from pastrastack.alignment import _selected_catalog
import processing_time_trial as benchmark

BASELINE='7188a12'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('trial','original','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    report={'baseline_commit':BASELINE,'conditions':'Sequential warm-cache pairs, alternating order. Original scene has two repetitions; other scenes one. Both use signed radius 8.', 'scenes':{}}
    with tempfile.TemporaryDirectory(dir=a.output,prefix='speed-release-') as temporary:
        path=Path(temporary)/'pipeline_before.py'
        path.write_bytes(subprocess.check_output(['git','show',BASELINE+':src/pastrastack/pipeline.py']))
        spec=importlib.util.spec_from_file_location('pastrastack._speed_baseline_pipeline',path)
        old=importlib.util.module_from_spec(spec);sys.modules[spec.name]=old;spec.loader.exec_module(old)
        for index,name in enumerate(SCENES):
            root=a.original if name=='original' else a.trial/name/'input'
            anchors=np.asarray(json.loads((a.trial/name/'report.json').read_text())['anchors'])
            config=config_for(anchors);config=replace(config,detection=replace(config.detection,centroid_radius=8))
            frames=calibrated(root);catalogues=[detect_stars(f,config.detection) for f in frames];del frames
            reference=_selected_catalog(catalogues[0],config)
            options=dict(min_matches=config.min_matches,tolerance=config.match_tolerance,max_rms=config.max_rms,max_rotation=config.max_rotation_deg)
            for cat in catalogues:
                before=legacy_match(cat,reference,**options);after=alignment.match_rigid(cat,reference,**options)
                for b,c in zip(before,after):np.testing.assert_array_equal(b,c)
            scene={'matcher_exact_all_1000':True,'pipelines':{}}
            cal={k:root/'detector_masters'/(k+'.fits') for k in ('bias','flat','bad_pixels')}
            for j,method in enumerate(('mean','drizzle')):
                runs=[];setting=method if method=='mean' else ('drizzle',.8,.5)
                for repeat in range(2 if index==0 else 1):
                    times={};values={};order=['before','optimized']
                    if (index+j+repeat)%2:order.reverse()
                    for variant in order:
                        print(name,method,repeat+1,variant,flush=True)
                        with ExitStack() as context:
                            if variant=='before':
                                context.enter_context(patch.object(benchmark,'stack',old.stack))
                                context.enter_context(patch.object(alignment,'match_rigid',legacy_match))
                            times[variant],values[variant]=benchmark.run_pipeline(root/'atmosphere/exposures.fits',config,cal,setting,False,temporary)
                    checks=benchmark.equality(values['before'],values['optimized'])
                    assert all(checks.values()),checks
                    assert values['optimized']['accepted'].sum()==1000
                    runs.append({'times':times,'bitwise_equivalence':checks,'accepted':1000})
                    print('seconds',{k:v['seconds'] for k,v in times.items()},'all exact',flush=True)
                scene['pipelines'][method]=runs
            report['scenes'][name]=scene
            (a.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('All production optimization checks passed.',flush=True)


if __name__=='__main__':main()
