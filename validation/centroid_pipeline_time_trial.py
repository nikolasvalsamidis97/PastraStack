"""Exercise the wide-centroid prototype through stack(), without source edits."""
import argparse,json,tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
from pastrastack.detection import detect_stars
from quality_centroid_trial import refine_catalog
from multiframe_reference_trial import config_for
from processing_time_trial import run_pipeline


def main():
    p=argparse.ArgumentParser();p.add_argument('--trial',type=Path,required=True);p.add_argument('--original',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();report={'scenes':{},'conditions':'Warm-cache single samples; candidate monkeypatch is process-local and always restored.'}
    def wide_detection(frame,config=None):return refine_catalog(frame,detect_stars(frame,config),'signed_8')[0]
    with tempfile.TemporaryDirectory(dir=a.output,prefix='centroid-timing-') as tmp:
        for name in ('original','double_galaxy','ring_filament'):
            root=a.original if name=='original' else a.trial/name/'input'
            source=root/'atmosphere/exposures.fits';cal={k:root/'detector_masters'/(k+'.fits') for k in ('bias','flat','bad_pixels')}
            config=config_for(np.asarray(json.loads((a.trial/name/'report.json').read_text())['anchors']))
            scene={}
            for method in ('mean','drizzle'):
                setting=method if method=='mean' else ('drizzle',.8,.5)
                print(name,method,'baseline + signed-8',flush=True)
                baseline,b=run_pipeline(source,config,cal,setting,False,tmp)
                with patch('pastrastack.alignment.detect_stars',wide_detection),patch('pastrastack.pipeline.detect_stars',wide_detection):
                    timing,v=run_pipeline(source,config,cal,setting,False,tmp)
                scene[method]={'baseline':baseline,'signed_8':timing,
                    'same_accepted':bool(np.array_equal(b['accepted'],v['accepted'])),
                    'same_ranking':bool(np.array_equal(b['ranked'],v['ranked']))}
                print('  seconds',baseline['seconds'],timing['seconds'],'rank same',scene[method]['same_ranking'],flush=True)
            report['scenes'][name]=scene
            (a.output/'centroid_pipeline_times.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
