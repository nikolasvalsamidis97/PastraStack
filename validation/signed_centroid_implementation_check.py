"""Verify production signed-8 against the frozen experimental implementation."""
import argparse,json,tempfile
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch
import numpy as np
from pastrastack.detection import detect_stars
from legacy_centroid_detection import detect_stars as legacy_detect, DetectionConfig as LegacyConfig
from quality_centroid_trial import refine_catalog
from adaptive_centroid_trial import calibrated, SCENES
from multiframe_reference_trial import config_for
from processing_time_trial import run_pipeline,equality


def prototype(frame,config=None):
    old=legacy_detect(frame,replace(config,centroid_radius=5) if config is not None else LegacyConfig())
    return refine_catalog(frame,old,'signed_8')[0]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('trial','original','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    report={'scenes':{},'comparison':'Frozen c70db43 detector with signed-8 prototype versus production; three 1000-frame cubes.'}
    for scene in SCENES:
        root=a.original if scene=='original' else a.trial/scene/'input'
        anchors=np.asarray(json.loads((a.trial/scene/'report.json').read_text())['anchors'])
        config=config_for(anchors);config=replace(config,detection=replace(config.detection,centroid_radius=8))
        same=True;frames=calibrated(root)
        for frame in frames:
            old=prototype(frame,config.detection);new=detect_stars(frame,config.detection)
            same &= all(np.array_equal(getattr(old,k),getattr(new,k),equal_nan=True) for k in ('xy','flux','background','noise'))
        del frames
        result={'catalogues_bitwise_equal_all_1000':bool(same),'pipelines':{}}
        cal={k:root/'detector_masters'/(k+'.fits') for k in ('bias','flat','bad_pixels')}
        with tempfile.TemporaryDirectory(dir=a.output,prefix='check-') as temporary:
            for method in ('mean','drizzle'):
                setting=method if method=='mean' else ('drizzle',.8,.5)
                print(scene,method,'prototype versus production',flush=True)
                with patch('pastrastack.alignment.detect_stars',prototype),patch('pastrastack.pipeline.detect_stars',prototype):
                    before,b=run_pipeline(root/'atmosphere/exposures.fits',config,cal,setting,False,temporary)
                after,c=run_pipeline(root/'atmosphere/exposures.fits',config,cal,setting,False,temporary)
                checks=equality(b,c)
                result['pipelines'][method]={'equivalence':checks,'prototype_seconds':before['seconds'],
                    'production_seconds':after['seconds'],'accepted':int(c['accepted'].sum())}
                if not same or not all(checks.values()):raise AssertionError('Implementation differs from tested prototype')
        report['scenes'][scene]=result
        (a.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('All 3000 catalogues and six pipeline comparisons exactly equal.',flush=True)


if __name__=='__main__':main()
