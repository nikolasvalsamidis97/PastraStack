"""Time representative raw subsets, retaining arrays for exact A/B comparison."""
import json
from pathlib import Path
import sys
import tempfile
from time import perf_counter
import warnings
import numpy as np
from astropy.io import fits
from pastrastack import stack,ProcessingConfig


def main():
    prefix=Path(sys.argv[1]); sources=list(map(Path,sys.argv[2:]))
    report={};arrays={}
    with tempfile.TemporaryDirectory() as td,warnings.catch_warnings():
        warnings.simplefilter('ignore',UserWarning)
        for source in sources:
            name=source.stem
            with fits.open(source,memmap=False) as hdus:
                ids=np.linspace(0,hdus[0].shape[0]-1,24,dtype=int)
                data=np.stack([hdus[0].section[int(i)] for i in ids])
                fits.writeto(Path(td)/f'{name}.fits',data,hdus[0].header)
            for clip in (False,True):
                key=f'{name}_clip_{clip}'; times=[]
                for repeat in range(2):
                    with tempfile.TemporaryDirectory(dir=td) as dest:
                        started=perf_counter()
                        with stack(Path(td)/f'{name}.fits',output_dir=dest,method=('drizzle',.8,.5),
                                   processing=ProcessingConfig(bad_pixels=True,clip_sigma=5 if clip else None),verbose=False) as result:
                            times.append(perf_counter()-started)
                            for label,im in (('all',result.all_image),('lucky',result.lucky_image)):
                                for field in ('data','weight','coverage'):
                                    arrays[f'{key}_{label}_{field}']=getattr(im,field).copy()
                            for field in ('matrix','quality','accepted','correlation'):
                                arrays[f'{key}_{field}']=np.asarray(result.diagnostics[field]).copy()
                            arrays[f'{key}_ranked']=result.ranked_indices.copy()
                    print(key,repeat,times[-1],flush=True)
                report[key]=dict(seconds=times,input_indices=ids.tolist())
    prefix.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savez(prefix.with_suffix('.npz'),**arrays)


if __name__=='__main__':main()
