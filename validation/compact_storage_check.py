"""Compare storage modes on 12 local Sirius exposures; temporary products are removed.

Run from the repository root. Writes compact-storage-sirius.json with measured
standard-output sizes and timings, plus an explicitly estimated full-cube cache.
"""
import json, tempfile, time, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from pastrastack import stack, StackResult
source = Path('../Test_files/Sirius_B/Sirius_18_09_54.fits').resolve()
report = {'source': source.name, 'source_bytes': source.stat().st_size, 'selection': list(range(12)), 'method': ['drizzle',.8,.5], 'scope': '12 real exposures; full-run disk size is an estimate, not a full-cube reduction', 'timing_note': 'Single sequential runs, cached first; includes full-source checksums for compact. Not a controlled speed benchmark.'}
with tempfile.TemporaryDirectory(prefix='pastra_compact_validation_') as temp:
 results={}
 for storage in ('cached','compact'):
  started=time.perf_counter()
  with warnings.catch_warnings():
   warnings.simplefilter('ignore', UserWarning)
   result=stack(source, output_dir=Path(temp)/storage, method=('drizzle',.8,.5), frame_indices=range(12), storage=storage, verbose=False)
  report[storage]={'seconds':time.perf_counter()-started,'bytes':sum(p.stat().st_size for p in result.output_dir.rglob('*') if p.is_file()), 'accepted':len(result.ranked_indices),'shape':result.all_image.data.shape}
  results[storage]=result
 for group in ('5','100','43'):
  a,b=(result.group[group] for result in results.values())
  for attr in ('data','weight','coverage'):
   np.testing.assert_array_equal(getattr(a,attr),getattr(b,attr))
 report['exact_equal_groups']=['5','100','43']
 pixels=np.prod(report['compact']['shape'])
 with fits.open(source) as hdus: n=hdus[0].header['NAXIS3']
 report['estimated_full_cached_contributions_gib']=int(n*pixels*8)/1024**3
 report['two_standard_fits_pixel_arrays_mib']=int(2*pixels*24)/1024**2
 for result in results.values():result.close()
Path('validation/compact-storage-sirius.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
