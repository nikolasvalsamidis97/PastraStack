import sys,json,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from astropy.io import fits
from pastrastack.alignment import _align_frames,AlignmentConfig
from pastrastack.core import CoreConfig
import numpy as np
parser=argparse.ArgumentParser(description='Compare core search radii using a saved GJ 2060 baseline.')
parser.add_argument('--baseline-dir',type=Path,required=True)
base=parser.parse_args().baseline_dir
rows=[]
for folder in sorted(base.glob('GJ*')):
 m=json.loads((folder/'data/processing.json').read_text());data=fits.getdata(m['source']).astype(float);bad=fits.getdata(folder/'data/bad_pixels.fits').astype(bool)
 data[:,bad]=np.nan;x,y=np.rint(m['reference_xy']).astype(int);data=data[:,y-36:y+37,x-36:x+37];bad=bad[y-36:y+37,x-36:x+37]
 allshifts={};entry={'cube':folder.name,'radii':{}}
 for radius in (8,4,3):
  config=AlignmentConfig(model='core',core=CoreConfig(search_radius=radius,_quality_bad_pixels=bad))
  try:
   aligned=_align_frames(data,np.arange(len(data)),m['reference_index'],config,[None]*len(data))
   shifts=np.array([d.shift_xy for d in aligned.diagnostics]);allshifts[radius]=shifts
   accepted=np.isfinite(shifts).all(axis=1);entry['radii'][radius]={'accepted':int(accepted.sum())}
   if radius!=8:
    common=accepted&np.isfinite(allshifts[8]).all(axis=1);delta=np.linalg.norm(shifts[common]-allshifts[8][common],axis=1)
    entry['radii'][radius].update(max_difference_px=float(delta.max()),median_difference_px=float(np.median(delta)))
  except ValueError as exc:entry['radii'][radius]={'error':str(exc)}
 print(entry,flush=True);rows.append(entry)
(Path(__file__).resolve().parent/'close-binary-search-radius-report.json').write_text(json.dumps(rows,indent=2)+'\n')
