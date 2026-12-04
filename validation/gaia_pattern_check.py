"""Compare geometric matches on saved M51/Alopeke stacks against a794b11.

Run from the repository root. Reads science pixels, uses the Gaia query cache,
and writes only the JSON report. Local test data are not included in Git.
Times include matching/fitting, not catalogue downloads. This is a regression
check, not independent validation of the astrometric uncertainty estimates.
"""
from pathlib import Path
import time,json,subprocess,types,sys
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from pastrastack.gaia import query_gaia
from pastrastack import astrometry as cur
from pastrastack.detection import detect_stars, DetectionConfig
old=types.ModuleType('baseline');sys.modules['baseline']=old
exec(subprocess.check_output(['git','show','a794b11:src/pastrastack/astrometry.py'],text=True),old.__dict__)
cases=[('M51','../Test_files/MILAN/M51_2022-03-10/PastraStack_results/science_bc8be1d9/data/stack_0_100.fits',(202.469575,47.19525833),30,'2022-03-10T20:30:13'),('Alopeke','../Test_files/Alopeke/2021-10-25/PastraStack_results/V4641_Sgr_6f5fc215_002/data/stack_0_100.fits',(274.8375,-25.407222),1.156,'2021-10-25')]
report={}
for name,path,coords,radius,date in cases:
 if not Path(path).exists():print('Missing',path,flush=True);continue
 center=SkyCoord(*coords,unit='deg'); t0=time.perf_counter()
 try:cat=query_gaia(center,radius,18,progress=lambda s:print(s,flush=True))
 except Exception as e:print('Query failed',e,flush=True);continue
 print(name,len(cat),'sources',time.perf_counter()-t0,flush=True)
 image=fits.getdata(path); ps=[]
 for xy in detect_stars(image,DetectionConfig(max_stars=30)).xy:
  try:ps.append(cur.centroid(image,xy))
  except cur.CalibrationError:pass
 points=np.array([[p['x'],p['y']] for p in ps]); sigma=[p['sigma_px'] for p in ps]
 report[name]={'selected':len(ps),'catalogue':len(cat)}
 for label,mod in [('before',old),('after',cur),('before_header_hint',old),('after_header_hint',cur)]:
  t0=time.perf_counter()
  try:
   s=mod.solve_astrometry(points,cat,center,date,image.shape,sigma_px=sigma,scale_hint=(.03625 if name=='Alopeke' and 'header_hint' in label else None),**({'fluxes':[p['flux'] for p in ps]} if label.startswith('after') else {}))
   v={'matches':len(s.matches),'scale':s.scale_arcsec,'rms':s.rms_arcsec,'warnings':s.warnings}
  except Exception as e:v={'error':str(e)}
  v['seconds']=time.perf_counter()-t0;report[name][label]=v;print(name,label,v,flush=True)
# Unrelated dense fields must still fail despite the expanded hypothesis bank.
accepted=[]
for count in (6,9,20,30):
 for seed in range(300,305):
  rng=np.random.default_rng(seed)
  points=rng.uniform([0,0],[3200,2200],(count,2))
  plane=rng.uniform(-1800,1800,(510,2))
  try:
   pairs,_=cur.match_stars(points,plane)
   accepted.append({'selected':count,'seed':seed,'matches':len(pairs)})
  except cur.CalibrationError:pass
report['unrelated_fields']={'tested':20,'accepted':accepted}
Path('validation/gaia-pattern-report.json').write_text(json.dumps(report,indent=2)+'\n')
assert not accepted,accepted
