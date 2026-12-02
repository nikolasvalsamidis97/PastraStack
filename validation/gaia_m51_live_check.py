"""Live Gaia retrieval and M51 fit on the local saved test stack.

Run from the repository root. Uses/populates the normal catalogue cache and
writes gaia-m51-live.json. Does not modify the source FITS or publish a solution.
The uncertainties are formal fit errors, not an external accuracy assessment.
"""
import json,time
from pathlib import Path
import numpy as np
from astropy.io import fits
from pastrastack.gaia import resolve_field,query_gaia
from pastrastack.astrometry import centroid,solve_astrometry,CalibrationError
from pastrastack.detection import detect_stars,DetectionConfig
source=Path('../Test_files/MILAN/M51_2022-03-10/PastraStack_results/science_bc8be1d9/data/stack_0_100.fits')
start=time.perf_counter()
center=resolve_field('m51')
print('Resolved M51:',center,flush=True)
table=query_gaia(center,30,18,progress=lambda text:print(text,flush=True))
print('Real catalogue:',len(table),'sources from',table.meta['endpoint'],flush=True)
data=fits.getdata(source)
found=detect_stars(data,DetectionConfig(max_stars=30))
points=[]
for point in found.xy:
 try:points.append(centroid(data,point))
 except CalibrationError:pass
print('Refined',len(points),'image stars',flush=True)
result=solve_astrometry([[p['x'],p['y']] for p in points],table,center,'2022-03-10T20:30:13',data.shape,sigma_px=[p['sigma_px'] for p in points])
report={'source':source.as_posix(),'target':'M51','date':'2022-03-10T20:30:13','radius_arcmin':30,'magnitude_limit':18,'catalogue_sources':len(table),'catalogue_endpoint':table.meta['endpoint'],'selected_stars':len(points),'matches':len(result.matches),'scale_arcsec':result.scale_arcsec,'scale_std':result.scale_std,'north_deg':result.north_deg,'north_std':result.north_std,'rms_arcsec':result.rms_arcsec,'seconds':time.perf_counter()-start,'warnings':result.warnings}
print(json.dumps(report,indent=2),flush=True)
Path('validation/gaia-m51-live.json').write_text(json.dumps(report,indent=2)+'\n')
