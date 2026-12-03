"""Reproduce the two M51 selections and check unrelated dense fields.

Run from the repository root. Clicks are reconstructed from the screenshot axes,
then centroided; they are not an export of the user's exact clicks. Compares the
pre-fix solver from Git with the current one using identical data/catalogue.
Uses the normal Gaia cache. Does not modify images or publish a calibration.
"""
import json
from pathlib import Path
import subprocess
import sys
import time
import types

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from pastrastack import astrometry as current
from pastrastack.detection import detect_stars, DetectionConfig
from pastrastack.gaia import query_gaia

source = Path('../Test_files/MILAN/M51_2022-03-10/PastraStack_results/science_bc8be1d9/data/stack_0_100.fits')
data = fits.getdata(source)
center = SkyCoord(202.469575, 47.19525833, unit='deg')
catalogue = query_gaia(center, 30, 18)
date = '2022-03-10T20:30:13'
guesses = [[612,1085], [1011,935], [985,961], [1017,966], [1626,967],
           [1571,1173], [897,797], [1287,1211], [1955,1090]]
measured = [current.centroid(data, point) for point in guesses]
points = np.array([[p['x'], p['y']] for p in measured])
sigma = np.array([p['sigma_px'] for p in measured])
baseline = types.ModuleType('_pastrastack_astrometry_before_selection_fix')
sys.modules[baseline.__name__] = baseline
exec(subprocess.check_output(['git', 'show', 'beca478:src/pastrastack/astrometry.py'], text=True), baseline.__dict__)


def fit(module, xy, uncertainty):
    start = time.perf_counter()
    try:
        solution = module.solve_astrometry(xy, catalogue, center, date, data.shape, sigma_px=uncertainty)
        result = dict(accepted=True, matches=len(solution.matches),
                      image_indices=list(map(int, solution.matches['image_index'])),
                      source_ids=list(map(int, solution.matches['source_id'])),
                      scale_arcsec=solution.scale_arcsec, north_deg=solution.north_deg,
                      rms_arcsec=solution.rms_arcsec)
    except module.CalibrationError as exc:
        result = dict(accepted=False, error=str(exc))
    result['seconds'] = time.perf_counter()-start
    return result


report = dict(source=str(source), shape=list(data.shape), catalogue_sources=len(catalogue),
              catalogue_endpoint=catalogue.meta.get('endpoint'),
              selection_note='Approximate screenshot clicks refined by centroiding, not exact exported selections.',
              points=points.tolist(), before={}, after={})
for count in (6, 9):
    for name, module in [('before', baseline), ('after', current)]:
        report[name][str(count)] = fit(module, points[:count], sigma[:count])
        print(name, count, report[name][str(count)], flush=True)

auto = []
for point in detect_stars(data, DetectionConfig(max_stars=30)).xy:
    try:
        auto.append(current.centroid(data, point))
    except current.CalibrationError:
        pass
report['wider_field'] = fit(current, [[p['x'], p['y']] for p in auto], [p['sigma_px'] for p in auto])
assert not report['after']['6']['accepted']
assert report['after']['9']['image_indices'] == [1, 3, 4, 8, 9]
assert abs(report['after']['9']['scale_arcsec']/report['wider_field']['scale_arcsec']-1) < .001

start = time.perf_counter()
accepted = []
for count in (6, 9, 20, 30):
    for seed in range(300, 305):
        rng = np.random.default_rng(seed)
        xy = rng.uniform([0, 0], [3200, 2200], (count, 2))
        plane = rng.uniform(-1800, 1800, (510, 2))
        try:
            pairs, _ = current.match_stars(xy, plane)
            accepted.append(dict(selected=count, seed=seed, matches=len(pairs)))
        except current.CalibrationError:
            pass
    print('Unrelated fields checked:', count, flush=True)
report['unrelated_fields'] = dict(tested=20, accepted=accepted, seconds=time.perf_counter()-start)
Path('validation/gaia-selection-report.json').write_text(json.dumps(report, indent=2)+'\n')
assert not accepted, accepted
print('M51 selection regression and 20 unrelated fields passed.', flush=True)
