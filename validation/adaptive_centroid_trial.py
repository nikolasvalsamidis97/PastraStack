"""Numerical-only core-size/centroid-window convergence experiment.

No production edits. Tune on frames 100:300, fix the coordinate gauge on 0:100,
and evaluate the frozen rule on 300:1000. Width fits use measured images only.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from astropy.io import fits
from pastrastack import StackResult
from pastrastack.detection import detect_stars, StarCatalog
from pastrastack.alignment import _selected_catalog
from pastrastack.registration import match_rigid, rigid_fit
from pastrastack.resampling import resample_frame, output_canvas
from pastrastack.drizzling import drizzle_frame
from image_quality_metrics import gaussian_fit
from multiframe_reference_trial import config_for, paired_improvement_ci

SCENES = ('original', 'double_galaxy', 'ring_filament')
RADII = np.arange(3, 17)
SPLIT = {'coordinate_gauge': [0, 100], 'tuning': [100, 300], 'heldout': [300, 1000]}


def calibrated(root):
    flat = fits.getdata(root/'detector_masters/flat.fits').astype(float)
    flat /= np.median(flat)
    frames = (fits.getdata(root/'atmosphere/exposures.fits').astype(float)
              - fits.getdata(root/'detector_masters/bias.fits')) / flat
    frames[:, fits.getdata(root/'detector_masters/bad_pixels.fits').astype(bool)] = np.nan
    return frames


def window_centroid(frame, initial, background, radius):
    cx, cy = np.rint(initial).astype(int)
    if min(cx, cy, frame.shape[1]-1-cx, frame.shape[0]-1-cy) < radius:
        return np.full(2, np.nan)
    data = frame[cy-radius:cy+radius+1, cx-radius:cx+radius+1]
    yy, xx = np.mgrid[cy-radius:cy+radius+1, cx-radius:cx+radius+1]
    w = np.where(np.isfinite(data), data-background, 0.)
    if w.sum() <= 0:
        return np.full(2, np.nan)
    centre = np.array([(xx*w).sum(), (yy*w).sum()])/w.sum()
    if np.linalg.norm(centre-initial) > 2:
        return np.full(2, np.nan)
    return centre


def core_width(frame, initial, background, noise):
    """Circularized FWHM diameter; fitted centre is never used for alignment."""
    cx, cy = np.rint(initial).astype(int)
    if min(cx, cy, frame.shape[1]-1-cx, frame.shape[0]-1-cy) < 7:
        return np.nan
    yy, xx = np.mgrid[cy-7:cy+8, cx-7:cx+8]
    try:
        fit = gaussian_fit(frame[cy-7:cy+8, cx-7:cx+8], xx, yy,
                           initial, background, noise, 7)
    except ValueError:
        return np.nan
    return np.sqrt(fit['major_fwhm']*fit['minor_fwhm'])


def batch_rigid(source, target):
    """Same equal-weight proper rigid fit, vectorized for parameter screening."""
    a, b = source.mean(axis=1), target.mean(axis=0)
    u, _, vt = np.linalg.svd(np.swapaxes(source-a[:, None], 1, 2) @ (target-b))
    correction = np.broadcast_to(np.eye(2), (len(source), 2, 2)).copy()
    correction[:, -1, -1] = np.linalg.det(np.swapaxes(vt, 1, 2) @ np.swapaxes(u, 1, 2))
    rotation = np.swapaxes(vt, 1, 2) @ correction @ np.swapaxes(u, 1, 2)
    matrices = np.broadcast_to(np.eye(3), (len(source), 3, 3)).copy()
    matrices[:, :2, :2] = rotation
    matrices[:, :2, 2] = b - np.einsum('nij,nj->ni', rotation, a)
    return matrices


def motion_score(matrices, truth, anchors):
    combined = matrices @ truth
    positions = np.einsum('njk,ak->naj', combined[:, :2, :2], anchors) + combined[:, None, :2, 2]
    gauge = rigid_fit(positions[:100].mean(axis=0), anchors)
    residual = positions @ gauge[:2, :2].T + gauge[:2, 2] - anchors
    return gauge, np.mean(np.sum(residual**2, axis=2), axis=1)


def prepare(name, trial, original, output):
    root = original if name == 'original' else trial/name/'input'
    baseline_path = original/'atmosphere/mean' if name == 'original' else trial/name/'baseline_mean'
    anchors = np.asarray(json.loads((trial/name/'report.json').read_text())['anchors'])
    config = config_for(anchors)
    start = perf_counter(); frames = calibrated(root)
    catalogues = [detect_stars(frame, config.detection) for frame in frames]
    detection_time = perf_counter()-start
    reference = _selected_catalog(catalogues[0], config)
    n, count = len(frames), max(map(len, catalogues))
    xy = np.full((n, count, 2), np.nan); flux = np.zeros((n, count))
    widths = np.full((n, count), np.nan); caps = np.zeros((n, count), int)
    centres = np.full((n, count, len(RADII), 2), np.nan)
    mappings = np.full((n, len(reference)), -1, int)
    backgrounds = np.array([[c.background, c.noise] for c in catalogues])
    options = dict(min_matches=config.min_matches, tolerance=config.match_tolerance,
                   max_rms=config.max_rms, max_rotation=config.max_rotation_deg)
    width_time = 0.; sweep_time = 0.; matching_time = 0.
    for i, (frame, cat) in enumerate(zip(frames, catalogues)):
        xy[i, :len(cat)] = cat.xy; flux[i, :len(cat)] = cat.flux
        start = perf_counter()
        _, si, ri, _ = match_rigid(cat, reference, **options)
        mappings[i, ri] = si
        matching_time += perf_counter()-start
        for j, point in enumerate(cat.xy):
            cx, cy = np.rint(point).astype(int)
            caps[i, j] = min(16, cx, cy, frame.shape[1]-1-cx, frame.shape[0]-1-cy)
            start = perf_counter()
            widths[i, j] = core_width(frame, point, cat.background, cat.noise)
            width_time += perf_counter()-start
            start = perf_counter()
            for k, radius in enumerate(RADII):
                centres[i, j, k] = window_centroid(frame, point, cat.background, int(radius))
            sweep_time += perf_counter()-start
        if i % 250 == 0: print(name, 'measure cores and radius sweep', i+1, flush=True)
    if (mappings < 0).any():
        raise RuntimeError('Fixed-correspondence screening requires all designated anchors; use full matching instead.')
    with StackResult.open(baseline_path, verbose=False) as result:
        ranking = result.ranked_indices.copy()
    values = dict(xy=xy, flux=flux, widths=widths, caps=caps, centres=centres,
                  mappings=mappings, backgrounds=backgrounds, anchors=anchors,
                  truth=np.load(root/'known_movements.npz')['atmosphere'], ranking=ranking)
    np.savez_compressed(output/(name+'_measurements.npz'), **values)
    return values, dict(load_calibrate_detect=detection_time, core_width_measurement=width_time,
                        all_14_radius_centroids=sweep_time, initial_matching=matching_time)


def select_centres(data, rule):
    if rule['kind'] == 'baseline':
        return data['xy'].copy(), np.full(data['caps'].shape, 5)
    if rule['kind'] == 'fixed':
        radii = np.full(data['caps'].shape, rule['radius'], dtype=int)
    else:
        finite = np.isfinite(data['widths'])
        width = np.where(finite, data['widths'], 0.)
        radii = np.where(finite, np.floor(rule['a']*width + rule.get('b', 0.) + .5).astype(int), 8)
    radii = np.maximum(3, np.minimum(data['caps'], radii))
    radii = np.clip(radii, RADII[0], RADII[-1])
    chosen = np.take_along_axis(data['centres'], (radii-RADII[0])[..., None, None], axis=2)[..., 0, :]
    return chosen, radii


def screening(data, rule):
    chosen, radii = select_centres(data, rule)
    source = chosen[np.arange(len(chosen))[:, None], data['mappings']]
    # Only gauge/tuning exposures influence selection, never held-out values.
    source = source[:300]
    if not np.isfinite(source).all():
        return None
    matrices = batch_rigid(source, source[0])
    _, mse = motion_score(matrices, data['truth'][:300], data['anchors'])
    return float(np.sqrt(mse[100:300].mean()))


def search(datasets, output):
    coarse = [dict(kind='fixed', radius=int(r)) for r in RADII]
    coarse += [dict(kind='adaptive', a=float(a), b=float(b))
               for a in np.arange(.5, 4.01, .25) for b in (-2, 0, 2)]
    def evaluate(rules):
        entries = []
        for rule in rules:
            scores = {s:screening(d, rule) for s, d in datasets.items()}
            aggregate = None if any(v is None for v in scores.values()) else float(np.sqrt(np.mean(np.square(list(scores.values())))))
            entries.append(dict(rule=rule, tuning_rms_pixels=scores, pooled_tuning_rms_pixels=aggregate))
        return entries
    coarse_results = evaluate(coarse)
    valid = [v for v in coarse_results if v['pooled_tuning_rms_pixels'] is not None]
    best_fixed = min((v for v in valid if v['rule']['kind']=='fixed'), key=lambda v:v['pooled_tuning_rms_pixels'])
    best_coarse = min((v for v in valid if v['rule']['kind']=='adaptive'), key=lambda v:v['pooled_tuning_rms_pixels'])
    a, b = best_coarse['rule']['a'], best_coarse['rule']['b']
    fine = [dict(kind='adaptive', a=round(float(x), 4), b=round(float(y), 4))
            for x in np.arange(max(.25, a-.25), a+.251, .025)
            for y in np.arange(b-.5, b+.501, .25)]
    fine_results = evaluate(fine)
    best = min((v for v in fine_results if v['pooled_tuning_rms_pixels'] is not None), key=lambda v:v['pooled_tuning_rms_pixels'])
    # Freeze choice now, before any held-out accuracy or stacked-image scoring.
    report = dict(split=SPLIT, objective='Pooled tuning-frame alignment RMS, equal weight per scene',
                  width='sqrt(major_FWHM * minor_FWHM), Gaussian shape fit only',
                  radius_rule='round_half_up(a * FWHM + b), clipped to [3, min(16, image edge distance)]',
                  coarse=coarse_results, fine=fine_results, best_fixed=best_fixed,
                  best_coarse=best_coarse, selected=best)
    (output/'frozen_search.json').write_text(json.dumps(report, indent=2)+'\n')
    return report


def full_match(data, rule):
    config = config_for(data['anchors']); chosen, radii = select_centres(data, rule)
    catalogues = []
    for i, coords in enumerate(chosen):
        valid = np.isfinite(coords).all(axis=1) & (data['flux'][i] > 0)
        catalogues.append(StarCatalog(coords[valid], data['flux'][i, valid], *data['backgrounds'][i]))
    reference = _selected_catalog(catalogues[0], config)
    matrices = []; rejected = []; start = perf_counter()
    for i, cat in enumerate(catalogues):
        try:
            matrix, _, _, _ = match_rigid(cat, reference, min_matches=config.min_matches,
                tolerance=config.match_tolerance, max_rms=config.max_rms, max_rotation=config.max_rotation_deg)
        except ValueError:
            rejected.append(i); matrix = np.full((3,3), np.nan)
        matrices.append(matrix)
    elapsed = perf_counter()-start
    if rejected:
        return None, dict(rejected=rejected, matching_seconds=elapsed)
    matrices = np.asarray(matrices)
    gauge, mse = motion_score(matrices, data['truth'], data['anchors'])
    mapped = chosen[np.arange(len(chosen))[:, None], data['mappings']]
    screened = batch_rigid(mapped, mapped[0])
    discrepancy = float(np.max(np.abs(screened-matrices)))
    selected_r = radii[np.arange(len(chosen))[:, None], data['mappings']][300:]
    selected_w = data['widths'][np.arange(len(chosen))[:, None], data['mappings']][300:]
    return gauge @ matrices, dict(accepted=len(matrices), rejected=[], matching_seconds=elapsed,
        heldout_rms_pixels=float(np.sqrt(mse[300:].mean())), heldout_mse=mse[300:].tolist(),
        full_match_vs_screen_max_matrix_difference=discrepancy,
        radii_percentiles=np.percentile(selected_r,[0,10,50,90,100]).tolist(),
        fwhm_percentiles=np.nanpercentile(selected_w,[0,10,50,90,100]).tolist(),
        width_fit_failures=int(np.count_nonzero(~np.isfinite(selected_w))),
        tuning_full_match_rms_pixels=float(np.sqrt(mse[100:300].mean())))


def compare_stacks(frames, data, matrices):
    ids = np.arange(300, len(frames)); lucky = set([int(i) for i in data['ranking'] if i>=300][:35])
    matrices = dict(matrices, exact=np.linalg.inv(data['truth']))
    results = {}; times = {}
    for method, scale in [('mean',1.), ('drizzle',.5)]:
        start = perf_counter()
        shape, origin = output_canvas(frames.shape[1:], [m for p in matrices.values() for m in p[ids]], scale)
        totals = {(g,v):[np.zeros(shape), np.zeros(shape)] for g in ('all','lucky') for v in matrices}
        for i in ids:
            for v, poses in matrices.items():
                if method=='mean': n,w = resample_frame(frames[i], poses[i], shape, origin)
                else: n,w = drizzle_frame(frames[i], poses[i], shape, origin, .5, .8)
                for g in (('all','lucky') if i in lucky else ('all',)):
                    totals[g,v][0] += n; totals[g,v][1] += w
        yy,xx = np.indices(shape); xx=xx*scale+origin[0]; yy=yy*scale+origin[1]
        for g in ('all','lucky'):
            images = {v:np.divide(totals[g,v][0],totals[g,v][1],out=np.full(shape,np.nan),where=totals[g,v][1]>1e-8) for v in matrices}
            valid=(xx>=12)&(xx<=115)&(yy>=12)&(yy<=115)
            for im in images.values():valid &= np.isfinite(im)
            results[method+'_'+g] = dict(frames=len(ids) if g=='all' else len(lucky), relative_l2={
                v:float(np.linalg.norm((im-images['exact'])[valid])/np.linalg.norm(images['exact'][valid]))
                for v,im in images.items() if v!='exact'})
        times[method+'_all_variants_seconds'] = perf_counter()-start
    return results, times


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('trial','original','output'):parser.add_argument('--'+key,type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    datasets={}
    prep=json.loads((args.output/'preparation.json').read_text()) if (args.output/'preparation.json').exists() else {}
    for scene in SCENES:
        cache=args.output/(scene+'_measurements.npz')
        if cache.exists():
            datasets[scene]=dict(np.load(cache));prep.setdefault(scene,{'reused_measurement_cache':True})
        else:datasets[scene],prep[scene]=prepare(scene,args.trial,args.original,args.output)
        (args.output/'preparation.json').write_text(json.dumps(prep,indent=2)+'\n')
    start=perf_counter();search_report=search(datasets,args.output);search_time=perf_counter()-start
    print('FROZEN RULE',search_report['selected'],'fixed',search_report['best_fixed'],flush=True)
    rules=dict(baseline={'kind':'baseline'},fixed_8={'kind':'fixed','radius':8},
               best_fixed=search_report['best_fixed']['rule'],adaptive=search_report['selected']['rule'])
    report=dict(search=search_report,preparation=prep,search_seconds=search_time,scenes={})
    for name,data in datasets.items():
        result={};poses={}
        for label,rule in rules.items():
            print(name,'full production matching',label,flush=True)
            matrices,metrics=full_match(data,rule);result[label]=metrics
            if matrices is None:raise RuntimeError('Rejected exposures: inspect report before stacking')
            poses[label]=matrices
        for label in ('best_fixed','adaptive'):
            before=np.asarray(result['fixed_8']['heldout_mse']);after=np.asarray(result[label]['heldout_mse'])
            result[label]['improvement_vs_fixed8']=float(1-np.sqrt(after.mean()/before.mean()))
            result[label]['paired_95ci_vs_fixed8']=paired_improvement_ci(before,after,20261201)
        root=args.original if name=='original' else args.trial/name/'input'
        images,times=compare_stacks(calibrated(root),data,poses)
        report['scenes'][name]=dict(methods=result,stacks=images,stack_timing=times)
        (args.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
        print(name, {k:v['heldout_rms_pixels'] for k,v in result.items()},flush=True)


if __name__=='__main__':main()
