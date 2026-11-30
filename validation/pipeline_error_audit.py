"""Attribute errors in an existing synthetic atmosphere run, without changing it.

Replay the exact injected photons and detector noise, then hold frame selection
and output grid fixed while substituting known motions for fitted motions.
Mean interpolation is independently implemented in NumPy. Drizzle uses its
existing backend, separately checked against exact polygon-overlap integration.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from pastrastack import StackResult
from pastrastack.drizzling import drizzle_frame
from atmospheric_photons import atmospheric_psf, sample_displacements
from photon_reconstruction import ANCHORS, grid_truth, moments


def bilinear(frame, matrix, shape, origin):
    """Explicit four-neighbour pull interpolation; no SciPy/PastraStack calls."""
    y, x = np.indices(shape, dtype=float)
    inv = np.linalg.inv(matrix)
    sx = inv[0, 0]*(x+origin[0])+inv[0, 1]*(y+origin[1])+inv[0, 2]
    sy = inv[1, 0]*(x+origin[0])+inv[1, 1]*(y+origin[1])+inv[1, 2]
    ix, iy = np.floor(sx).astype(int), np.floor(sy).astype(int)
    fx, fy = sx-ix, sy-iy
    numerator, weight = np.zeros(shape), np.zeros(shape)
    for dx, dy, w in ((0, 0, (1-fx)*(1-fy)), (1, 0, fx*(1-fy)),
                      (0, 1, (1-fx)*fy), (1, 1, fx*fy)):
        px, py = ix+dx, iy+dy
        valid = (px >= 0)&(px < frame.shape[1])&(py >= 0)&(py < frame.shape[0])
        values = np.zeros(shape)
        values[valid] = frame[py[valid], px[valid]]
        valid &= np.isfinite(values)
        numerator[valid] += values[valid]*w[valid]
        weight[valid] += w[valid]
    return numerator, weight


def clip_polygon(poly, axis, boundary, greater):
    if not len(poly):
        return []
    output = []
    previous = poly[-1]
    prev_inside = previous[axis] >= boundary if greater else previous[axis] <= boundary
    for current in poly:
        inside = current[axis] >= boundary if greater else current[axis] <= boundary
        if inside != prev_inside:
            t = (boundary-previous[axis])/(current[axis]-previous[axis])
            output.append(previous+t*(current-previous))
        if inside:
            output.append(current)
        previous, prev_inside = current, inside
    return output


def polygon_drizzle(frame, matrix, shape, origin, scale=.5, pixfrac=.8):
    """Independent exact square-drop polygon intersections, for small patches."""
    total, weight = np.zeros(shape), np.zeros(shape)
    corners = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])*pixfrac/2
    drop_area = abs(np.linalg.det(matrix[:2, :2]))*(pixfrac/scale)**2
    for y, x in np.argwhere(np.isfinite(frame)):
        polygon = ((corners+[x, y])@matrix[:2, :2].T+matrix[:2, 2]-origin)/scale
        low = np.maximum(0, np.floor(polygon.min(axis=0)-.5).astype(int))
        high = np.minimum(np.array(shape[::-1])-1, np.ceil(polygon.max(axis=0)+.5).astype(int))
        for oy in range(low[1], high[1]+1):
            for ox in range(low[0], high[0]+1):
                clipped = polygon
                for axis, boundary, greater in ((0, ox-.5, True), (0, ox+.5, False),
                                                (1, oy-.5, True), (1, oy+.5, False)):
                    clipped = clip_polygon(clipped, axis, boundary, greater)
                if len(clipped) < 3:
                    continue
                p = np.asarray(clipped)-[ox, oy]
                area = abs(np.sum(p[:, 0]*np.roll(p[:, 1], -1)-p[:, 1]*np.roll(p[:, 0], -1)))/2
                w = area/drop_area
                weight[oy, ox] += w
                total[oy, ox] += frame[y, x]*scale**2*w
    return total, weight


def rigid_fit(source, target):
    """Least-squares common coordinate offset/rotation; audit use only."""
    a, b = source.mean(axis=0), target.mean(axis=0)
    u, _, vt = np.linalg.svd((source-a).T@(target-b))
    rotation = vt.T@u.T
    if np.linalg.det(rotation) < 0:
        vt[-1] *= -1
        rotation = vt.T@u.T
    result = np.eye(3)
    result[:2, :2] = rotation
    result[:2, 2] = b-rotation@a
    return result


def histogram(points, shape, origin=(0, 0), scale=1.):
    pixels = np.floor((points-np.asarray(origin))/scale+.5).astype(int)
    valid = (pixels[:, 0] >= 0)&(pixels[:, 0] < shape[1])&(pixels[:, 1] >= 0)&(pixels[:, 1] < shape[0])
    return np.bincount(pixels[valid, 1]*shape[1]+pixels[valid, 0], minlength=np.prod(shape)).reshape(shape)


def difference(a, b, valid):
    return dict(relative_l2=float(np.linalg.norm((a-b)[valid])/np.linalg.norm(b[valid])),
                relative_flux=float(np.sum((a-b)[valid])/np.sum(b[valid])),
                max_absolute=float(np.max(abs((a-b)[valid]))))


def compare_patch(frame, matrix):
    frame = frame[18:34, 18:34].copy()
    frame[4, 6] = np.nan
    translate = np.eye(3); translate[:2, 2] = [18, 18]
    matrix = matrix@translate
    polygon = np.array([[-.5, -.5], [15.5, -.5], [15.5, 15.5], [-.5, 15.5]])@matrix[:2, :2].T+matrix[:2, 2]
    origin = np.floor(polygon.min(axis=0))-2
    shape = (48, 48)
    exact_n, exact_w = polygon_drizzle(frame, matrix, shape, origin)
    backend_n, backend_w = drizzle_frame(frame, matrix, shape, origin, .5, .8)
    return dict(numerator_relative_l2=float(np.linalg.norm(exact_n-backend_n)/np.linalg.norm(exact_n)),
                weight_max_absolute=float(np.max(abs(exact_w-backend_w))),
                exact_weight_sum=float(exact_w.sum()), input_valid_pixels=int(np.isfinite(frame).sum()))


def audit(root, output):
    report = json.loads((root/'report.json').read_text())
    frames, seed = report['frames'], report['seed']
    high = fits.getdata(root/'truth.fits', 'HIRES', memmap=False)
    bias = fits.getdata(root/'detector_masters/bias.fits', memmap=False).astype(float)
    flat = fits.getdata(root/'detector_masters/flat.fits', memmap=False).astype(float)
    flat /= np.median(flat)
    bad = fits.getdata(root/'detector_masters/bad_pixels.fits', memmap=False).astype(bool)
    y, x = np.indices((128, 128))
    injected_bias = 100+.025*x+1.5*np.sin(y/11)
    injected_flat = 1+.09*np.sin(x/15)*np.cos(y/17)+.04*(x-64)/128
    injected_flat /= np.median(injected_flat)
    noise_sigma = report['generator']['read_noise_sigma_counts']['atmosphere']
    streams = np.random.SeedSequence(seed).spawn(8)
    allocation_rng, position_rng = [np.random.default_rng(s) for s in streams[:2]]
    phase_rng, scatter_rng, noise_rng = [np.random.default_rng(np.random.SeedSequence([seed, n])) for n in (8762, 8763, 8764)]
    nonzero = np.flatnonzero(high.ravel()); remaining = high.ravel()[nonzero].copy()
    output.mkdir(parents=True, exist_ok=False)
    results, accumulators, poses, patch_checks = {}, {}, {}, []
    reference_corrections = {}
    with ExitStack() as stack:
        cube = stack.enter_context(fits.open(root/'atmosphere/exposures.fits', memmap=True))[0].data
        movement = stack.enter_context(np.load(root/'known_movements.npz'))
        for method in ('mean', 'drizzle'):
            result = stack.enter_context(StackResult.open(root/'atmosphere'/method, verbose=False))
            results[method] = result
            reference_corrections[method] = np.linalg.inv(rigid_fit(ANCHORS, np.asarray(result._metadata['reference_anchors'])))
            poses[method] = {int(row['frame_index']): np.asarray(row['matrix']).reshape(3, 3)
                             for row in result.diagnostics if row['accepted']}
            for selection, image in (('all', result.all_image), ('lucky', result.lucky_image)):
                accumulators[method, selection] = dict(image=image, ids=set(map(int, image.frame_indices)),
                    direct=np.zeros(image.data.shape),
                    **{stage: [np.zeros(image.data.shape), np.zeros(image.data.shape)] for stage in ('clean_exact', 'noisy_exact', 'noisy_fitted', 'noisy_recentered')})
        assert np.array_equal(results['mean'].ranked_indices, results['drizzle'].ranked_indices)
        cache_errors = {m: 0. for m in results}
        cache_positions = {m: {int(v): j for j, v in enumerate(r.ranked_indices)} for m, r in results.items()}
        for i in range(frames):
            allocation = allocation_rng.binomial(remaining, 1/(frames-i)) if i < frames-1 else remaining.copy()
            remaining -= allocation
            ids = np.repeat(nonzero, allocation)
            xy = np.column_stack([ids % 512, ids // 512])
            xy = (xy+position_rng.random(xy.shape))/4-.5
            psf = atmospheric_psf(phase_rng, movement['atmosphere_phase_rms'][i])
            photons = xy+sample_displacements(scatter_rng, psf, len(xy),
                movement['atmosphere_trail_length'][i], movement['atmosphere_trail_angle'][i])
            forward = movement['atmosphere'][i]
            counts = histogram(photons@forward[:2, :2].T+forward[:2, 2], (128, 128)).astype(float)
            raw = counts*injected_flat+injected_bias+noise_rng.normal(0, noise_sigma, (128, 128))
            raw[bad] = 50000
            # Exact replay proves that the reference uses the actual photons,
            # not a different stochastic realization or approximate expectation.
            assert np.array_equal(raw.astype('f4'), cube[i]), f'Photon replay mismatch at {i}'
            corrected = (cube[i].astype(float)-bias)/flat
            corrected[bad] = np.nan; counts[bad] = np.nan
            exact = np.linalg.inv(forward)
            if i in (0, 17, 123, frames-1):
                patch_checks.append(dict(frame=i, **compare_patch(corrected, exact)))
            for method, result in results.items():
                if i not in poses[method]:
                    continue
                image = accumulators[method, 'all']['image']
                shape, origin = image.data.shape, image.origin_xy
                resample = (lambda data, matrix: bilinear(data, matrix, shape, origin)) if method == 'mean' else (
                    lambda data, matrix: drizzle_frame(data, matrix, shape, origin, image.pixel_scale, image.pixfrac))
                clean_n, w = resample(counts, exact)
                noisy_n, _ = resample(corrected, exact)
                fitted_n, fitted_w = resample(corrected, poses[method][i])
                recentered_n, recentered_w = resample(corrected, reference_corrections[method]@poses[method][i])
                index = cache_positions[method][i]
                cache_errors[method] = max(cache_errors[method], float(np.max(abs(fitted_n-result._values[index]))))
                direct = histogram(photons, shape, origin, image.pixel_scale)
                for selection in ('all', 'lucky'):
                    a = accumulators[method, selection]
                    if i not in a['ids']:
                        continue
                    a['direct'] += direct
                    for name, n, weight in (('clean_exact', clean_n, w), ('noisy_exact', noisy_n, w), ('noisy_fitted', fitted_n, fitted_w), ('noisy_recentered', recentered_n, recentered_w)):
                        a[name][0] += n; a[name][1] += weight
            if i % 100 == 0 or i == frames-1:
                print(f'Independent error audit: {i+1}/{frames}', flush=True)
        audit_report = dict(source=str(root), source_seed=seed, source_frames=frames, versions=report['versions'],
                            simulation=report['atmosphere_model'], exact_replay_all_frames=True, selections_identical=True,
                            drizzle_polygon_checks=patch_checks, max_frame_cache_roundoff=cache_errors,
                            reference_centroid_errors_xy=(np.asarray(results['mean']._metadata['reference_anchors'])-ANCHORS).tolist(),
                            common_reference_correction=reference_corrections['mean'].tolist(),
                            limitations=[
                                'Direct photon truth retains the exact source shot noise and atmospheric distortions; it is not a noiseless expectation.',
                                'Direct photon truth uses photon positions before detector sampling, including photons later lost off the detector or masked.',
                                'Pixel-sampling term includes detector integration, resampling and masked/missing detector pixels.',
                                'Known-motion Drizzle uses the installed backend; four independent exact polygon patch checks validate its overlap calculation, not every possible geometry.',
                                'A common rigid correction inferred from synthetic anchor truth removes reference-coordinate bias only for diagnosis; production results are unchanged.',
                                'Relative L2 denominators differ by comparison and errors are correlated, so percentages must not be added.',
                                'Conclusions apply to these simulated equal-exposure data, selected anchors and options, not every observing configuration.'
                            ], products={})
        for (method, selection), a in accumulators.items():
            image = a['image']; n = len(a['ids'])
            arrays = {'sharp': grid_truth(high, frames, image.data.shape, image.origin_xy, image.pixel_scale),
                      'photons': a['direct']/n, 'saved': image.data}
            for stage in ('clean_exact', 'noisy_exact', 'noisy_fitted', 'noisy_recentered'):
                numerator, weight = a[stage]
                arrays[stage] = np.divide(numerator, weight, out=np.full_like(numerator, np.nan), where=weight > 1e-8)
            yy, xx = np.indices(image.data.shape)
            xx, yy = xx*image.pixel_scale+image.origin_xy[0], yy*image.pixel_scale+image.origin_xy[1]
            valid = (xx >= 12)&(xx <= 115)&(yy >= 12)&(yy <= 115)&(image.coverage >= .95*n)
            for value in arrays.values():
                valid &= np.isfinite(value)
            comparisons = dict(atmosphere_and_photon_noise=('photons', 'sharp'),
                detector_sampling_resampling_and_mask=('clean_exact', 'photons'),
                read_noise_and_calibration_roundoff=('noisy_exact', 'clean_exact'),
                fitted_alignment=('noisy_fitted', 'noisy_exact'),
                alignment_after_common_reference_correction=('noisy_recentered', 'noisy_exact'),
                cache_and_combination=('saved', 'noisy_fitted'), overall=('saved', 'sharp'))
            metrics = {label: difference(arrays[left], arrays[right], valid) for label, (left, right) in comparisons.items()}
            widths = {stage: [moments(data, xx, yy, anchor)[1] for anchor in ANCHORS] for stage, data in arrays.items()}
            photometry = {}
            for radius in (3, 7, 12):
                photometry[str(radius)] = {stage: [float(np.sum(data[((xx-cx)**2+(yy-cy)**2 <= radius**2)&valid]))
                                                  for cx, cy in ANCHORS] for stage, data in arrays.items()}
            errors = []; translations = []
            for index in sorted(a['ids']):
                residual = poses[method][index]@movement['atmosphere'][index]
                delta = ANCHORS@residual[:2, :2].T+residual[:2, 2]-ANCHORS
                errors.append(delta); translations.append(delta.mean(axis=0))
            errors = np.asarray(errors)
            metrics.update(selection_count=n, moment_fwhm=widths, aperture_fluxes=photometry,
                alignment_mean_displacement_xy=np.mean(translations, axis=0).tolist(),
                alignment_scatter_rms_pixels=float(np.sqrt(np.mean(np.sum((errors-errors.mean(axis=0))**2, axis=2)))),
                shape=list(image.data.shape), origin_xy=list(image.origin_xy), pixel_scale=image.pixel_scale)
            key = method+'_'+selection
            audit_report['products'][key] = metrics
            header = fits.Header({'ORIGINX': image.origin_xy[0], 'ORIGINY': image.origin_xy[1], 'OUTSCALE': image.pixel_scale, 'NCOMBINE': n})
            fits.HDUList([fits.PrimaryHDU(arrays.pop('saved'), header)]+
                         [fits.ImageHDU(value, name=stage.upper()) for stage, value in arrays.items()]+
                         [fits.ImageHDU(valid.astype('u1'), name='COMPARE_MASK')]).writeto(output/(key+'.fits'))
        (output/'report.json').write_text(json.dumps(audit_report, indent=2)+'\n')
    return audit_report


def plots(output, show=False):
    import matplotlib
    if not show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm, TwoSlopeNorm
    from matplotlib.widgets import Button
    report = json.loads((output/'report.json').read_text())
    keys = list(report['products'])
    fig = plt.figure(figsize=(16, 11))
    def draw(index):
        for ax in list(fig.axes):
            if not getattr(ax, '_navigation', False):
                ax.remove()
        key=keys[index]
        with fits.open(output/(key+'.fits'), memmap=False) as f:
            arrays={h.name.lower(): np.asarray(h.data, float) for h in f if h.data is not None}
            h=f[0].header
        arrays['saved']=arrays.pop('primary')
        scale=h['OUTSCALE']; shape=arrays['sharp'].shape
        extent=(h['ORIGINX']-scale/2,h['ORIGINX']+(shape[1]-.5)*scale,h['ORIGINY']-scale/2,h['ORIGINY']+(shape[0]-.5)*scale)
        peak=float(arrays['sharp'].max()/scale**2)
        panels=[('Original sharp scene', arrays['sharp'], False), ('Same photons after atmosphere',arrays['photons'],False),
                ('Saved PastraStack image', arrays['saved'],False),
                ('Atmosphere + photon noise',arrays['photons']-arrays['sharp'],True),
                ('Detector sampling + resampling + mask',arrays['clean_exact']-arrays['photons'],True),
                ('Read noise + calibration roundoff',arrays['noisy_exact']-arrays['clean_exact'],True),
                ('Estimated vs exact alignment',arrays['noisy_fitted']-arrays['noisy_exact'],True),
                ('Saved vs recomputed combination',arrays['saved']-arrays['noisy_fitted'],True),
                ('Overall residual vs sharp scene',arrays['saved']-arrays['sharp'],True)]
        for j,(title,data,residual) in enumerate(panels):
            ax=fig.add_subplot(3,3,j+1)
            norm=TwoSlopeNorm(vmin=-peak*.2,vcenter=0,vmax=peak*.2) if residual else PowerNorm(.35,vmin=0,vmax=peak)
            im=ax.imshow(data/scale**2,origin='lower',extent=extent,norm=norm,cmap='RdBu_r' if residual else 'gray')
            ax.set_title(title,fontsize=11); ax.set_xlim(8,119); ax.set_ylim(8,119)
            if residual:
                fig.colorbar(im,ax=ax,shrink=.75)
        fig.suptitle(f"{key.replace('_',' ').title()} | {h['NCOMBINE']} frames | residuals share one colour scale; counts / native pixel / exposure")
        fig.subplots_adjust(top=.91,bottom=.09,hspace=.30,wspace=.25)
        fig.canvas.draw_idle()
    for i,key in enumerate(keys):
        draw(i); fig.savefig(output/(key+'.png'),dpi=140)
    if show:
        index=[0]; controls=[]
        def change(delta):
            index[0]=(index[0]+delta)%len(keys); draw(index[0])
        for label,x,delta in (('Previous',.35,-1),('Next',.53,1)):
            ax=fig.add_axes([x,.02,.12,.035]); ax._navigation=True
            button=Button(ax,label); button.on_clicked(lambda event,d=delta:change(d)); controls.append(button)
        fig._audit_controls=controls; draw(0); plt.show()
    else:
        plt.close(fig)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--plot-only',action='store_true')
    p.add_argument('--show',action='store_true')
    a=p.parse_args(argv)
    if not a.plot_only:
        if a.run is None:
            p.error('--run is required for a new audit')
        audit(a.run.resolve(),a.output.resolve())
    plots(a.output.resolve(),a.show)


if __name__=='__main__':
    main()
