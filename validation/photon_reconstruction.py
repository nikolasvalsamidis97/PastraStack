"""Split a complex scene into photon exposures and test PastraStack reconstruction.

No PastraStack transformation/resampling routines are used to construct inputs or
truth images. All counts, movements and random seeds are recorded. This is a
controlled simulation, not a claim of observational validation.
"""
from __future__ import annotations

import argparse
from datetime import datetime
import importlib.metadata
import json
from pathlib import Path
import platform
import tempfile
import warnings

import numpy as np
from astropy.io import fits
from scipy.stats import spearmanr

from pastrastack import AlignmentConfig, CoreConfig, DetectionConfig, ProcessingConfig, StackResult, stack

SIZE, OVERSAMPLE = 128, 4
ANCHORS = np.array([[26.2, 26.7], [99.3, 24.6], [29.1, 99.5], [100.2, 100.8]])
CASES = ('partition', 'translation', 'rotation', 'calibration', 'seeing', 'atmosphere')
LABELS = {
    'partition': 'Photon partition only', 'translation': 'Subpixel translations',
    'rotation': 'Translations and rotations', 'calibration': 'Bias, flat response, defects and read noise',
    'seeing': 'Variable seeing + motion + detector effects',
    'atmosphere': 'Atmospheric phase screens + jitter + exposure trails',
}
# Declared before examining full-run results. Seeing loses information physically;
# assess its selection/PSF improvement rather than requiring a sharp all-frame image.
LIMITS = dict(min_accepted_fraction=.95, max_alignment_p95_pixels=.20,
              max_clean_relative_l2=.15, max_calibrated_relative_l2=.20,
              max_anchor_flux_error=.03, min_seeing_rank_correlation=.80,
              max_lucky_to_all_fwhm=.90)


def scene_density():
    """Expected photons per exposure per unit native-pixel area, sampled finely."""
    y, x = np.indices((SIZE*OVERSAMPLE, SIZE*OVERSAMPLE), dtype=float)
    x, y = (x+.5)/OVERSAMPLE-.5, (y+.5)/OVERSAMPLE-.5
    scene = np.zeros_like(x)
    for (cx, cy), flux, sigma in zip(ANCHORS, (5500, 4300, 3700, 3200), (1.25, 1.35, 1.3, 1.4)):
        scene += flux/(2*np.pi*sigma**2)*np.exp(-((x-cx)**2+(y-cy)**2)/(2*sigma**2))
    # Diffuse elliptical emission and a modulated two-arm spiral.
    dx, dy = x-63.5, y-63.5
    radius, theta = np.hypot(dx, dy/0.8), np.arctan2(dy/0.8, dx)
    scene += 4*np.exp(-radius**2/(2*16**2))
    scene += 9*np.exp(-radius**2/(2*14**2)) * (.5+.5*np.cos(2*theta-.38*radius))**6
    # A broken ring and a curved narrow filament.
    ring_r = np.hypot(x-82, y-76)
    scene += 10*np.exp(-.5*((ring_r-9)/.8)**2)*(y > 71)
    scene += 7*np.exp(-.5*((y-(48+3*np.sin((x-43)/4)))/.7)**2)*((x > 42)&(x < 80))
    # Alternating bars probe recovery of relatively fine, extended structure.
    for bx in (46, 49, 52, 55):
        scene += 6*np.exp(-.5*((x-bx)/.55)**2)*((y > 72)&(y < 83))
    for cx, cy, flux in ((52, 34, 220), (83, 43, 150), (43, 92, 100)):
        scene += flux/(2*np.pi*1.2**2)*np.exp(-((x-cx)**2+(y-cy)**2)/(2*1.2**2))
    scene[(x < 12)|(x > 115)|(y < 12)|(y > 115)] = 0
    return scene


def forward_matrices(shifts, angles):
    """Known physical world-to-detector motion, independently constructed."""
    result = np.repeat(np.eye(3)[None], len(shifts), axis=0)
    radians = np.deg2rad(angles)
    c, s = np.cos(radians), np.sin(radians)
    result[:, 0, 0], result[:, 0, 1] = c, -s
    result[:, 1, 0], result[:, 1, 1] = s, c
    centre = np.array([(SIZE-1)/2]*2)
    result[:, :2, 2] = centre - result[:, :2, :2]@centre + shifts
    return result


def bin_photons(xy):
    pixels = np.floor(xy+.5).astype(np.int64)
    valid = ((pixels >= 0)&(pixels < SIZE)).all(axis=1)
    values = np.bincount(pixels[valid, 1]*SIZE+pixels[valid, 0], minlength=SIZE**2).reshape(SIZE, SIZE)
    return values, int((~valid).sum())


def generate(root, frames, seed, cases, photon_scale=1., atmosphere_profile='moderate',
             density=None, anchor_positions=None):
    density = scene_density() if density is None else np.asarray(density, dtype=float)
    if density.shape != (SIZE*OVERSAMPLE, SIZE*OVERSAMPLE) or not np.isfinite(density).all() or (density < 0).any():
        raise ValueError('Synthetic density must be finite, nonnegative and match the high-resolution truth grid')
    anchor_positions = ANCHORS if anchor_positions is None else np.asarray(anchor_positions, dtype=float)
    if anchor_positions.ndim != 2 or anchor_positions.shape[1] != 2 or not len(anchor_positions) or not np.isfinite(anchor_positions).all():
        raise ValueError('Synthetic anchors must be finite (x, y) positions')
    streams = np.random.SeedSequence(seed).spawn(8)
    alloc_rng, position_rng, motion_rng, seeing_rng = [np.random.default_rng(s) for s in streams[:4]]
    noise_rngs = {name: np.random.default_rng(streams[4+i]) for i, name in enumerate(('calibration', 'seeing'))}
    blur_rng = np.random.default_rng(streams[6])
    high_counts = np.rint(density*photon_scale*frames/OVERSAMPLE**2).astype(np.int64)
    native_counts = high_counts.reshape(SIZE, OVERSAMPLE, SIZE, OVERSAMPLE).sum((1, 3))
    header = fits.Header({'NEXPOSE': frames, 'OVERSAMP': OVERSAMPLE, 'BUNIT': 'photon', 'SEED': seed})
    fits.HDUList([fits.PrimaryHDU(native_counts, header), fits.ImageHDU(high_counts, name='HIRES')]).writeto(root/'truth.fits')
    shifts = motion_rng.uniform(-2.5, 2.5, (frames, 2)); shifts[0] = 0
    angles = motion_rng.uniform(-3, 3, frames); angles[0] = 0
    seeing = seeing_rng.uniform(.05, 1.7, frames); seeing[0] = 0
    matrices = {case: forward_matrices(shifts if case != 'partition' else np.zeros_like(shifts),
                angles if case in ('rotation', 'calibration', 'seeing') else np.zeros_like(angles)) for case in cases}
    atmosphere = None
    if 'atmosphere' in cases:
        from atmospheric_photons import atmosphere_parameters, atmospheric_psf, sample_displacements, PSF_SCALE, PROFILES
        atmosphere = atmosphere_parameters(frames, seed, atmosphere_profile)
        atmospheric_noise = PROFILES[atmosphere_profile]['read_noise']
        matrices['atmosphere'] = forward_matrices(atmosphere['shifts'], atmosphere['angles'])
        atmospheric_rng = np.random.default_rng(np.random.SeedSequence([seed, 8762]))
        scattering_rng = np.random.default_rng(np.random.SeedSequence([seed, 8763]))
        noise_rngs['atmosphere'] = np.random.default_rng(np.random.SeedSequence([seed, 8764]))
        psfs = np.empty((frames, 128, 128), dtype='f4')
        psf_rms = np.empty(frames)
        psf_peaks = np.empty(frames)

    y, x = np.indices((SIZE, SIZE))
    bias = 100 + .025*x + 1.5*np.sin(y/11)
    flat = 1+.09*np.sin(x/15)*np.cos(y/17)+.04*(x-SIZE/2)/SIZE
    flat /= np.median(flat)
    bad = np.zeros((SIZE, SIZE), np.uint8)
    bad[[37, 64, 81, 92], [60, 42, 66, 86]] = 1
    cal = root/'detector_masters'; cal.mkdir()
    fits.writeto(cal/'bias.fits', bias.astype('f4'))
    fits.writeto(cal/'flat.fits', flat.astype('f4'), fits.Header({'BIASCOR': True}))
    fits.writeto(cal/'bad_pixels.fits', bad)
    nonzero = np.flatnonzero(high_counts.ravel())
    remaining = high_counts.ravel()[nonzero].copy()
    reconstructed_partition = np.zeros((SIZE, SIZE), np.int64)
    min_anchor_photons = np.full(len(anchor_positions), np.iinfo(np.int64).max)
    anchor_masks = [(x-cx)**2+(y-cy)**2 <= 2.5**2 for cx, cy in anchor_positions]
    escaped = {case: 0 for case in cases}
    with tempfile.TemporaryDirectory(prefix='photon-cubes-') as temporary:
        cubes = {}
        try:
            for case in cases:
                (root/case).mkdir()
                cubes[case] = np.lib.format.open_memmap(Path(temporary)/(case+'.npy'), mode='w+',
                                                       dtype='float32', shape=(frames, SIZE, SIZE))
            for i in range(frames):
                allocation = alloc_rng.binomial(remaining, 1/(frames-i)) if i < frames-1 else remaining.copy()
                remaining -= allocation
                ids = np.repeat(nonzero, allocation)
                # Uniform locations within each truth subcell, then detector binning.
                xy = np.column_stack((ids % (SIZE*OVERSAMPLE), ids // (SIZE*OVERSAMPLE)))
                xy = (xy+position_rng.random(xy.shape))/OVERSAMPLE-.5
                base, lost = bin_photons(xy)
                assert lost == 0
                reconstructed_partition += base
                min_anchor_photons = np.minimum(min_anchor_photons, [base[m].sum() for m in anchor_masks])
                for case in cases:
                    points = xy
                    if case == 'seeing':
                        points = xy + blur_rng.normal(0, seeing[i], xy.shape)
                    if case == 'atmosphere':
                        psf = atmospheric_psf(atmospheric_rng, atmosphere['phase_rms'][i])
                        psfs[i] = psf
                        delta = sample_displacements(scattering_rng, psf, len(xy),
                            atmosphere['trail_length'][i], atmosphere['trail_angle'][i])
                        points = xy+delta
                        py, px = np.indices(psf.shape)
                        variance = (((px-(px*psf).sum())**2+(py-(py*psf).sum())**2)*psf).sum()*PSF_SCALE**2
                        psf_rms[i] = np.sqrt(variance+atmosphere['trail_length'][i]**2/12)
                        psf_peaks[i] = psf.max()
                    m = matrices[case][i]
                    image, lost = bin_photons(points@m[:2, :2].T+m[:2, 2])
                    escaped[case] += lost
                    if case in noise_rngs:
                        image = image*flat + bias + noise_rngs[case].normal(0, atmospheric_noise if case == 'atmosphere' else 2., (SIZE, SIZE))
                        image[bad.astype(bool)] = 50000
                    cubes[case][i] = image
                if i % 100 == 0 or i == frames-1:
                    print(f'Generate exposures: {i+1}/{frames}', flush=True)
            assert not remaining.any()
            assert np.array_equal(reconstructed_partition, native_counts), 'Photon partition failed conservation'
            for case, cube in cubes.items():
                cube.flush()
                fits.writeto(root/case/'exposures.fits', cube,
                             fits.Header({'EXPTIME': 1., 'BUNIT': 'count', 'OBJECT': 'SYNTHETIC', 'SEED': seed}))
        finally:
            for cube in cubes.values():
                cube._mmap.close()
    extra = {}
    if atmosphere is not None:
        extra = {**{'atmosphere_'+k: v for k, v in atmosphere.items()},
                 'atmosphere_psf_rms': psf_rms, 'atmosphere_psf_peak': psf_peaks}
        fits.writeto(root/'atmosphere/psfs.fits', psfs,
                     fits.Header({'PIXSCALE': PSF_SCALE, 'BUNIT': 'fraction', 'MODEL': 'finite von Karman-shaped phase'}))
    np.savez_compressed(root/'known_movements.npz', **matrices, seeing_sigma=seeing, **extra)
    fits.writeto(root/'partition_sum.fits', reconstructed_partition)
    return dict(total_photons=int(native_counts.sum()), photon_scale=photon_scale, atmosphere_profile=atmosphere_profile,
                anchor_positions=anchor_positions.tolist(), exact_partition_conservation=True,
                minimum_anchor_core_photons_per_exposure=min_anchor_photons.tolist(),
                escaped_photons=escaped, read_noise_sigma_counts={case: atmospheric_noise if case == 'atmosphere' else 2. for case in cases},
                calibration='Exact supplied bias and normalized multiplicative response; known defect mask')


def grid_truth(high_counts, frames, shape, origin, scale):
    """Integrate piecewise-constant truth subcells over actual output-pixel areas."""
    edge = np.arange(SIZE*OVERSAMPLE+1)/OVERSAMPLE-.5
    def overlaps(length, start):
        centres = start + np.arange(length)*scale
        low, high = centres-scale/2, centres+scale/2
        return np.maximum(0, np.minimum(high[:, None], edge[1:])-np.maximum(low[:, None], edge[:-1]))*OVERSAMPLE
    wx, wy = overlaps(shape[1], origin[0]), overlaps(shape[0], origin[1])
    return (wy@high_counts@wx.T)/frames


def moments(data, xx, yy, centre, radius=7):
    distance = np.hypot(xx-centre[0], yy-centre[1])
    mask = (distance <= radius)&np.isfinite(data)
    annulus = (distance >= 9)&(distance <= 11)&np.isfinite(data)
    background = np.median(data[annulus]) if annulus.any() else 0.
    weights = np.maximum(data[mask]-background, 0)
    flux = weights.sum()
    cx, cy = np.sum(xx[mask]*weights)/flux, np.sum(yy[mask]*weights)/flux
    variance = np.sum(((xx[mask]-cx)**2+(yy[mask]-cy)**2)*weights)/(2*flux)
    return np.array([cx, cy]), float(2*np.sqrt(2*np.log(2))*np.sqrt(variance))


def image_metrics(image, high_counts, frames, folder, label):
    target = grid_truth(high_counts, frames, image.data.shape, image.origin_xy, image.pixel_scale)
    yy, xx = np.indices(target.shape, dtype=float)
    xx, yy = image.origin_xy[0]+xx*image.pixel_scale, image.origin_xy[1]+yy*image.pixel_scale
    # Compare a fixed interior common field. Full union-canvas products are retained.
    valid = (xx >= 12)&(xx <= 115)&(yy >= 12)&(yy <= 115)&np.isfinite(image.data)
    valid &= image.coverage >= .95*len(image.frame_indices)
    diffuse = valid&(xx >= 40)&(xx <= 88)&(yy >= 39)&(yy <= 88)
    def relative_l2(mask):
        return float(np.sqrt(np.sum((image.data[mask]-target[mask])**2)/np.sum(target[mask]**2)))
    flux_errors, centroid_errors, widths, truth_widths = [], [], [], []
    for anchor in ANCHORS:
        aperture = ((xx-anchor[0])**2+(yy-anchor[1])**2 <= 7**2)&valid
        flux_errors.append(float(image.data[aperture].sum()/target[aperture].sum()-1))
        centre, width = moments(image.data, xx, yy, anchor)
        truth_centre, truth_width = moments(target, xx, yy, anchor)
        centroid_errors.append(float(np.linalg.norm(centre-truth_centre)))
        widths.append(width); truth_widths.append(truth_width)
    header = fits.Header({'ORIGINX': image.origin_xy[0], 'ORIGINY': image.origin_xy[1],
                          'OUTSCALE': image.pixel_scale, 'NCOMBINE': len(image.frame_indices)})
    fits.HDUList([fits.PrimaryHDU(image.data, header), fits.ImageHDU(target, name='TRUTH'),
                  fits.ImageHDU(image.data-target, name='RESIDUAL'),
                  fits.ImageHDU(valid.astype('u1'), name='COMPARE_MASK')]).writeto(folder/(label+'.fits'), overwrite=True)
    # A native-grid comparison remains meaningful when there are no subpixel
    # dithers: a finer output grid alone cannot create missing detector samples.
    factor = int(round(1/image.pixel_scale))
    if factor < 1 or not np.isclose(factor*image.pixel_scale, 1.):
        raise ValueError('This benchmark compares native or integer-oversampled output grids')
    nh, nw = np.array(image.data.shape)//factor
    native = image.data[:nh*factor, :nw*factor].reshape(nh, factor, nw, factor).sum((1, 3))
    native_origin = np.asarray(image.origin_xy)+(factor-1)*image.pixel_scale/2
    native_target = grid_truth(high_counts, frames, (nh, nw), native_origin, 1.)
    native_valid = valid[:nh*factor, :nw*factor].reshape(nh, factor, nw, factor).all((1, 3))
    native_l2 = float(np.sqrt(np.sum((native[native_valid]-native_target[native_valid])**2)/np.sum(native_target[native_valid]**2)))
    yn, xn = np.indices((nh, nw))
    xn, yn = xn+native_origin[0], yn+native_origin[1]
    native_diffuse = native_valid & (xn >= 40)&(xn <= 88)&(yn >= 39)&(yn <= 88)
    native_diffuse_l2 = float(np.sqrt(np.sum((native[native_diffuse]-native_target[native_diffuse])**2)/np.sum(native_target[native_diffuse]**2)))
    return dict(relative_l2=relative_l2(valid), native_grid_relative_l2=native_l2,
                native_grid_diffuse_relative_l2=native_diffuse_l2, diffuse_relative_l2=relative_l2(diffuse),
                total_flux_relative_error=float(image.data[valid].sum()/target[valid].sum()-1),
                anchor_flux_relative_errors=flux_errors, anchor_centroid_errors_pixels=centroid_errors,
                anchor_moment_fwhm_pixels=widths, truth_anchor_moment_fwhm_pixels=truth_widths,
                compared_pixels=int(valid.sum()), selection_count=len(image.frame_indices),
                fits=str((folder/(label+'.fits')).name))


def reconstruct(root, frames, cases, reuse=False):
    high_counts = fits.getdata(root/'truth.fits', 'HIRES', memmap=False)
    report = {}
    previous = json.loads((root/'report.json').read_text())['cases'] if reuse else {}
    config = AlignmentConfig(model='rigid', min_matches=3, max_rotation_deg=6,
        detection=DetectionConfig(smoothing_sigma=1., threshold_sigma=5., min_separation=10,
                                  centroid_radius=5, max_stars=6),
        core=CoreConfig(aperture_radius=8, reference_xy=tuple(ANCHORS[0])),
        reference_anchors=tuple(map(tuple, ANCHORS)))
    processing = ProcessingConfig(bad_pixels=False, clip_sigma=None, bayer='none')
    with np.load(root/'known_movements.npz') as movement:
        seeing = movement['seeing_sigma']
        for case in cases:
            folder = root/case
            methods = {}
            for name, method in (('mean', 'mean'), ('drizzle', ('drizzle', .8, .5))):
                operation = 'measure saved reconstruction of' if reuse else 'align, rank and stack'
                print(f'{LABELS[case]}: {operation} {frames} exposures with {name}', flush=True)
                calibration = {k: root/'detector_masters'/(k+'.fits') for k in ('bias', 'flat', 'bad_pixels')} if case in ('calibration', 'seeing', 'atmosphere') else None
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always')
                    result = (StackResult.open(folder/name, verbose=False) if reuse else
                              stack(folder/'exposures.fits', output_dir=folder/name, method=method,
                                    reference_index=0, config=config, processing=processing, calibration=calibration, verbose=False))
                with result:
                    all_metrics = image_metrics(result.all_image, high_counts, frames, folder, name+'_100')
                    accepted = result.diagnostics[result.diagnostics['accepted']]
                    errors, angles = [], []
                    points = np.vstack([ANCHORS, [[45, 45], [85, 85]]])
                    for row in accepted:
                        fitted = np.asarray(row['matrix']).reshape(3, 3)
                        residual = fitted@movement[case][int(row['frame_index'])]
                        restored = points@residual[:2, :2].T+residual[:2, 2]
                        errors.append(float(np.sqrt(np.mean(np.sum((restored-points)**2, axis=1)))))
                        angles.append(float(np.rad2deg(np.arctan2(residual[1, 0], residual[0, 0]))))
                    metrics = dict(accepted=len(accepted), rejected=frames-len(accepted),
                        alignment_rms_pixels=float(np.sqrt(np.mean(np.square(errors)))),
                        alignment_p95_pixels=float(np.percentile(errors, 95)),
                        rotation_error_rms_degrees=float(np.sqrt(np.mean(np.square(angles)))),
                        quality_method=result.quality_method, all=all_metrics,
                        warnings=previous[case][name]['warnings'] if reuse else sorted(set(str(w.message) for w in caught)),
                        rejection_reasons={str(reason): int(np.count_nonzero(result.diagnostics['reason']==reason))
                                           for reason in np.unique(result.diagnostics['reason'][~result.diagnostics['accepted']])})
                    checks = dict(accepted_fraction=len(accepted)/frames >= LIMITS['min_accepted_fraction'],
                                  alignment=metrics['alignment_p95_pixels'] < LIMITS['max_alignment_p95_pixels'],
                                  flux=max(abs(x) for x in all_metrics['anchor_flux_relative_errors']) < LIMITS['max_anchor_flux_error'])
                    if case not in ('seeing', 'atmosphere'):
                        limit = LIMITS['max_calibrated_relative_l2'] if case == 'calibration' else LIMITS['max_clean_relative_l2']
                        checks['reconstruction_native_grid'] = all_metrics['native_grid_relative_l2'] < limit
                        if case != 'partition':
                            checks['reconstruction_output_grid'] = all_metrics['relative_l2'] < limit
                    else:
                        lucky = result.lucky_image
                        metrics['lucky'] = image_metrics(lucky, high_counts, frames, folder, name+'_5')
                        ids = np.asarray(accepted['frame_index'], int)
                        blur = movement['atmosphere_psf_rms'] if case == 'atmosphere' else seeing
                        metrics['quality_vs_sharpness_spearman'] = float(spearmanr(np.asarray(accepted['quality'], dtype=float), -blur[ids]).statistic)
                        metrics['blur_measure'] = 'radial PSF RMS including exposure trail' if case == 'atmosphere' else 'Gaussian sigma'
                        metrics['all_median_seeing_sigma'] = float(np.median(blur[ids]))
                        metrics['lucky_median_seeing_sigma'] = float(np.median(blur[lucky.frame_indices]))
                        if case == 'atmosphere':
                            metrics['all_median_phase_rms'] = float(np.median(movement['atmosphere_phase_rms'][ids]))
                            metrics['lucky_median_phase_rms'] = float(np.median(movement['atmosphere_phase_rms'][lucky.frame_indices]))
                            metrics['evaluation_note'] = 'Stress case: baseline tolerances retained as diagnostics, including aperture flux lost to extended atmospheric halos.'
                        metrics['lucky_to_all_fwhm'] = float(np.median(np.array(metrics['lucky']['anchor_moment_fwhm_pixels'])/all_metrics['anchor_moment_fwhm_pixels']))
                        checks['seeing_ranking'] = metrics['quality_vs_sharpness_spearman'] > LIMITS['min_seeing_rank_correlation']
                        checks['lucky_sharpness'] = metrics['lucky_to_all_fwhm'] < LIMITS['max_lucky_to_all_fwhm']
                    metrics['checks'] = {key: bool(value) for key, value in checks.items()}
                    metrics['passed'] = all(metrics['checks'].values())
                    methods[name] = metrics
                    print(f"  {len(accepted)}/{frames} accepted; alignment p95 {metrics['alignment_p95_pixels']:.4f} px; "
                          f"relative L2 {all_metrics['relative_l2']:.4f}; checks {metrics['checks']}", flush=True)
            report[case] = methods
            (root/'partial_results.json').write_text(json.dumps(report, indent=2)+'\n')
    return report


def draw_case(figure, root, case, report, lucky=False, raw_index=None):
    from matplotlib.colors import PowerNorm, TwoSlopeNorm
    # Leave the navigation buttons outside the cleared figure axes.
    for ax in list(figure.axes):
        if not getattr(ax, '_navigation', False):
            ax.remove()
    axes = np.array([figure.add_subplot(2, 3, i+1) for i in range(6)]).reshape(2, 3)
    products = {}
    suffix = '5' if lucky else '100'
    for method in ('mean', 'drizzle'):
        with fits.open(root/case/f'{method}_{suffix}.fits', memmap=False) as hdus:
            products[method] = (hdus[0].data.copy(), hdus['TRUTH'].data.copy(), hdus['RESIDUAL'].data.copy(), hdus[0].header.copy())
    def extent(data, header):
        s = header['OUTSCALE']; ox, oy = header['ORIGINX'], header['ORIGINY']
        return (ox-s/2, ox+(data.shape[1]-.5)*s, oy-s/2, oy+(data.shape[0]-.5)*s)
    native_truth = fits.getdata(root/'truth.fits', memmap=False)/report['frames']
    with fits.open(root/case/'exposures.fits', memmap=True) as hdus:
        raw_index = min(37, report['frames']-1) if raw_index is None else int(raw_index)
        exposure = np.array(hdus[0].data[raw_index], dtype=float)
    if case == 'atmosphere':
        exposure -= fits.getdata(root/'detector_masters/bias.fits', memmap=False)
    norm = PowerNorm(.35, vmin=0, vmax=float(native_truth.max()))
    axes[0, 0].imshow(native_truth, origin='lower', cmap='gray', norm=norm)
    axes[0, 0].set_title('Original truth: mean counts / exposure')
    axes[0, 1].imshow(exposure, origin='lower', cmap='gray', norm=norm)
    axes[0, 1].set_title(f'Raw #{raw_index}' + (' — bias removed for display' if case == 'atmosphere' else ' (before correction)'))
    for method, ax, residual_ax in (('mean', axes[0, 2], axes[1, 1]), ('drizzle', axes[1, 0], axes[1, 2])):
        data, truth, residual, header = products[method]
        area = header['OUTSCALE']**2
        ax.imshow(data/area, origin='lower', extent=extent(data, header), cmap='gray', norm=norm)
        metric = report['cases'][case][method]['lucky' if lucky else 'all']
        ax.set_title(f"{method.title()} top {suffix}% accepted ({metric['selection_count']} frames)\nRelative L2 {metric['relative_l2']:.3f}")
        limit = max(float(native_truth.max())*.08, 1.)
        im = residual_ax.imshow(residual/area, origin='lower', extent=extent(data, header),
            cmap='RdBu_r', norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit))
        residual_ax.set_title(f'{method.title()} − truth on matching grid')
        figure.colorbar(im, ax=residual_ax, shrink=.8, label='counts / native pixel / exposure')
    for ax in axes.flat:
        ax.set_xlim(8, 119); ax.set_ylim(8, 119)
        ax.set_xlabel('Reference x [native pixels]'); ax.set_ylabel('Reference y [native pixels]')
    case_label = LABELS[case] + (' ('+report.get('atmosphere_model', {}).get('profile', 'severe')+')' if case == 'atmosphere' else '')
    figure.suptitle(f"{case_label} | {report['frames']} exposures | "
                   'display brightness corrected for output pixel area', fontsize=13)
    figure.subplots_adjust(left=.06, right=.97, bottom=.14, top=.90, wspace=.33, hspace=.32)


def plots(root, show=False):
    import matplotlib
    if not show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Button, Slider
    report = json.loads((root/'report.json').read_text())
    views = [(case, False) for case in report['cases']]
    views += [(case, True) for case in ('seeing', 'atmosphere') if case in report['cases']]
    figure = plt.figure(figsize=(15, 9))
    for case, lucky in views:
        draw_case(figure, root, case, report, lucky)
        (root/'plots').mkdir(exist_ok=True)
        figure.savefig(root/'plots'/f"comparison_{case}{'_lucky' if lucky else ''}.png", dpi=150)
    if show:
        index = [0]
        controls = []
        raw_index = [min(37, report['frames']-1)]
        def move(delta):
            index[0] = (index[0]+delta) % len(views)
            draw_case(figure, root, views[index[0]][0], report, views[index[0]][1], raw_index[0])
            toolbar = getattr(figure.canvas.manager, 'toolbar', None)
            if toolbar is not None:
                toolbar.update()
            figure.canvas.draw_idle()
        slider_ax = figure.add_axes([.18, .08, .65, .018]); slider_ax._navigation = True
        slider = Slider(slider_ax, 'Raw exposure', 0, report['frames']-1, valinit=raw_index[0], valstep=1)
        def change_raw(value):
            raw_index[0] = int(value)
            move(0)
        slider.on_changed(change_raw)
        controls.append(slider)
        for label, x, delta in (('Previous case', .33, -1), ('Next case', .52, 1)):
            ax = figure.add_axes([x, .025, .15, .045]); ax._navigation = True
            button = Button(ax, label); button.on_clicked(lambda event, d=delta: move(d)); controls.append(button)
        figure._case_controls = controls
        draw_case(figure, root, views[0][0], report, views[0][1])
        plt.show()
    else:
        plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True, help='New run folder, or an existing run with --plot-only')
    parser.add_argument('--frames', type=int, default=1000)
    parser.add_argument('--seed', type=int, default=20261130)
    parser.add_argument('--photon-scale', type=float, default=1., help='Source photon budget relative to the original benchmark')
    parser.add_argument('--atmosphere-profile', choices=('moderate', 'severe'), default='moderate')
    parser.add_argument('--cases', nargs='+', choices=CASES, default=list(CASES[:-1]))
    parser.add_argument('--show', action='store_true', help='Open interactive Matplotlib comparison window')
    parser.add_argument('--reanalyse', action='store_true', help='Recompute metrics from saved runs, without restacking')
    parser.add_argument('--plot-only', action='store_true', help='Reopen saved products without generating/stacking')
    args = parser.parse_args(argv)
    root = args.output.expanduser().resolve()
    if args.plot_only:
        plots(root, args.show); return
    if args.frames < 20:
        parser.error('Use at least 20 exposures so the lucky subset is defined')
    if not np.isfinite(args.photon_scale) or args.photon_scale <= 0:
        parser.error('--photon-scale must be positive and finite')
    cases = list(dict.fromkeys(args.cases))
    if not args.reanalyse:
        root.mkdir(parents=True, exist_ok=False)
    report = dict(frames=args.frames, seed=args.seed, native_shape=[SIZE, SIZE], truth_oversampling=OVERSAMPLE,
                  anchors=ANCHORS.tolist(), thresholds=LIMITS, created=datetime.now().isoformat(),
                  versions={name: importlib.metadata.version(name) for name in ('pastrastack', 'numpy', 'scipy', 'astropy', 'drizzle')},
                  python=platform.python_version(),
                  limitations=['Controlled simulation with exact calibration masters, not an external observational reference.',
                               '100% is the reconstruction baseline; photon noise and pixel integration limit recovery.',
                               'Four designated reference stars are selected, like manual GUI anchors; true exposure movements are never passed to PastraStack.',
                               'Without subpixel dithers, fine-grid Drizzle error is reported but acceptance uses the native-grid comparison.',
                               'Rank metric is peak_fraction, not absolute Strehl. The seeing case uses Gaussian blur.',
                               'Atmosphere uses finite von Karman-shaped phase screens with prescribed RMS, a global PSF and independent frames; no physical r0, scintillation, wavelength, temporal flow or field-dependent PSFs are modeled.',
                               'Atmosphere PSFs include diffraction from a circular pupil, finite support and centered exposure trails. The sharp scene is pre-atmosphere; lost detail cannot be undone by stacking alone.',
                               'Baseline tolerances are retained for the atmospheric stress case; failures and escaped photons are reported, not hidden.',
                               'All saved outputs retain their union canvas; scalar comparison uses a common interior and >=95% coverage.',
                               'Read noise follows a multiplicative detector response, not a photon-QE/thinning simulation.'])
    if args.reanalyse:
        report = json.loads((root/'report.json').read_text())
        args.frames, args.seed, cases = report['frames'], report['seed'], list(report['cases'])
        args.atmosphere_profile = report['generator'].get('atmosphere_profile', 'severe')
    else:
        report['generator'] = generate(root, args.frames, args.seed, cases, args.photon_scale, args.atmosphere_profile)
    if 'atmosphere' in cases:
        from atmospheric_photons import PROFILES
        settings = PROFILES[args.atmosphere_profile]
        report['atmosphere_model'] = {
            'profile': args.atmosphere_profile,
            'phase_spectrum': 'finite von Karman-shaped; normalized residual pupil RMS, piston/tilt removed',
            'phase_rms_radians': settings['phase_range'], 'good_frame_fraction_requested': settings['good_fraction'],
            'reference_phase_rms_radians': settings['reference_phase'],
            'reference_trail_length_pixels': settings['reference_trail'],
            'image_wander_pixels': [-settings['wander'], settings['wander']],
            'rotation_degrees': [-settings['rotation'], settings['rotation']],
            'exposure_trail_length_pixels': settings['trail_range'],
            'pupil_diameter_samples': 48, 'psf_grid_samples': 128, 'psf_sample_native_pixels': .4,
            'read_noise_sigma_counts': settings['read_noise'],
            'reference': 'https://aotools.readthedocs.io/en/latest/turbulence.html',
            'checks': 'Original baseline tolerances retained as stress diagnostics; moderate additionally requires at least 90% accepted.'}
        if args.atmosphere_profile == 'severe':
            report['atmosphere_model'].update(good_phase_rms_radians=[.25, .8], good_trail_length_pixels=[0., .5])
    report['anchor_selection'] = 'Four designated stars; measured centroids, not true transforms, used for alignment'
    report['native_scale_comparison'] = 'Sum whole output pixels into native-size pixels and integrate truth onto the identical grid'
    report['cases'] = reconstruct(root, args.frames, cases, reuse=args.reanalyse)
    if 'atmosphere' in cases and args.atmosphere_profile == 'moderate':
        report['usability_target'] = {
            'minimum_accepted_fraction': .9,
            'passed': all(m['accepted']/args.frames >= .9 for m in report['cases']['atmosphere'].values()),
            'definition': 'Frames passing unchanged PastraStack detection, matching and alignment checks.'}
    report['passed'] = all(method['passed'] for case in report['cases'].values() for method in case.values())
    (root/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    (root/'partial_results.json').unlink(missing_ok=True)
    lines = ['# Synthetic photon reconstruction', '', f"{args.frames} exposures per case; seed {args.seed}.",
             '', '| Case | Method | Accepted | Alignment p95 [px] | Output-grid relative L2 | Native-scale relative L2 | Max anchor flux error | Checks |',
             '|---|---|---:|---:|---:|---:|---:|---|']
    for case, methods in report['cases'].items():
        for name, m in methods.items():
            flux = max(abs(v) for v in m['all']['anchor_flux_relative_errors'])
            lines.append(f"| {case} | {name} | {m['accepted']} | {m['alignment_p95_pixels']:.4f} | "
                         f"{m['all']['relative_l2']:.4f} | {m['all']['native_grid_relative_l2']:.4f} | {flux:.2%} | {'PASS' if m['passed'] else 'FAIL'} |")
    lines += ['', 'Relative L2 = sqrt(sum((image - truth)^2) / sum(truth^2)); lower is better.',
              'Native-scale errors use whole-pixel binning and a truth image integrated onto that same grid.',
              'The no-motion Drizzle case is assessed at native scale; its fine-grid error remains visible above.',
              '', 'Exact photon partition conservation: '+str(report['generator']['exact_partition_conservation']),
              '', '## Limits of this test', '']+[f'- {s}' for s in report['limitations']]
    (root/'REPORT.md').write_text('\n'.join(lines)+'\n')
    plots(root, args.show)
    print(f"Saved comparisons and report: {root}\nOverall checks: {'PASS' if report['passed'] else 'FAIL'}", flush=True)
    if 'atmosphere' in cases and not all(m['passed'] for m in report['cases']['atmosphere'].values()):
        print('The atmospheric stress case exceeds baseline tolerances; results and failures are saved for inspection.')
    if not report.get('usability_target', {}).get('passed', True):
        raise SystemExit('Fewer than 90% of moderate-profile frames passed alignment.')
    if any(not m['passed'] for case, methods in report['cases'].items() if case != 'atmosphere' for m in methods.values()):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
