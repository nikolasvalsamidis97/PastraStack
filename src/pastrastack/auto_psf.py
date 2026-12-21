"""Profile-guided PSF trials and conservative, empirical fit diagnostics."""
from itertools import combinations

import numpy as np

from .binary_psf import (PSFFitError, _fit_components, _fit_region, _highpass, _image,
                         _positions, pixel_pair_measurements, target_fit_margin)


def _profile(image, point, limit=160):
    """Median rings around a local peak. Never move the actual click here."""
    x, y = np.rint(point).astype(int)
    height, width = image.shape
    patch = image[max(0, y-2):y+3, max(0, x-2):x+3]
    if not np.isfinite(patch).any():
        raise PSFFitError('The selected star has no usable core pixels.')
    dy, dx = np.unravel_index(np.argmax(np.where(np.isfinite(patch), patch, -np.inf)), patch.shape)
    x, y = max(0, x-2)+dx, max(0, y-2)+dy
    r = min(limit, x, y, width-1-x, height-1-y)
    if r < 4:
        raise PSFFitError('Choose a star farther from the edge to measure its profile.')
    data = image[y-r:y+r+1, x-r:x+r+1]
    yy, xx = np.ogrid[-r:r+1, -r:r+1]
    rings = np.rint(np.hypot(xx, yy)).astype(int)
    valid = np.isfinite(data)
    sky = data[valid & (rings >= .85*r)]
    if not len(sky):
        raise PSFFitError('The stellar profile has no usable background pixels.')
    background = np.median(sky)
    noise = 1.4826*np.median(np.abs(sky-background))
    peak = data[r, r]-background
    if peak <= 5*noise:
        raise PSFFitError('No clear core in the reference or brightest component. Check the markers.')
    values = data[valid][np.argsort(rings[valid])]
    bins = np.cumsum(np.bincount(rings[valid], minlength=r+1))
    profile = (np.array([np.median(values[a:b]) if b > a else np.nan
                         for a, b in zip(bins[:r], bins[1:r+1])])-background)/peak
    def crossing(level):
        hit = np.flatnonzero(profile <= level)
        if not len(hit):
            return float(r)
        k = hit[0]
        before = profile[k-1] if k else 1.
        if not np.isfinite(before):
            return float(k+1)
        return k+(before-level)/(before-profile[k])
    half = crossing(.5)
    wings = crossing(max(.01, min(.15, 3*noise/peak)))
    return max(1.5, 2*half), wings, peak


def _plan(image, positions, reference, point, ratio, same):
    x, y = np.rint(point).astype(int)
    limit = min(160, x, y, reference.shape[1]-1-x, reference.shape[0]-1-y)
    distances = [np.linalg.norm(a-b) for a, b in combinations(positions, 2)]
    nearest = min(distances)
    if same:
        # Keep the square reference stamp disjoint from the components.
        limit = min(limit, int(np.min(np.max(abs(positions-point), axis=1))*.45))
    if limit < 5:
        raise PSFFitError('Choose an isolated PSF reference with at least five pixels of margin.')
    cut = reference[y-limit:y+limit+1, x-limit:x+limit+1]
    missing = np.argwhere(~np.isfinite(cut))
    if len(missing):
        limit = int(np.min(np.max(abs(missing-limit), axis=1)))-1
        if limit < 5:
            raise PSFFitError('Masked pixels in the PSF core. Choose another reference.')
    ref_width, wings, _ = _profile(reference, point, limit)
    profiles = []
    for xy in positions:
        try:
            profiles.append(_profile(image, xy))
        except PSFFitError:
            continue  # A faint companion need not have its own detectable peak.
    if not profiles:
        raise PSFFitError('No usable target core. Check your A and B markers.')
    width, _, _ = max(profiles, key=lambda p: p[2])
    if same:
        if ratio is not None and ratio != 1:
            raise PSFFitError('A same-image reference needs a scale ratio of 1.')
        ratio, source = 1., 'same image'
    elif ratio is None:
        # Seeing and blending also change widths. This estimates a template
        # resampling factor only, never an angular plate scale.
        estimate = width/ref_width
        common = min((.25, .5, 1., 2., 4.), key=lambda v: abs(np.log(estimate/v)))
        ratio = common if .74 <= estimate/common <= 1.3 else round(estimate, 3)
        source = 'profile estimate'
    else:
        source = 'provided'
    if not isinstance(ratio, (int, float, np.integer, np.floating)) or not .05 <= ratio <= 10:
        raise PSFFitError('Incompatible PSF sampling. Verify the pixel sizes or choose a closer reference.')
    radius = min(limit, int(110/ratio), max(8, int(np.ceil(max(4*ref_width, 1.1*wings)))))
    search = float(np.clip(min(.35*nearest, width), 1., 6.))
    margin = int(np.clip(max(4*width, .6*radius*ratio, .5*nearest), 12, 72))
    if same:
        # Do not let a large target cutout include the reference star.
        lo, hi = positions.min(0), positions.max(0)
        gap = np.max(np.maximum(lo-point, point-hi))
        margin = min(margin, int(gap-radius-np.ceil(search)-4))
        if margin < 5:
            raise PSFFitError('Select an isolated reference farther from the target fitting area.')
    core = float(np.clip(round(width), 2, 20))
    return dict(radius=radius, fit_radius=margin, search_radius=search,
                psf_scale_ratio=ratio, fit_psf_width=True), core, source


def _match_shift(residual, template, mask, lower, upper):
    """Propose an (x, y) offset by normalized correlation within the click bounds."""
    from scipy.signal import correlate

    start = np.ceil(lower).astype(int)
    stop = np.floor(upper).astype(int)
    # Pad the data in array order (y, x) to avoid periodic wraparound.
    padding = tuple(zip(-start[::-1], stop[::-1]))

    def corr(data, kernel):
        return correlate(np.pad(data, padding), kernel, mode='valid', method='fft')

    power = corr(mask, template**2)
    dot = corr(np.where(mask, residual, 0.), template)
    scores = np.divide(dot, np.sqrt(np.maximum(power, 0.)), out=np.zeros_like(dot),
                       where=power > np.finfo(float).eps*power.max())
    if scores.max() <= 0:
        return np.zeros(2)

    # Refine the peak so primary residuals interfere less with a faint companion.
    def peak(line, k):
        if 0 < k < len(line)-1:
            a, b, c = line[k-1:k+2]
            curvature = (b-a)+(b-c)
            if curvature > 0:
                return k+.5*(c-a)/curvature
        return k

    row, col = np.unravel_index(scores.argmax(), scores.shape)
    return start+[peak(scores[row], col), peak(scores[:, col], row)]


def _shape_seed(clicks, lower, upper, templates, filtered, target, valid, sky, cancel):
    """Propose local PSF matches, retaining only exact joint improvements."""
    from scipy.optimize import nnls

    observed = target[valid]
    mean = observed.mean() if sky else 0.
    signal = observed-mean
    mask = valid.astype(float)

    def project(xy, width):
        if cancel is not None and cancel.is_set():
            raise PSFFitError('PSF fitting cancelled.')
        images = np.array([filtered(t) for t in templates(xy, width)])
        columns = images[:, valid].T
        # Profile out the unrestricted constant before fitting positive fluxes.
        means = columns.mean(axis=0) if sky else np.zeros(len(xy))
        flux, norm = nnls(columns-means, signal)
        return norm, flux, float(mean-means@flux), images

    best = None
    for width in (1., .8, 1.2, 1.4):
        xy = clicks.copy()
        norm, flux, background, images = project(xy, width)
        # Work brightest first. Match each star against what remains after
        # subtracting the others, even if its initial flux was zero.
        for i in np.argsort(-flux):
            residual = target-background-np.einsum('i,ijk->jk', flux, images)+flux[i]*images[i]
            delta = _match_shift(residual, images[i], mask, lower[i]-xy[i], upper[i]-xy[i])
            if np.max(abs(delta)) < .01:
                continue
            proposal = xy.copy()
            proposal[i] += delta
            # Shifting filtered pixels is approximate near masks and edges.
            # Re-render the proposed model with the real mask and filter.
            trial = project(proposal, width)
            if trial[0] < norm:
                xy = proposal
                norm, flux, background, images = trial
        if best is None or norm < best[0]:
            best = norm, xy, flux, width, background
    return best[1:]


def _comparison(data, positions, origin, core):
    """Score all unfiltered models through ONE filter and fixed pixel masks."""
    valid = np.isfinite(data)
    y, x = np.indices(data.shape)
    masks = [valid & (np.hypot(x-px, y-py) <= 1.5*core) for px, py in positions-origin]
    if min(m.sum() for m in masks) < 6:
        raise PSFFitError('Too few observed pixels near a component. Check the markers.')
    filter_common = _highpass(valid, core)
    target = filter_common(data)
    def energy(z):
        return np.array([np.mean(z[m]**2) for m in masks])
    signal = energy(target)
    floor = max(float(signal.max())*1e-6, np.finfo(float).tiny)
    def compare(raw):
        error = energy(target-filter_common(raw))
        return error, np.sqrt(error/np.maximum(signal, floor))
    return compare


def _quality(result, fits, core, source, error, improvements, search, clicks, diagnostics):
    """Checks are heuristics, not probabilities or independent measurements."""
    pairs = [pixel_pair_measurements(fit) for fit in fits]
    for fit, table in zip(fits, pairs):
        trial = diagnostics[fit.highpass_fwhm]
        trial['selected'] = fit is result
        trial['pairs'] = [
            dict(pair=f"{row['component_1']}–{row['component_2']}",
                 separation_pixel=float(row['separation_pixel']),
                 brightness_ratio=float(row['brightness_ratio'])) for row in table]
    spread = float(np.ptp([p['separation_pixel'] for p in pairs], axis=0).max())
    flux = np.array([p['brightness_ratio'] for p in pairs])
    variation = float((np.ptp(flux, axis=0)/np.median(flux, axis=0)).max())
    if len(fits) < 2:
        # One surviving fit cannot measure sensitivity to filtering/settings.
        # Zero would be indistinguishable from independently stable trials.
        spread = variation = np.nan
    snr = float(np.min(result.amplitudes / np.maximum(
        np.sqrt(np.maximum(0., result.covariance.diagonal()[::3])), 1e-20)))
    minimum = min(improvements, default=np.nan)
    residual = float(max(error))
    notes, failures = [], []
    if minimum < .1 or snr < 3:
        failures.append('Weak evidence for a companion.')
    elif minimum < .35 or snr < 5:
        notes.append('Limited companion evidence.')
    if len(improvements) < len(clicks)-1:
        notes.append('Simpler model comparison incomplete.')
    if len(fits) < 2:
        notes.append('Only one trial converged. Stability across trials is unknown.')
    elif spread > .5*core or variation > 1.:
        failures.append('Measurements vary strongly across trials.')
    elif spread > .12*core or variation > .25:
        notes.append('Separation or flux changes across trials.')
    # A companion lies on the primary's wings. Its local reference for
    # improvement is the refitted simpler model, not an empty patch of sky.
    # Large residuals relative to the primary itself suggest PSF mismatch.
    if error[np.argmax(result.amplitudes)] > .4:
        failures.append('Poor reference match to the brightest star.')
    elif residual > .4:
        notes.append('Inspect the residuals around the stars.')
    if len(fits) == 2:
        notes.append('One trial failed.')
    if result.metadata.get('marker_warning'):
        notes.insert(0, result.metadata['marker_warning'])
    lower, upper = result.metadata['psf_width_bounds']
    if min(result.psf_width_scale-lower, upper-result.psf_width_scale) < .03:
        notes.append('Shared width near its limit. Check the reference and pixel sizes.')
    if source == 'profile estimate':
        notes.append('Sampling estimated from profiles. Verify pixel sizes.')
    grade = 'Unreliable' if failures else 'Uncertain' if notes else 'Good'
    summary = ' '.join(failures+notes) or 'Stable measurements. The companion improves the model.'
    result.metadata.update(fit_quality=grade, quality_notes=summary, sampling_source=source,
                           psf_scale_assumed=source == 'profile estimate',
                           successful_trials=len(fits), separation_range_pixel=spread,
                           flux_ratio_range_fraction=variation, min_companion_improvement=minimum,
                           core_residual_fraction=residual, comparison_fwhm_pixel=core,
                           trial_details=list(diagnostics.values()),
                           search_radius_pixel=search)
    result.warnings.insert(0, f'{grade}. {summary}')


def automatic_fit(image, components, psf_xy, *, psf_image, psf_scale_ratio,
                  max_nfev, progress, cancel):
    def stage(text):
        if cancel is not None and cancel.is_set():
            raise PSFFitError('PSF fitting cancelled.')
        if progress:
            progress(dict(stage=text))

    stage('Measuring stellar profiles…')
    image = _image(image)
    reference = image if psf_image is None else _image(psf_image)
    positions = _positions(components, image.shape)
    if len(positions) not in (2, 3):
        raise PSFFitError('Select two or three components.')
    if any(np.linalg.norm(a-b) < 1 for a, b in combinations(positions, 2)):
        raise PSFFitError('Component guesses must be at least one pixel apart.')
    point = _positions([psf_xy], reference.shape)[0]
    plan, core, source = _plan(image, positions, reference, point, psf_scale_ratio, psf_image is None)
    search = plan['search_radius']
    lo, hi = _fit_region(image.shape, positions, target_fit_margin(plan['fit_radius'], search))
    if np.prod(hi-lo) > 500_000:
        raise PSFFitError('Stars too far apart for automatic PSF fitting. Try Wide binary.')
    compare = _comparison(image[lo[1]:hi[1], lo[0]:hi[0]], positions, lo, core)
    options = dict(**plan, comparison_region=(lo, hi), psf_image=psf_image,
                   max_nfev=max_nfev, cancel=cancel)
    trials = []
    rejected = {}
    filters = (core, 2*core, 0.)
    diagnostics = {f: dict(highpass_fwhm_pixel=f, selected=False) for f in filters}
    for index, fwhm in enumerate(filters, 1):
        stage(f'Trial {index}/{len(filters)} · '+(f'High-pass {fwhm:g} px' if fwhm else 'Unfiltered'))
        def preview(value):
            progress(dict(value, highpass_fwhm=fwhm, fit_radius_pixel=plan['fit_radius']))
        try:
            result, raw = _fit_components(image, positions, point, highpass_fwhm=fwhm,
                                          progress=preview if progress else None, **options)
        except (PSFFitError, np.linalg.LinAlgError) as exc:
            label = f'High-pass {fwhm:g} px' if fwhm else 'Unfiltered'
            diagnostics[fwhm]['reason'] = str(exc)
            rejected.setdefault(str(exc), []).append(label)
            continue
        energy, error = compare(raw)
        diagnostics[fwhm].update(core_residual_fractions=error.tolist(),
                                 comparison_score=float(np.sqrt(np.mean(error**2))))
        trials.append((result, energy, error))
    reasons = [f'{", ".join(labels)} · {reason}' for reason, labels in rejected.items()]
    stage('Checking companion evidence…')
    if not trials:
        hint = ('Check the markers and use an isolated reference in the same filter. '
                'If you know both pixel sizes, enter their ratio in Advanced settings.'
                if source == 'profile estimate' else 'Check the markers and reference.')
        raise PSFFitError('Unreliable fit. No trial converged safely.\n\n'
                          +'\n'.join(reasons)+'\n\n'+hint)
    result, energy, error = min(trials, key=lambda t: np.mean(t[2]**2))
    # Refit the brighter component(s), allowing position, amplitude and width
    # to readjust. A triple must support each of the two fainter stars.
    improvements = []
    for drop in np.argsort(result.amplitudes)[:-1]:
        stage(f'Checking component {chr(65+drop)} against a simpler model…')
        try:
            _, raw = _fit_components(image, np.delete(positions, drop, axis=0), point,
                                     highpass_fwhm=result.highpass_fwhm, progress=None, **options)
        except (PSFFitError, np.linalg.LinAlgError):
            continue
        simpler, _ = compare(raw)
        improvements.append(float(1-energy[drop]/max(simpler[drop], 1e-30)))
    stage('Checking stability across trials…')
    _quality(result, [t[0] for t in trials], core, source, error, improvements, search, positions, diagnostics)
    result.metadata.update(attempted_trials=len(filters), trial_errors=reasons)
    if reasons:
        result.warnings.append('Rejected trials · '+' '.join(reasons))
    if progress:
        progress(dict(evaluation=result.evaluations, rms=result.rms, data=result.data,
                      unfiltered_model=result.unfiltered_model,
                      model=result.model, residual=result.residual, origin=result.origin,
                      psf_width_scale=result.psf_width_scale, highpass_fwhm=result.highpass_fwhm,
                      psf_width_scale_std=result.psf_width_scale_std))
    return result
