"""Read-only result diagnostics; widths are Gaussian fits, not seeing estimates."""

from collections import Counter
import math
import numpy as np
from scipy.optimize import least_squares


def star_width(data, xy, *, scale=1., radius=12.):
    """Fit an elliptical Gaussian with a free constant sky in a fixed cutout.

    Return widths in prepared-input pixels. A failed/poor fit is reported, not
    replaced with a plausible-looking number. Blends and non-Gaussian PSFs can
    invalidate this descriptive measurement.
    """
    if xy is None:
        return {'error': 'Reference coordinates unavailable'}
    x, y = np.asarray(xy, float)
    r = int(np.ceil(radius/scale))
    h, w = data.shape
    x0, x1 = max(0, int(x)-r), min(w, int(x)+r+1)
    y0, y1 = max(0, int(y)-r), min(h, int(y)+r+1)
    patch = np.asarray(data[y0:y1, x0:x1], float)
    if min(patch.shape, default=0) < 7 or np.isfinite(patch).sum() < 40:
        return {'error': 'Insufficient coverage for width measurement'}
    yy, xx = np.mgrid[y0:y1, x0:x1]
    finite = np.isfinite(patch)
    z, xx, yy = patch[finite], xx[finite], yy[finite]
    sky = float(np.percentile(z, 20))
    amplitude = float(z.max()-sky)
    if amplitude <= 0:
        return {'error': 'No positive stellar signal'}
    z = (z-sky)/amplitude
    peak = np.argmax(z)
    def residual(p):
        amp, cx, cy, sx, sy, angle, bg = p
        dx, dy = xx-cx, yy-cy
        u = np.cos(angle)*dx + np.sin(angle)*dy
        v = -np.sin(angle)*dx + np.cos(angle)*dy
        return amp*np.exp(-.5*((u/sx)**2+(v/sy)**2))+bg-z
    lower = [0, x0, y0, .35/scale, .35/scale, -np.pi, -np.inf]
    upper = [np.inf, x1-1, y1-1, r, r, np.pi, np.inf]
    initial = [1., xx[peak], yy[peak], min(2/scale, r*.8), min(2/scale, r*.8), 0., 0.]
    try:
        fit = least_squares(residual, initial, bounds=(lower, upper), max_nfev=250)
    except (ValueError, FloatingPointError):
        return {'error': 'Gaussian fit failed'}
    p = fit.x
    rms = float(np.sqrt(np.mean(fit.fun**2))/max(p[0], 1e-12))
    if not fit.success or rms > .2 or max(p[3:5]) > .95*r or min(p[3:5]) < .36/scale:
        return {'error': 'Gaussian fit unresolved or unsuitable (blend / broad / non-Gaussian)', 'relative_rms': rms}
    minor, major = sorted(p[3:5]*scale*np.sqrt(8*np.log(2)))
    return {'minor': float(minor), 'major': float(major), 'ellipticity': float(1-minor/major),
            'relative_rms': rms}


def quality_summary(result, groups):
    table = result.diagnostics
    quality = np.asarray(table['quality'], float)
    accepted = np.asarray(table['accepted'], bool)
    scored = accepted & np.isfinite(quality)
    ranked = sorted(quality[scored], reverse=True)
    counts, edges = np.histogram(quality[scored], bins=min(50, max(5, int(np.sqrt(len(ranked))))))
    thresholds = []
    from .gui_worker import parse_groups
    for group in parse_groups(groups):
        if group.lower() == 'auto':
            decision = result.saved_auto
            if decision and decision.count <= len(ranked):
                thresholds.append({'label': 'Auto', 'count': decision.count,
                                   'minimum': float(ranked[decision.count-1]), 'maximum': float(ranked[0])})
            continue
        if group.lower().startswith('lucky'):
            lo, hi = 0., 5.
        else:
            parts = group.split('-')
            lo, hi = (0., float(parts[0])) if len(parts) == 1 else map(float, parts)
        start, stop = math.ceil(accepted.sum()*lo/100), min(len(ranked), math.ceil(accepted.sum()*hi/100))
        if stop > start:
            thresholds.append({'label': f'{lo:g}–{hi:g}%', 'count': stop-start,
                               'minimum': float(ranked[stop-1]), 'maximum': float(ranked[start])})
    reasons = Counter(str(r) or 'Unspecified' for r in table['reason'][~accepted])
    xy = result._metadata.get('reference_xy')
    positions = []
    for matrix, ok in zip(table['matrix'], accepted):
        if (result._metadata['config']['model'] != 'none' and xy is not None
                and ok and np.isfinite(matrix).all()):
            try:
                positions.append((np.linalg.inv(matrix) @ np.r_[xy, 1.])[:2])
            except np.linalg.LinAlgError:
                pass
    positions = np.asarray(positions).reshape(-1, 2)
    stride = max(1, math.ceil(len(table)/5000))
    finite = np.isfinite(quality[::stride])
    return {'histogram': counts.tolist(), 'edges': edges.tolist(), 'thresholds': thresholds,
            'positions': positions[::max(1, math.ceil(len(positions)/5000))].tolist(),
            'position_mean': positions.mean(axis=0).tolist() if len(positions) else None,
            'frame': np.asarray(table['frame_index'])[::stride][finite].tolist(),
            'quality': quality[::stride][finite].tolist(), 'accepted': accepted[::stride][finite].tolist(),
            'rejections': dict(reasons), 'unranked': int(np.count_nonzero(accepted & ~np.isfinite(quality))),
            'sample_stride': stride, 'metric': result.quality_method}


def comparison_summary(result, quality):
    from astropy.io import fits
    path = result.output_dir/'data/unaligned.fits'
    if not path.is_file():
        return {'images': [], 'note': 'No full-image comparison was saved. Request 100% during stacking to include it; smaller groups do not create a full stack.'}
    if (0., 100.) not in result.saved_groups:
        return {'images': [], 'note': 'The 100% stack is not saved. Create that group to enable the comparison; opening results never calculates it automatically.'}
    raw = fits.getdata(path, memmap=False)
    aligned = result._group(0., 100., create=False)
    xy = result._metadata['reference_xy']
    origin = np.asarray(result._metadata['origin_xy'])
    no_alignment = result._metadata['config']['model'] == 'none'
    images = [
        {'path': str(path), 'title': 'Unaligned mean', 'scale': 1.,
         'width': star_width(raw, quality['position_mean'])},
        {'path': str(aligned.path), 'title': f'{"Unaligned" if no_alignment else "Aligned"} {result.method} · all accepted',
         'scale': result.output_scale,
         'width': star_width(aligned.data, (np.asarray(xy)-origin)/result.output_scale if xy is not None else None,
                             scale=result.output_scale)},
    ]
    note = ('Same accepted exposures and calibration / masks. Display uses counts per prepared-input pixel area. '
            'Widths: Gaussian FWHM in prepared-input pixels; descriptive PSF measurements, not atmospheric seeing.')
    if result.processing.get('clip_sigma'):
        note += ' The aligned stack also uses sigma clipping; the unaligned mean does not.'
    return {'images': images, 'note': note}


def draw_quality(figure, info):
    figure.clear()
    axes = figure.subplots(2, 2)
    hist, scatter, sequence, rejected = axes.ravel()
    hist.stairs(info['histogram'], info['edges'], fill=True, alpha=.5)
    for threshold in info['thresholds']:
        hist.axvline(threshold['minimum'], ls='--', label=f"{threshold['label']} ({threshold['count']})")
    if info['thresholds']:
        hist.legend(fontsize=8)
    metric = {'strehl_estimate': 'Strehl estimate', 'filtered_peak_ratio': 'Experimental filtered peak ratio',
              'unranked': 'Quality unavailable; original exposure order'}.get(
        info['metric'], 'Flux-normalized peak fraction')
    hist.set(xlabel='Quality score', ylabel='Accepted exposures', title='Quality distribution\n'+metric)
    points = np.asarray(info['positions'])
    if points.size:
        scatter.scatter(points[:, 0], points[:, 1], s=6, alpha=.4)
    scatter.set(xlabel='Input x (pixels)', ylabel='Input y (pixels)', title='Reference positions (from transforms)')
    scatter.set_aspect('equal', adjustable='datalim')
    accepted = np.asarray(info['accepted'], bool)
    frames, values = np.asarray(info['frame']), np.asarray(info['quality'])
    for selected, label, colour in [(accepted, 'Accepted', '#2264b4'), (~accepted, 'Rejected', '#c14438')]:
        sequence.scatter(frames[selected], values[selected], s=8, label=label, c=colour)
    sequence.set(xlabel='Original exposure index', ylabel='Quality score', title='Quality over the sequence')
    sequence.legend(fontsize=8)
    rejected.axis('off')
    lines = ['Rejected exposures']
    lines += [f'{count} × {reason}' for reason, count in sorted(info['rejections'].items(), key=lambda p: -p[1])[:5]] or ['None']
    if len(info['rejections']) > 5:
        lines.append('More reasons are recorded in data/ranking.fits.')
    if info.get('unranked'):
        lines.append(f"{info['unranked']} usable exposures retained without a quality score; placed after ranked exposures.")
    import textwrap
    rejected.text(0, 1, '\n'.join(textwrap.fill(line, 43) for line in lines), va='top', fontsize=8)
    for ax in (hist, scatter, sequence):
        ax.tick_params(labelsize=8)
        ax.title.set_fontsize(9)
        ax.xaxis.label.set_fontsize(8)
        ax.yaxis.label.set_fontsize(8)
    figure.set_layout_engine('constrained')
