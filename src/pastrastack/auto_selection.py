"""Choose a ranked prefix from quality gaps and stacked core concentration."""
from contextlib import nullcontext
from dataclasses import dataclass
import math

import numpy as np

from .diagnostics import star_width
from .resampling import resample_frame

AUTO_VERSION = 2


@dataclass(frozen=True)
class AutoSelection:
    """Counts refer to ranked frames. Changes are relative to the top 5% preview."""
    count: int
    scored: int
    gap: int | None
    concentration_change_pct: float | None
    width_change_pct: float | None
    version: int = AUTO_VERSION

    def write_header(self, header):
        header['AUTOVER'] = (self.version, 'Auto selection algorithm version')
        header['AUTON'] = (self.scored, 'Frames with measured quality')
        header['AUTOGAP'] = (self.gap or 0, 'Rank before quality gap, 0 if none')
        if self.concentration_change_pct is not None:
            header['AUTOCONC'] = (self.concentration_change_pct, 'Core concentration change (%) vs top 5%')
        if self.width_change_pct is not None:
            header['AUTOFWHM'] = (self.width_change_pct, 'Estimated width change (%) vs top 5%')
        header.add_history('Auto: largest score gap >=12% of top 5% mean, excluding tails.')
        if self.concentration_change_pct is None:
            header.add_history('Core unavailable. Require mean score >=90% of top 5% mean.')
        else:
            header.add_history('Check every ranked prefix from the top 5% through the limit.')
            header.add_history('Require >=95% of top 5% concentration at radii 3/10 input px.')
            header.add_history('Widths and concentration use previews before outlier rejection.')

    @classmethod
    def from_header(cls, header):
        return cls(header['NCOMBINE'], header['AUTON'], header['AUTOGAP'] or None,
                   header.get('AUTOCONC'), header.get('AUTOFWHM'), header.get('AUTOVER', 1))

    @property
    def summary(self):
        gap = f'Quality drop after {self.gap}' if self.gap else 'No clear quality drop'
        if self.concentration_change_pct is None:
            return f'{gap}. Used scores only. Width unavailable.'
        width = ('Width unavailable' if self.width_change_pct is None else
                 f'Estimated core width {self.width_change_pct:+.1f}%')
        return (f'{gap}. {width}, concentration {self.concentration_change_pct:+.1f}% '
                'vs top 5% of scored frames, before outlier rejection. Blends can affect the estimate.')


def _patch(result, read, rank, x, y, side):
    if read is None:
        key = (rank, slice(y,y+side), slice(x,x+side))
        return result._values[key], result._weights[key]
    index = int(result.ranked_indices[rank])
    frame = read(index)
    matrix = result._matrices[index]
    scale = result.output_scale
    origin = np.asarray(result._metadata['origin_xy']) + np.array([x,y])*scale
    if result.method == 'mean':
        pair = resample_frame(frame, matrix, (side,side), origin)
    else:
        from .drizzling import drizzle_frame
        # Map the output square back to an input bounding box. Include a halo
        # for the drop corners and Drizzle's local pixel-map derivatives.
        corners = origin + np.array([[0,0],[side,0],[0,side],[side,side]])*scale
        xy = (corners-matrix[:2,2]) @ np.linalg.inv(matrix[:2,:2]).T
        left,bottom = np.maximum(0, np.floor(xy.min(axis=0)).astype(int)-4)
        right,top = np.ceil(xy.max(axis=0)).astype(int)+5
        cut = frame[bottom:top,left:right]
        if min(cut.shape) < 3:
            return 0., 0.
        local = matrix.copy()
        local[:2,2] += matrix[:2,:2] @ [left,bottom]
        pair = drizzle_frame(cut, local, (side,side), origin, scale, result.pixfrac)
    return tuple(np.asarray(a, np.float32) for a in pair)


def _concentration(image, sky_mask, core_mask, outer_mask):
    sky = image[sky_mask]
    if not np.isfinite(sky).all():
        sky = sky[np.isfinite(sky)]
        if not sky.size:
            return None
    # Boolean indexing already made a copy, so partition it in place.
    background = np.median(sky, overwrite_input=True)
    core = image[core_mask] - background
    outer = image[outer_mask] - background
    # Sparse drizzle holes can masquerade as changes in concentration.
    if not np.isfinite(outer).all():
        for pixels in (core, outer):
            missing = ~np.isfinite(pixels)
            if missing.sum() > .05*pixels.size:
                return None
            pixels[missing] = 0.
    flux = outer.sum()
    fraction = core.sum()/flux if flux > 0 else 0
    return float(fraction) if np.isfinite(fraction) and fraction > 0 else None


def _width(image, scale):
    xy = (image.shape[0]//2,)*2
    fit = star_width(image, xy, scale=scale)
    return None if 'error' in fit else math.sqrt(fit['major']*fit['minor'])


def select_auto(result):
    from .compact import prepared_source
    table = result.diagnostics
    scores = dict(zip(map(int, table['frame_index']), np.ma.filled(table['quality'], np.nan)))
    ranked = np.array([scores[int(i)] for i in result.ranked_indices], dtype=float)
    n = int(np.isfinite(ranked).sum())
    if not n or not np.isfinite(ranked[:n]).all() or np.any(ranked[:n] <= 0):
        raise ValueError('Auto needs ranked exposures with positive quality scores. '
                         'Use an explicit percentage such as 100 for unranked data.')
    q = ranked[:n]
    first = (n+19)//20
    baseline = q[:first].mean()
    gaps = (q[:-1]-q[1:])/baseline
    ranks = np.arange(1,n)
    eligible = np.flatnonzero((ranks>=first) & (ranks<=n-first) & (gaps>=.12))
    gap = int(eligible[np.argmax(gaps[eligible])]+1) if len(eligible) else None
    limit = gap or n

    def score_only():
        means = np.cumsum(q[:limit])/np.arange(1,limit+1)
        count = int(np.flatnonzero(means >= .90*baseline)[-1]+1)
        return AutoSelection(count, n, gap, None, None)

    meta = result._metadata
    xy = meta.get('reference_xy')
    scale = result.output_scale
    if xy is None or meta['config']['model']=='none' or not .1 <= scale <= 2:
        return score_only()
    centre = np.rint((np.asarray(xy)-meta['origin_xy'])/scale).astype(int)
    radius = math.ceil(15/scale)
    x,y = centre-radius
    side = 2*radius+1
    height,width = meta['output_shape']
    if min(x,y)<0 or x+side>width or y+side>height:
        return score_only()
    yy,xx = np.indices((side,side))-radius
    radii = np.hypot(xx,yy)*scale
    masks = (radii>=13, radii<=3, radii<=10)
    total = np.zeros((side,side))
    weights = np.zeros_like(total)
    image = np.empty_like(total)
    chosen = np.empty_like(total)
    source = prepared_source(result) if result.storage=='compact' else nullcontext()
    stage = 'Checking Auto core previews'
    result._report(stage, 0, limit)
    with source as read:
        for i in range(limit):
            values, weight = _patch(result, read, i, x, y, side)
            total += values
            weights += weight
            k = i+1
            if k%32==0 or k==limit:
                result._report(stage, k, limit)
            if k < first:
                continue
            image.fill(np.nan)
            np.divide(total, weights, out=image, where=weights>1e-8)
            fraction = _concentration(image, *masks)
            if k == first:
                if fraction is None:
                    return score_only()
                initial = fraction
                initial_width = _width(image, scale)
            # A later exposure can restore concentration after a temporary dip.
            if fraction is not None and fraction >= .95*initial:
                count, final = k, fraction
                chosen[:] = image
    width = _width(chosen, scale)
    change = 100*(width/initial_width-1) if width and initial_width else None
    return AutoSelection(count, n, gap, 100*(final/initial-1), change)
