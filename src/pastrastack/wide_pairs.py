"""Resolved-pair centroids and equal-aperture photometry, without a PSF template.

Inspired by supplied wide_pairs.py. Local clipped planar backgrounds replace
its unexplained constant 2.3. All coordinates here are zero-based x/y.
"""
from itertools import combinations
import numpy as np

from .astrometry import centroid
from .binary_psf import BinaryFit, PSFFitError, _image, _positions


def measure_wide(image, components, *, aperture_radius=10., sky_inner=15.,
                 sky_outer=25., search_radius=4., cancel=None, progress=None):
    image = _image(image)
    positions = _positions(components, image.shape)
    if len(positions) != 2:
        raise PSFFitError('Wide binary measurements require exactly two component selections.')
    if (not np.isfinite([aperture_radius, sky_inner, sky_outer, search_radius]).all()
            or not 5 <= aperture_radius < sky_inner < sky_outer <= 150
            or not 0 < search_radius <= 20):
        raise PSFFitError('Use 5 ≤ aperture radius < sky inner < sky outer ≤ 150 pixels; search radius must be 0–20.')
    measured = []
    for point in positions:
        if cancel is not None and cancel.is_set(): raise PSFFitError('Measurement cancelled.')
        p = centroid(image, point, radius=min(10, int(aperture_radius)))
        if np.max(abs(np.array([p['x'], p['y']])-point)) > search_radius:
            raise PSFFitError('A centroid moved beyond the search radius; select closer to the stellar core.')
        measured.append(p)
    xy = np.array([[p['x'], p['y']] for p in measured])
    if any(np.linalg.norm(a-b) <= 2*sky_outer+1 for a, b in combinations(xy, 2)):
        raise PSFFitError('Sky annuli overlap. Reduce aperture/sky radii, or classify overlapping stars as a close binary.')
    fluxes = []
    covariance = np.zeros((6, 6))
    for i, (x, y) in enumerate(xy):
        if cancel is not None and cancel.is_set(): raise PSFFitError('Measurement cancelled.')
        r = int(np.ceil(sky_outer))+1
        ix, iy = int(round(x)), int(round(y))
        if ix-r < 0 or iy-r < 0 or ix+r >= image.shape[1] or iy+r >= image.shape[0]:
            raise PSFFitError('A sky annulus reaches the image edge. Reduce its size or choose another image.')
        patch = image[iy-r:iy+r+1, ix-r:ix+r+1]
        yy, xx = np.mgrid[iy-r:iy+r+1, ix-r:ix+r+1]
        dx, dy = xx-x, yy-y
        distance = np.hypot(dx, dy)
        annulus = (distance >= sky_inner) & (distance <= sky_outer) & np.isfinite(patch)
        original_count = np.count_nonzero((distance >= sky_inner) & (distance <= sky_outer))
        if annulus.sum() < max(30, .8*original_count):
            raise PSFFitError('Too many missing pixels in the sky annulus.')
        design = np.stack((np.ones(patch.shape), dx, dy), axis=-1)
        for _ in range(4):
            a, z = design[annulus], patch[annulus]
            if len(z) < max(30, .5*original_count):
                raise PSFFitError('Too few clean sky pixels after clipping.')
            beta = np.linalg.lstsq(a, z, rcond=None)[0]
            residual = patch-np.einsum('ijk,k->ij', design, beta)
            centre = np.median(residual[annulus])
            sigma = 1.4826*np.median(abs(residual[annulus]-centre))
            floor = 100*np.finfo(float).eps*max(1., float(np.max(abs(z))))
            sigma = max(sigma, floor)
            keep = annulus & (abs(residual-centre) <= 4*sigma)
            if np.array_equal(keep, annulus): break
            annulus = keep
        a, z = design[annulus], patch[annulus]
        beta = np.linalg.lstsq(a, z, rcond=None)[0]
        background = np.einsum('ijk,k->ij', design, beta)
        sky_variance = float(np.sum((z-a@beta)**2)/max(1, len(z)-3))
        # 8x8 fractional pixel areas avoid phase-dependent integer aperture sums.
        weights = np.zeros(patch.shape)
        for ox in (np.arange(8)+.5)/8-.5:
            for oy in (np.arange(8)+.5)/8-.5:
                weights += (dx+ox)**2+(dy+oy)**2 <= aperture_radius**2
        weights /= 64
        used = weights > 0
        if not np.isfinite(patch[used]).all():
            raise PSFFitError('Missing pixels in a stellar aperture; photometry would lose flux.')
        flux = float(np.sum(weights[used]*(patch-background)[used]))
        if flux <= 0: raise PSFFitError('A background-subtracted aperture has nonpositive flux.')
        # Independent sky noise + uncertainty of the fitted background plane.
        b = np.einsum('ij,ijk->k', weights, design)
        variance = sky_variance*(np.sum(weights**2)+b@np.linalg.inv(a.T@a)@b)
        covariance[3*i, 3*i] = variance
        covariance[3*i+1, 3*i+1] = covariance[3*i+2, 3*i+2] = measured[i]['sigma_px']**2
        fluxes.append(flux)
        if progress: progress(dict(component=i+1, total=2, x=x, y=y, flux=flux))
    empty = np.empty((0, 0))
    warning = ('Equal-aperture flux ratio; inspect stellar wings and sky annuli. Formal flux errors use local sky noise only; '
               'source shot noise, aperture/centroid covariance, correlated stacking noise and aperture corrections are not included.')
    return BinaryFit(xy, np.array(fluxes), covariance, empty, empty, empty, (0, 0),
                     (np.nan, np.nan), 0, 0., np.nan, 2, [warning], method='wide_aperture',
                     metadata=dict(aperture_radius_pixel=float(aperture_radius), sky_inner_pixel=float(sky_inner),
                                   sky_outer_pixel=float(sky_outer), uncertainty_model='formal; sky-only flux noise; centroid fit with 0.05 pixel floor'))
