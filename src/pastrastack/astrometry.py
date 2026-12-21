"""Gaia-based, distortion-free astrometric calibration of a single stacked image.

Coordinates are zero-based OUTPUT pixels. Fits use a four-parameter similarity
and either parity, never an unconstrained three-star affine fit. Reported errors
are conditional formal 1-sigma errors, not an external accuracy certification.
"""
from dataclasses import dataclass
from itertools import combinations
from math import comb
from pathlib import Path
import re

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.spatial import cKDTree


STRICT_RUWE = 1.4
RELAXED_RUWE = 1.8


class CalibrationError(ValueError):
    pass


class CatalogueCoverageError(CalibrationError):
    """The catalogue responded, but this cone cannot support calibration."""


class InsufficientSources(CatalogueCoverageError):
    """The cone has too few usable sources for a match."""


class NoPatternMatch(CalibrationError):
    """No candidate passed verification, as distinct from ambiguous matches."""


def search_hints(header, shape, source_header=None):
    """Editable (arcsec/output pixel, radius/arcmin) from real WCS only.

    Prefer the output WCS. Older stacks keep the input WCS in a companion
    header; scale it once by OUTSCALE. Neither hint is a fitted calibration.
    The cone allows a factor of two in scale plus 30 arcsec pointing margin.
    """
    from .single_image import header_pixel_scale
    for candidate, factor in ((header, 1.), (source_header, header.get('OUTSCALE'))):
        if candidate is None or factor is None or candidate.get('ASTPROV', False):
            continue
        try:
            factor = float(factor)
            scales = header_pixel_scale(candidate)
            if scales is None or not np.isfinite(factor) or factor <= 0:
                continue
            scales = np.asarray(scales)*factor
            scale = float(np.sqrt(np.prod(scales)))
            # Include an off-centre WCS reference pixel, when present.
            w = WCS(candidate, naxis=2).celestial
            size = np.array([candidate.get('NAXIS1', shape[1]),
                             candidate.get('NAXIS2', shape[0])], dtype=float)
            reference = w.wcs.crpix-1
            reach = np.maximum(abs(reference), abs(size-1-reference))
            radius = max(np.linalg.norm(reach*scales/factor),
                         np.linalg.norm(np.asarray(shape[::-1])*scales)/2)
            if not np.isfinite(radius):
                continue
            return scale, float(np.clip((2*radius+30)/60, 1, 60))
        except (ValueError, TypeError, OverflowError):
            continue
    return None, 30.


def field_hint(header):
    """Use WCS axis ordering, not an assumption that CRVAL1 is always RA."""
    try:
        w = WCS(header).celestial
        if w.has_celestial:
            return f'{w.wcs.crval[w.wcs.lng]:.8f}, {w.wcs.crval[w.wcs.lat]:.8f}'
    except (ValueError, TypeError):
        pass
    for ra, dec in [('RA', 'DEC'), ('OBJCTRA', 'OBJCTDEC')]:
        if ra in header and dec in header:
            return f'{header[ra]}, {header[dec]}'
    return str(header.get('OBJECT', '')).strip()


def header_orientation_hint(header, source_header=None):
    """Approximate east/north arcsec per output pixel, never a calibration.

    Source-header orientation survives alignment to a reference exposure; its
    pixel scale must include the output/input sampling factor exactly once.
    """
    if header.get('ASTPROV', False) or header.get('ASTMODE') == 'SCALE':
        return None
    for candidate, factor in ((header, 1.), (source_header, header.get('OUTSCALE'))):
        if (candidate is None or factor is None or candidate.get('ASTPROV', False)
                or candidate.get('ASTMODE') == 'SCALE'):
            continue
        try:
            factor = float(factor)
            w = WCS(candidate, naxis=2).celestial
            if not w.has_celestial or not np.isfinite(factor) or factor <= 0:
                continue
            p = w.wcs.crpix-1
            sky = w.pixel_to_world(*p).icrs
            tangent = _tangent(sky)
            pixels = p + np.array([[0., 0.], [1., 0.], [0., 1.]])
            plane = np.column_stack(tangent.world_to_pixel(w.pixel_to_world(*pixels.T).icrs))
            matrix = (plane[1:]-plane[0]).T*factor
            if np.isfinite(matrix).all() and abs(np.linalg.det(matrix)) > 1e-16:
                return matrix
        except (ValueError, TypeError, AttributeError):
            continue
    return None


def centroid(image, xy, radius=10):
    """Local elliptical Gaussian centre with a residual-based error and pixel floor."""
    x, y = map(float, xy)
    h, w = image.shape
    ix, iy = int(round(x)), int(round(y))
    x1, x2 = max(0, ix-radius), min(w, ix+radius+1)
    y1, y2 = max(0, iy-radius), min(h, iy+radius+1)
    patch = np.asarray(image[y1:y2, x1:x2], float)
    yy, xx = np.mgrid[y1:y2, x1:x2]
    valid = np.isfinite(patch)
    if valid.sum() < 30:
        raise CalibrationError('Not enough finite pixels around this star.')
    z, xx, yy = patch[valid], xx[valid], yy[valid]
    background = np.median(z)
    amp = z.max()-background
    if amp <= 0:
        raise CalibrationError('No stellar peak near that position.')
    peak = np.argmax(z)
    px, py = float(xx[peak]), float(yy[peak])
    def residual(p):
        a, cx, cy, sx, sy, angle, bg = p
        dx, dy = xx-cx, yy-cy
        ca, sa = np.cos(angle), np.sin(angle)
        return bg+a*np.exp(-.5*((ca*dx+sa*dy)**2/sx**2+(-sa*dx+ca*dy)**2/sy**2))-z
    fit = least_squares(residual, [amp, px, py, 2, 2, 0, background],
                        bounds=([0, x1, y1, .6, .6, -np.pi, -np.inf],
                                [np.inf, x2-1, y2-1, radius, radius, np.pi, np.inf]), max_nfev=150)
    if not fit.success or np.linalg.norm(fit.x[1:3]-[x,y]) > radius*.8:
        raise CalibrationError('Could not measure a stable star centre. Click closer to an isolated star.')
    cov = np.linalg.pinv(fit.jac.T@fit.jac)*np.sum(fit.fun**2)/max(1, len(z)-7)
    sigma = max(.05, float(np.sqrt(max(cov[1,1],cov[2,2],0))))
    if sigma > 2 or max(fit.x[3:5]) >= radius*.95:
        raise CalibrationError('This source is too broad or poorly centred; choose an isolated star.')
    return {'x': float(fit.x[1]), 'y': float(fit.x[2]), 'sigma_px': sigma,
            'flux': float(2*np.pi*fit.x[0]*fit.x[3]*fit.x[4])}


def _compact_peak(image, xy):
    """Fit a compact peak above a locally tilted halo, or return None."""
    x, y = np.rint(xy).astype(int)
    h, w = image.shape
    if min(x, y, w-1-x, h-1-y) < 4:
        return None
    # A local maximum within three pixels prevents sliding along a bright
    # primary's halo. Centre the patch on the peak, independent of click jitter.
    window = image[y-4:y+5, x-4:x+5]
    if not np.isfinite(window).all():
        return None
    j, i = np.unravel_index(window.argmax(), window.shape)
    px, py = x+i-4, y+j-4
    if np.hypot(px-xy[0], py-xy[1]) > 3 or min(px, py, w-1-px, h-1-py) < 5:
        return None
    patch = np.asarray(image[py-5:py+6, px-5:px+6], float)
    if not np.isfinite(patch).all():
        return None
    yy, xx = np.mgrid[-5:6, -5:6]
    bg = np.median(patch)
    amplitude = patch[5, 5]-bg
    if amplitude <= 0:
        return None

    def residual(p):
        a, dx, dy, width, level, gx, gy = p
        peak = a*np.exp(-.5*((xx-dx)**2+(yy-dy)**2)/width**2)
        return (level+gx*xx+gy*yy+peak-patch).ravel()

    fit = least_squares(residual, [amplitude, 0, 0, 1.5, bg, 0, 0],
                        bounds=([0, -1.5, -1.5, .5, -np.inf, -np.inf, -np.inf],
                                [np.inf, 1.5, 1.5, 3, np.inf, np.inf, np.inf]), max_nfev=100)
    a, dx, dy, width = fit.x[:4]
    variance = fit.fun@fit.fun/(patch.size-len(fit.x))
    # Reject isolated bad pixels, diffuse structure and insignificant bumps.
    if (not fit.success or not .65 < width < 2.95 or np.hypot(dx, dy) >= 1.5
            or a < 5*np.sqrt(variance)):
        return None
    cov = np.linalg.pinv(fit.jac.T@fit.jac)*variance
    sigma = float(np.sqrt(max(cov[1, 1], cov[2, 2], 0)))
    if not np.isfinite(sigma) or sigma > .5:
        return None
    return dict(x=float(px+dx), y=float(py+dy), sigma_px=max(.05, sigma),
                flux=float(2*np.pi*a*width**2))


def astrometric_centroid(image, xy):
    """Keep the original centre for isolated stars and retry failed clicks locally."""
    try:
        return centroid(image, xy)
    except CalibrationError:
        faint = _compact_peak(image, xy)
        if faint is None:
            raise
        return faint


def find_astrometry_stars(image, cancel=None):
    """Retry sparse fields with halo subtraction only for candidate discovery."""
    from .detection import DetectionConfig, detect_stars
    from scipy.ndimage import gaussian_filter
    points = []

    def check_cancel():
        if cancel is not None and cancel.is_set():
            raise CalibrationError('Star detection cancelled.')

    def collect(candidates, measure):
        for xy in candidates.xy:
            check_cancel()
            try:
                point = measure(image, xy)
            except CalibrationError:
                continue
            if point is None or any(np.hypot(point['x']-p['x'], point['y']-p['y']) < 2 for p in points):
                continue
            points.append(point)
            if len(points) == 30:
                break

    check_cancel()
    stars = detect_stars(image, DetectionConfig(max_stars=30))
    collect(stars, astrometric_centroid)
    if len(points) < 2 and np.isfinite(stars.background):
        check_cancel()
        clean = np.where(np.isfinite(image), image, stars.background)
        detail = image-gaussian_filter(clean, 3)
        config = DetectionConfig(max_stars=30, smoothing_sigma=1, min_separation=8, centroid_radius=3)
        collect(detect_stars(detail, config), _compact_peak)
    return points


def _tangent(center):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN','DEC--TAN']
    w.wcs.crval = [center.ra.deg,center.dec.deg]
    w.wcs.crpix = [1,1]
    w.wcs.cd = np.eye(2)/3600
    return w


def catalogue_at_epoch(table, date, center, *, relaxed=False):
    """Propagate 5-parameter covariance, linear angular motion and annual parallax.

Geocentric annual parallax uses Astropy's built-in solar-system ephemeris.
Perspective acceleration, topocentric parallax and refraction are not modelled.
"""
    epoch = Time(date)
    required = ['ra','dec','pmra','pmdec','ref_epoch','ra_error','dec_error',
                'pmra_error','pmdec_error','parallax','parallax_error','source_id']
    for key in required:
        if key not in table.colnames:
            raise CalibrationError(f'Catalogue is missing {key}.')
    def values(key):
        return np.asarray(np.ma.filled(np.ma.asarray(table[key], dtype=float), np.nan))
    good = np.ones(len(table), bool)
    for key in required[:-1]:
        good &= np.isfinite(values(key))
    for key in ('ra_error','dec_error','pmra_error','pmdec_error','parallax_error'):
        good &= values(key) > 0
    names = ['ra','dec','pmra','pmdec','parallax']
    for i, a in enumerate(names):
        for b in names[:i]:
            key = next((k for k in (a+'_'+b+'_corr',b+'_'+a+'_corr') if k in table.colnames), None)
            if key is None:
                raise CalibrationError(f'Catalogue is missing correlation {a}/{b}.')
            good &= np.isfinite(values(key)) & (np.abs(values(key)) <= 1)
    if relaxed and 'ruwe' not in table.colnames:
        raise CalibrationError('Relaxed Gaia filtering requires a RUWE column.')
    if 'ruwe' in table.colnames:
        good &= np.isfinite(values('ruwe')) & (values('ruwe') < (RELAXED_RUWE if relaxed else STRICT_RUWE))
    table = table[good].copy()
    if len(table) < 2:
        raise InsufficientSources('Fewer than two Gaia stars with usable astrometry in this field.')
    ra, dec = np.deg2rad(values('ra')), np.deg2rad(values('dec'))
    east = np.column_stack((-np.sin(ra),np.cos(ra),np.zeros(len(ra))))
    north = np.column_stack((-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)))
    direction = np.column_stack((np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)))
    earth = get_body_barycentric('earth', epoch).xyz.to_value(u.au)
    factors = np.column_stack((-east@earth, -north@earth))
    dt = epoch.tcb.jyear-values('ref_epoch')
    offsets = np.column_stack((dt*values('pmra'),dt*values('pmdec')))+factors*values('parallax')[:,None]
    shifted = direction+(offsets[:,0,None]*east+offsets[:,1,None]*north)*u.mas.to(u.rad)
    sky = SkyCoord(x=shifted[:,0],y=shifted[:,1],z=shifted[:,2],representation_type='cartesian',frame='icrs')
    sky = SkyCoord(sky.spherical.lon,sky.spherical.lat)
    tangent = _tangent(center)
    plane = np.column_stack(tangent.world_to_pixel(sky))
    # Covariance order: alpha*cos(delta), delta, mu_alpha*, mu_delta, parallax.
    errors = np.column_stack([values(k+'_error') for k in names])
    cov = np.zeros((len(table),5,5))
    for i, a in enumerate(names):
        cov[:,i,i] = errors[:,i]**2
        for j in range(i):
            b = names[j]
            key = next((k for k in (a+'_'+b+'_corr',b+'_'+a+'_corr') if k in table.colnames), None)
            if key is None:
                raise CalibrationError(f'Catalogue is missing correlation {a}/{b}.')
            corr = values(key)
            cov[:,i,j] = cov[:,j,i] = corr*errors[:,i]*errors[:,j]
    transform = np.zeros((len(table),2,5))
    transform[:,0,0] = transform[:,1,1] = 1
    transform[:,0,2] = transform[:,1,3] = dt
    transform[:,:,4] = factors
    angular_cov = transform@cov@transform.transpose(0,2,1)/1e6  # arcsec²
    # Rotate local east/north uncertainties into this common tangent plane.
    jac = np.empty((len(table),2,2))
    for j, pa in enumerate((90,0)):
        near = sky.directional_offset_by(pa*u.deg,.01*u.arcsec)
        jac[:,:,j] = (np.column_stack(tangent.world_to_pixel(near))-plane)/.01
    plane_cov = jac@angular_cov@jac.transpose(0,2,1)
    return table, sky, plane, plane_cov


def _design(points, origin, parity):
    x, y = (points-origin).T
    x = x*parity
    a = np.zeros((len(points),2,4))
    a[:,0,0], a[:,0,1], a[:,0,2] = x,-y,1
    a[:,1,0], a[:,1,1], a[:,1,3] = y,x,1
    return a


def _matrix(beta, parity):
    a,b = beta[:2]
    return np.array([[a*parity,-b],[b*parity,a]])


def _geometry(points):
    if len(points) < 2:
        raise CalibrationError('Use at least two well-separated stars.')
    if len(points) == 2:
        if np.linalg.norm(points[1]-points[0]) < 1:
            raise CalibrationError('The two reference stars must be distinct and at least one pixel apart.')
        return
    s = np.linalg.svd(points-np.mean(points,axis=0),compute_uv=False)
    if s[0]<=0 or s[1]/s[0]<.05:
        raise CalibrationError('Use at least three well-separated, non-collinear stars.')


def _triangles(points, ids=None):
    if ids is None:
        ids = np.asarray(list(combinations(range(len(points)),3)),int)
    tri = points[ids]
    lengths = np.stack([np.linalg.norm(tri[:,1]-tri[:,2],axis=1),
                        np.linalg.norm(tri[:,0]-tri[:,2],axis=1),
                        np.linalg.norm(tri[:,0]-tri[:,1],axis=1)],axis=1)
    order = np.argsort(lengths,axis=1)
    lengths = np.take_along_axis(lengths,order,axis=1)
    ids = np.take_along_axis(ids,order,axis=1)
    area = np.abs((tri[:,1,0]-tri[:,0,0])*(tri[:,2,1]-tri[:,0,1])-
                  (tri[:,1,1]-tri[:,0,1])*(tri[:,2,0]-tri[:,0,0]))
    keep = (lengths[:,0]>.05*lengths[:,2]) & (area>.04*lengths[:,2]**2)
    return ids[keep], lengths[keep,:2]/lengths[keep,2,None]


def _catalogue_triangles(plane):
    """Bright wide-field triangles plus local patterns throughout the cone.

    A bounded multi-scale neighbourhood bank includes faint stars without
    building all O(N**3) catalogue triples. Image triangles remain exhaustive.
    """
    n = len(plane)
    banks = [np.asarray(list(combinations(range(min(n,120)),3)), dtype=int)]
    if n > 120:
        neighbours = cKDTree(plane).query(plane, k=min(n,33))[1]
        for stride in (1, 2, 4):
            nearby = neighbours[:, 1:1+8*stride:stride]
            for a,b in combinations(range(nearby.shape[1]),2):
                banks.append(np.column_stack((np.arange(n),nearby[:,a],nearby[:,b])))
    ids = np.unique(np.sort(np.concatenate(banks),axis=1),axis=0)
    return _triangles(plane, ids)


def _brightness_scatter(pairs, fluxes, magnitudes):
    """Robust magnitude residual after a free zero point; never a geometry substitute."""
    if fluxes is None or magnitudes is None:
        return np.nan
    flux = np.asarray(fluxes)[pairs[:,0]]
    mag = np.asarray(magnitudes)[pairs[:,1]]
    valid = np.isfinite(flux) & (flux > 0) & np.isfinite(mag)
    if valid.sum() < 4 or np.ptp(mag[valid]) < 1.:
        return np.nan
    difference = -2.5*np.log10(flux[valid])-mag[valid]
    return float(1.4826*np.median(abs(difference-np.median(difference))))


def _pairs(predicted, catalogue, radius, tree=None):
    distance, index = (tree if tree is not None else cKDTree(catalogue)).query(predicted)
    pairs, used = [], set()
    for i in np.argsort(distance):
        if distance[i] <= radius and index[i] not in used:
            pairs.append((int(i),int(index[i])))
            used.add(index[i])
    return np.asarray(sorted(pairs),int).reshape(-1,2)


def _minimum_matches(count):
    # Unmatched clicks must not raise the required consensus. Three references
    # remain available explicitly; otherwise require an independent fourth star.
    return count if count in (2, 3) else 4


def _catalogue_density(plane):
    # Use the densest local neighbourhood, not a bounding box whose empty
    # regions would make clustered catalogues appear artificially sparse.
    neighbours = min(8, len(plane))
    distances = cKDTree(plane).query(plane, k=neighbours)[0][:, -1]
    return float(np.max((neighbours-1)/(np.pi*np.maximum(distances, 1e-12)**2)))


def _small_consensus_verified(design, plane, pairs, tolerance_px, density):
    """For a small consensus, each star must be predicted by the other stars.

    A loose four-star coincidence in a dense catalogue can otherwise beat the
    real three-star pattern. Use a stricter independent prediction check until
    six counterparts support the solution, with a screen for chance patterns.
    """
    # Two-star matches have no independent residual check.
    if len(pairs) in (2, 3) or len(pairs) >= 6:
        return True
    a, target = design[pairs[:, 0]], plane[pairs[:, 1]]
    radius = 0.
    for held_out in range(len(pairs)):
        keep = np.arange(len(pairs)) != held_out
        beta = np.linalg.lstsq(a[keep].reshape(-1, 4), target[keep].ravel(), rcond=None)[0]
        scale = np.hypot(*beta[:2])
        error = np.linalg.norm(a[held_out] @ beta - target[held_out])
        if scale <= 0 or error > .5*tolerance_px*scale:
            return False
        radius = max(radius, error, .1*scale)
    # Conservative chance-coincidence screen for weak blind solutions. Two
    # pairs determine a similarity; the remaining matches must support it.
    # Account for the possible image/catalogue anchor pairs and either parity.
    # This is a rejection heuristic, not a calibrated probability of correctness.
    n, m, count = len(design), len(plane), len(pairs)
    trials = comb(n, 2)*m*(m-1)
    chance = -np.expm1(-np.pi*radius**2*density)
    return trials*comb(n-2, count-2)*chance**(count-2) < .01


# Conservative candidate gates, not calibrated identification probabilities.
PAIR_SCALE_TOLERANCE = .10
PAIR_MAG_TOLERANCE = .75


def _match_provisional_pair(points, plane, scale_hint, fluxes, magnitudes, cancel):
    """Require a unique directed pair using separation and differential magnitude.

    Brightness is only supporting evidence across different passbands. Search
    every source in the supplied cone; do not rank away another admissible pair
    or use an exactly fitted residual as evidence. Reflection remains unresolved.
    """
    if scale_hint is None:
        raise CalibrationError('Two-star matching without FITS orientation needs a known pixel scale. '
                               'Enter arcsec per output pixel or apply Cluster pixel scale.')
    flux = np.asarray(fluxes, float)
    mag = np.asarray(magnitudes, float)
    if (flux.shape != (2,) or not np.isfinite(flux).all() or np.any(flux <= 0)
            or mag.shape != (len(plane),)):
        raise CalibrationError('Provisional two-star matching needs two positive, finite brightness '
                               'measurements and Gaia G magnitudes. Reselect isolated, unsaturated stars.')
    expected = float(np.linalg.norm(points[1]-points[0])*scale_hint)
    delta_mag = float(-2.5*(np.log10(flux[1])-np.log10(flux[0])))
    tree = cKDTree(plane)
    candidates = []
    for i, point in enumerate(plane):
        if cancel and cancel.is_set():
            raise CalibrationError('Calibration cancelled.')
        ids = np.asarray(tree.query_ball_point(point, (1+PAIR_SCALE_TOLERANCE)*expected), int)
        distances = np.linalg.norm(plane[ids]-point, axis=1)
        usable = ((ids != i) & (distances >= (1-PAIR_SCALE_TOLERANCE)*expected)
                  & np.isfinite(mag[i]) & np.isfinite(mag[ids])
                  & (abs((mag[ids]-mag[i])-delta_mag) <= PAIR_MAG_TOLERANCE))
        candidates.extend((i, int(j)) for j in ids[usable])
        if len(candidates) > 1:
            raise CalibrationError('Ambiguous provisional two-star Gaia match: multiple pairs or '
                                   'brightness assignments agree within 10% separation and 0.75 mag. '
                                   'Narrow the search area or select a third star; no identification was accepted.')
    if not candidates:
        raise CalibrationError(f'No provisional two-star Gaia pair agrees with {expected:.3f} arcsec '
                               f'separation (±10%) and relative brightness ΔG={delta_mag:.2f} mag '
                               '(±0.75 mag). Check scale, field centre, saturation and filter differences. '
                               'Gaia may not resolve both components or provide usable astrometry for them.')
    # This parity is only an internal representative. Both reflected solutions
    # are retained by solve_astrometry; neither is an established sky mapping.
    return np.column_stack(([0, 1], candidates[0])), 1


def _match_two_stars(points, plane, orientation_hint, scale_hint, cancel, fluxes=None, magnitudes=None):
    """A unique header-guided pair, not a blind two-point pattern solution.

    Two points leave a reflection ambiguity and fit every catalogue pair exactly.
    Keep the header parity and admit only separations within 20% and directions
    within 20 degrees of its prediction. Never select one of several admissible
    pairs by its (necessarily zero) fitted residual.
    """
    if orientation_hint is None:
        return _match_provisional_pair(points, plane, scale_hint, fluxes, magnitudes, cancel)
    matrix = np.asarray(orientation_hint, float)
    if matrix.shape != (2, 2) or not np.isfinite(matrix).all() or abs(np.linalg.det(matrix)) < 1e-16:
        raise CalibrationError('Two-star orientation hint must be a nonsingular finite 2-by-2 matrix.')
    if scale_hint is not None:
        matrix = matrix*(scale_hint/np.sqrt(abs(np.linalg.det(matrix))))
    expected = matrix @ (points[1]-points[0])
    length = np.linalg.norm(expected)
    tree = cKDTree(plane)
    candidates = []
    for i, point in enumerate(plane):
        if cancel and cancel.is_set():
            raise CalibrationError('Calibration cancelled.')
        ids = np.asarray(tree.query_ball_point(point, 1.2*length), int)
        vectors = plane[ids]-point
        lengths = np.linalg.norm(vectors, axis=1)
        usable = (lengths >= .8*length) & (vectors @ expected >= np.cos(np.deg2rad(20))*lengths*length)
        candidates.extend((i, int(j)) for j in ids[usable])
        if len(candidates) > 1:
            raise CalibrationError('Ambiguous two-star Gaia match: more than one pair fits the header hints. '
                                   'Narrow the search area or select more stars.')
    if not candidates:
        raise CalibrationError('No two-star Gaia pair agrees with the FITS orientation and approximate scale. '
                               'Check the field centre and scale, or select more stars.')
    return np.column_stack(([0, 1], candidates[0])), int(np.sign(np.linalg.det(matrix)))


def match_stars(points, plane, scale_hint=None, tolerance_px=2., cancel=None,
                *, fluxes=None, magnitudes=None, orientation_hint=None):
    """Multi-scale triangle hypotheses, independent verification and brightness check."""
    points, plane = np.asarray(points,float), np.asarray(plane,float)
    _geometry(points)
    if len(points)>30:
        raise CalibrationError('Select no more than 30 distinct stars for this solver.')
    if len(plane)<min(3, len(points)):
        raise InsufficientSources('Not enough catalogue stars.')
    if scale_hint is not None and (not np.isfinite(scale_hint) or scale_hint<=0):
        raise CalibrationError('Approximate scale must be positive, in arcsec per output pixel.')
    if cancel and cancel.is_set():
        raise CalibrationError('Calibration cancelled.')
    if len(points) == 2:
        return _match_two_stars(points, plane, orientation_hint, scale_hint, cancel, fluxes, magnitudes)
    ci, cd = _catalogue_triangles(plane)
    pi, pd = _triangles(points)
    if not len(ci) or not len(pi):
        raise CalibrationError('The selected/catalogue stars do not form usable triangles.')
    d, candidates = cKDTree(cd).query(pd,k=min(32,len(ci)),distance_upper_bound=.015)
    if d.ndim == 1:
        d,candidates = d[:,None],candidates[:,None]
    origin = np.mean(points,axis=0)
    designs = {p:_design(points,origin,p) for p in (1,-1)}
    minimum = _minimum_matches(len(points))
    density = _catalogue_density(plane)
    tree = cKDTree(plane)
    solutions = {}
    for row in range(len(pi)):
        if cancel and cancel.is_set():
            raise CalibrationError('Calibration cancelled.')
        targets = plane[ci[candidates[row][np.isfinite(d[row])]]]
        if not len(targets):
            continue
        for parity, design in designs.items():
            seed = design[pi[row]].reshape(-1,4)
            betas = targets.reshape(-1,6) @ np.linalg.pinv(seed).T
            scales = np.hypot(betas[:,0],betas[:,1])
            errors = np.linalg.norm((betas @ seed.T).reshape(-1,3,2)-targets,axis=2).max(axis=1)
            usable = (scales > 0) & (errors <= tolerance_px*scales)
            if scale_hint is not None:
                usable &= (scales > .5*scale_hint) & (scales < 2*scale_hint)
            for beta, scale in zip(betas[usable],scales[usable]):
                pairs = _pairs(design@beta,plane,tolerance_px*scale,tree)
                if len(pairs)<minimum:
                    continue
                for _ in range(3):
                    beta = np.linalg.lstsq(design[pairs[:,0]].reshape(-1,4),plane[pairs[:,1]].ravel(),rcond=None)[0]
                    scale = np.hypot(*beta[:2])
                    updated = _pairs(design@beta,plane,tolerance_px*scale,tree)
                    if np.array_equal(updated,pairs):
                        break
                    pairs = updated
                    if len(pairs)<minimum:
                        break
                if len(pairs)<minimum:
                    continue
                # Refit the final association before measuring its residual.
                beta = np.linalg.lstsq(design[pairs[:,0]].reshape(-1,4),plane[pairs[:,1]].ravel(),rcond=None)[0]
                scale = np.hypot(*beta[:2])
                if not _small_consensus_verified(design, plane, pairs, tolerance_px, density):
                    continue
                rms = float(np.sqrt(np.mean(np.sum((design[pairs[:,0]]@beta-plane[pairs[:,1]])**2,axis=1)))/scale)
                key = (parity,tuple(map(tuple,pairs)))
                solutions[key]=(len(pairs),rms,parity,pairs)
    if not solutions:
        raise NoPatternMatch('No consistent Gaia match. The catalogue was retrieved, but no verified star pattern was found. Select isolated stars spread across the image. For a small field with a known centre, narrow the radius in Search options.')
    ranked = sorted(solutions.values(),key=lambda s:(-s[0],s[1]))
    best = ranked[0]
    contenders = [best] + [other for other in ranked[1:]
                          if other[0]==best[0] and other[1]<=max(.15,best[1]*2)]
    if len(contenders)>1:
        # Only strong relative photometric evidence may resolve geometric ties.
        # Filters, saturation and variable stars otherwise make this inconclusive.
        scores = np.array([_brightness_scatter(s[3],fluxes,magnitudes) for s in contenders])
        winner = int(np.nanargmin(scores)) if np.isfinite(scores).any() else 0
        others = np.delete(scores,winner)
        if not (np.isfinite(scores).all() and scores[winner]<.35 and np.all(others>1.0)):
            raise CalibrationError('Ambiguous Gaia match. Select more stars or narrow the field estimate.')
        best = contenders[winner]
    return best[3],best[2]


def _fit(points, plane, sigma, cat_cov, origin, parity):
    design = _design(points,origin,parity)
    beta = np.linalg.lstsq(design.reshape(-1,4),plane.ravel(),rcond=None)[0]
    for _ in range(4):
        covariance = cat_cov+np.eye(2)[None,:,:]*(sigma*np.hypot(*beta[:2]))[:,None,None]**2
        weight = np.linalg.inv(covariance)
        normal = np.einsum('nki,nkl,nlj->ij',design,weight,design)
        rhs = np.einsum('nki,nkl,nl->i',design,weight,plane)
        beta = np.linalg.solve(normal,rhs)
    residual = design@beta-plane
    chi2 = float(np.einsum('ni,nij,nj',residual,weight,residual))
    dof = 2*len(points)-4
    reduced = chi2/dof if dof > 0 else np.nan
    covariance = np.linalg.inv(normal)*(max(1.,reduced) if dof > 0 else 1.)
    return beta,covariance,residual,reduced


def _wcs(beta,origin,parity,center):
    w = _tangent(center)
    m = _matrix(beta,parity)
    w.wcs.cd = m/3600
    w.wcs.crpix = origin-np.linalg.solve(m,beta[2:])+1
    w.wcs.radesys = 'ICRS'
    return w


def _metrics(w, location):
    sky = w.pixel_to_world(*location)
    east = sky.directional_offset_by(90*u.deg,.1*u.arcsec)
    north = sky.directional_offset_by(0*u.deg,.1*u.arcsec)
    e = np.asarray(w.world_to_pixel(east))-location
    n = np.asarray(w.world_to_pixel(north))-location
    scale = .1/np.sqrt(abs(np.linalg.det(np.column_stack((e,n)))))
    angle = np.degrees(np.arctan2(n[0],n[1]))
    return scale,angle


@dataclass
class AstrometricSolution:
    wcs: WCS
    scale_arcsec: float
    scale_std: float
    north_deg: float
    north_std: float
    rms_arcsec: float
    matches: Table
    covariance: np.ndarray
    warnings: list
    epoch: str
    parity: int
    reduced_chi2: float
    catalogue_info: dict
    provisional: bool = False
    alternate_wcs: WCS | None = None

    @property
    def celestial_wcs(self):
        """A sky mapping only when parity is constrained by data or header."""
        return None if self.provisional else self.wcs


def solve_astrometry(points, catalogue, center, date, shape, *, sigma_px=None, scale_hint=None, cancel=None, fluxes=None, orientation_hint=None, relaxed=False):
    points = np.asarray(points,float)
    if points.ndim!=2 or points.shape[1]!=2 or not np.isfinite(points).all():
        raise CalibrationError('Star coordinates must be finite x/y pairs.')
    _geometry(points)
    if len(shape)!=2 or min(shape)<=0 or np.any(points<0) or np.any(points[:,0]>=shape[1]) or np.any(points[:,1]>=shape[0]):
        raise CalibrationError('Star coordinates must lie inside the selected stacked image.')
    sigma = np.full(len(points),.1) if sigma_px is None else np.asarray(sigma_px,float)
    if sigma.shape!=(len(points),) or not np.isfinite(sigma).all() or np.any(sigma<=0):
        raise CalibrationError('Centroid uncertainties must be positive and finite.')
    table,sky,plane,cat_cov = catalogue_at_epoch(catalogue,date,center,relaxed=relaxed)
    if fluxes is not None:
        fluxes = np.asarray(fluxes,float)
        if fluxes.shape != (len(points),):
            raise CalibrationError('Provide one brightness measurement per selected star.')
    magnitudes = np.asarray(table['phot_g_mean_mag'],float) if 'phot_g_mean_mag' in table.colnames else None
    try:
        pairs,parity = match_stars(points,plane,scale_hint,cancel=cancel,fluxes=fluxes,magnitudes=magnitudes,
                                  orientation_hint=orientation_hint)
    except NoPatternMatch:
        # Header scales are hints, not measurements; an inaccurate hint must not
        # exclude a verified geometric solution. Never retry cancellation/ambiguity.
        if scale_hint is None:
            raise
        pairs,parity = match_stars(points,plane,cancel=cancel,fluxes=fluxes,magnitudes=magnitudes)
    origin = np.array([(shape[1]-1)/2,(shape[0]-1)/2])
    for _ in range(4):
        ii,jj = pairs.T
        _geometry(points[ii])
        beta,cov,residual,chi2 = _fit(points[ii],plane[jj],sigma[ii],cat_cov[jj],origin,parity)
        lengths = np.linalg.norm(residual,axis=1)
        scale = np.hypot(*beta[:2])
        median = np.median(lengths)
        cutoff = max(.5*scale,median+4*1.4826*np.median(abs(lengths-median)))
        keep = lengths<=cutoff
        if keep.all():
            break
        if keep.sum()<_minimum_matches(len(points)):
            raise CalibrationError('Too many inconsistent stars after fitting; choose isolated reference stars.')
        pairs = pairs[keep]
    ii,jj=pairs.T
    if not _small_consensus_verified(_design(points, origin, parity), plane, pairs, 2., _catalogue_density(plane)):
        raise CalibrationError('Too few independently consistent Gaia matches. Select more isolated stars.')
    beta,cov,residual,chi2 = _fit(points[ii],plane[jj],sigma[ii],cat_cov[jj],origin,parity)
    w = _wcs(beta,origin,parity,center)
    scale,north = _metrics(w,origin)
    draws = np.random.default_rng(42).multivariate_normal(beta,cov,size=256)
    metrics = np.array([_metrics(_wcs(b,origin,parity,center),origin) for b in draws])
    scale_std = np.std(metrics[:,0],ddof=1)
    north_std = np.std((metrics[:,1]-north+180)%360-180,ddof=1)
    fitted = w.pixel_to_world(points[ii,0],points[ii,1])
    predicted = np.column_stack(w.world_to_pixel(sky[jj]))
    matched = Table(dict(image_index=ii+1,source_id=np.asarray(table['source_id'][jj],np.int64),
                         x=points[ii,0],y=points[ii,1],sigma_px=sigma[ii],
                         gaia_ra=sky[jj].ra.deg,gaia_dec=sky[jj].dec.deg,
                         fitted_ra=fitted.ra.deg,fitted_dec=fitted.dec.deg,
                         predicted_x=predicted[:,0],predicted_y=predicted[:,1],
                         residual_arcsec=np.linalg.norm(residual,axis=1)))
    for key in table.colnames:
        if key not in matched.colnames:
            matched[key] = table[key][jj]
    for key in ('x','y','sigma_px','predicted_x','predicted_y'):
        matched[key].unit = u.pix
    for key in ('gaia_ra','gaia_dec','fitted_ra','fitted_dec'):
        matched[key].unit = u.deg
    matched['residual_arcsec'].unit = u.arcsec
    warnings = ['Formal 1-sigma errors only; distortion, atmospheric refraction and perspective acceleration are not modelled.']
    provisional = len(ii) == 2 and orientation_hint is None
    alternate = None
    if provisional:
        alternate_beta = _fit(points[ii],plane[jj],sigma[ii],cat_cov[jj],origin,-parity)[0]
        alternate = _wcs(alternate_beta,origin,-parity,center)
        observed_delta = -2.5*np.log10(fluxes[ii[1]]/fluxes[ii[0]])
        catalog_delta = magnitudes[jj[1]]-magnitudes[jj[0]]
        expected = np.linalg.norm(points[ii[1]]-points[ii[0]])*scale_hint
        measured = np.linalg.norm(plane[jj[1]]-plane[jj[0]])
        warnings.insert(0, 'Provisional two-star identification: mirror parity is ambiguous. '
                        'North, position angles and sky coordinates away from the reference stars are unavailable. '
                        'Add a third non-collinear star or a reliable FITS orientation.')
        warnings.append(f'Separation: expected {expected:.3f}, Gaia {measured:.3f} arcsec; '
                        f'relative brightness: image {observed_delta:.2f}, Gaia G {catalog_delta:.2f} mag. '
                        'Filter differences, saturation, variability and binary orbital motion can affect this comparison.')
    if len(ii) == 2:
        warnings.append(('Two-star provisional fit: both mirror parities remain possible. ' if provisional else
                        'Two-star header-guided fit: parity comes from the FITS orientation. ') +
                        'Zero residual is guaranteed, not independent validation; reduced chi-square is undefined. '
                        'Uncertainties propagate input errors only and assume the identification and parity are correct.')
    scatter = _brightness_scatter(pairs,fluxes,magnitudes)
    if np.isfinite(scatter):
        if scatter > 1.:
            warnings.append(f'Relative brightness differs from Gaia G (scatter {scatter:.2f} mag); check saturation, filter differences or incorrect identifications.')
        else:
            warnings.append(f'Relative brightness check: {scatter:.2f} mag scatter after a free zero point (supporting evidence only).')
    if len(ii)<6:
        warnings.append('Fewer than six matches: weak independent validation. Add more well-spread stars.')
    if len(ii)<len(points):
        warnings.append(f'{len(points)-len(ii)} selected sources were not used.')
    if chi2>4:
        warnings.append('Residuals exceed measurement errors; reported errors were inflated by reduced chi-square.')
    info = dict(table.meta)
    if relaxed:
        count = int(np.count_nonzero(matched['ruwe'] >= STRICT_RUWE))
        info.update(ruwe_limit=RELAXED_RUWE, relaxed_matches=count)
        warnings.insert(0, f'Relaxed Gaia filter (RUWE < {RELAXED_RUWE}). '
                        f'{count} of {len(matched)} matches have RUWE >= {STRICT_RUWE}. '
                        'Astrometry may be less reliable. Verify the calibration independently.')
    return AstrometricSolution(w,scale,float(scale_std),north,float(north_std),
                               float(np.sqrt(np.mean(np.sum(residual**2,axis=1)))),matched,cov,warnings,
                               Time(date).utc.isot,parity,chi2,info,provisional,alternate)


def save_solution(source, solution, destination=None):
    """New FITS only: image values/ancillary HDUs unchanged, celestial WCS replaced."""
    source=Path(source)
    destination=Path(destination) if destination else source.with_name(source.stem+'_astrometry.fits')
    if destination.exists() or destination.resolve()==source.resolve():
        raise FileExistsError('Choose a new filename; existing images are never overwritten.')
    with fits.open(source,memmap=False) as original:
        hdus=fits.HDUList([h.copy() for h in original if h.name not in ('ASTROMETRY','ASTROCOV')])
    header=hdus[0].header
    for key in list(header):
        if re.fullmatch(r'(CRPIX|CRVAL|CTYPE|CUNIT|CDELT|CROTA)\d+[A-Z]?|(CD|PC|PV|PS)\d+_\d+[A-Z]?|[AB]P?_\d+_\d+|[AB]P?_ORDER|(WCSAXES|WCSNAME|LONPOLE|LATPOLE|RADESYS|EQUINOX)[A-Z]?',key):
            del header[key]
    if solution.provisional:
        header.update(WCS(naxis=2).to_header())
        # Alternative WCS hypotheses never become the default celestial WCS.
        header.update(solution.wcs.to_header(relax=True, key='A'))
        header.update(solution.alternate_wcs.to_header(relax=True, key='B'))
        header['WCSNAMEA'] = 'Provisional pair: parity +1'
        header['WCSNAMEB'] = 'Provisional pair: parity -1'
    else:
        header.update(solution.wcs.to_header(relax=True))
    header['ASTMODE'] = ('SCALE' if solution.provisional else 'WCS', 'Scale only if parity unresolved')
    header['ASTPROV'] = (solution.provisional, 'Provisional pair; mirror parity unresolved')
    for key,value,comment in [('ASTSCALE',solution.scale_arcsec,'arcsec/output pixel at image centre'),
                              ('ASTSERR',solution.scale_std,'formal 1-sigma scale error'),
                              ('ASTNORTH',None if solution.provisional else solution.north_deg,'deg from +y toward +x, origin lower'),
                              ('ASTNERR',0. if solution.provisional else solution.north_std,'formal 1-sigma north angle error [deg]'),
                              ('ASTRMS',solution.rms_arcsec,'RMS radial residual [arcsec]'),
                              ('ASTNMAT',len(solution.matches),'matched Gaia DR3 stars'),
                              ('ASTPAR',0 if solution.provisional else solution.parity,'similarity parity; 0 means unresolved'),
                              ('ASTCHI2',solution.reduced_chi2 if np.isfinite(solution.reduced_chi2) else None,'reduced chi-square; undefined for two stars'),
                              ('ASTEPOCH',solution.epoch,'UTC observation epoch used'),
                              ('ASTCAT','Gaia DR3','reference catalogue')]:
        header[key]=(value,comment)
    header['ASTSRV'] = solution.catalogue_info.get('endpoint','User-supplied catalogue')
    if 'query' in solution.catalogue_info:
        header['ASTQUERY'] = solution.catalogue_info['query']
    for note in solution.warnings:
        header.add_history(note)
    header.add_history('Gaia DR3: linear proper motion and geocentric annual parallax applied.')
    hdus.append(fits.BinTableHDU(solution.matches,name='ASTROMETRY'))
    covariance=fits.ImageHDU(solution.covariance,name='ASTROCOV')
    covariance.header['XORIGIN']=(hdus[0].data.shape[1]-1)/2
    covariance.header['YORIGIN']=(hdus[0].data.shape[0]-1)/2
    covariance.header['PARITY']=solution.parity
    covariance.header['PARAMS']='a,b,tx,ty; output pixels -> tangent arcsec'
    hdus.append(covariance)
    hdus.writeto(destination,checksum=True)
    hdus.close()
    return destination
