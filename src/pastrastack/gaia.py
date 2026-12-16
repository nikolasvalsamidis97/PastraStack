"""Bounded HTTPS Gaia DR3 queries, explicit epoch handling and reusable cache."""
from email.utils import parsedate_to_datetime
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json
import os
import ssl
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import certifi
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse
from astropy.table import Table

from .astrometry import (CalibrationError, CatalogueCoverageError, InsufficientSources,
                         NoPatternMatch, RELAXED_RUWE, STRICT_RUWE, solve_astrometry)
from . import _gaia_vizier as vizier

# ARI's /tap now serves DR4; DR3 has a separate service. AIP's synchronous
# endpoint currently returns a maintenance page/405, so do not query it.
ENDPOINTS = (vizier.ENDPOINT,
             'https://gea.esac.esa.int/tap-server/tap/sync',
             'https://gaia.ari.uni-heidelberg.de/dr3_tap/sync')
# Avoid repeated button presses hammering a service that requested a cooldown.
_COOLDOWNS = {}
_MAX_RETRY_WAIT = 10.
_TRANSIENT_STATUS = (429, 502, 503, 504)
COLUMNS = ('source_id,ra,dec,ref_epoch,pmra,pmdec,ra_error,dec_error,pmra_error,pmdec_error,'
           'parallax,parallax_error,ra_dec_corr,ra_pmra_corr,ra_pmdec_corr,dec_pmra_corr,'
           'dec_pmdec_corr,pmra_pmdec_corr,ra_parallax_corr,dec_parallax_corr,'
           'parallax_pmra_corr,parallax_pmdec_corr,phot_g_mean_mag,ruwe')


def _download(url, data=None, limit=8_000_000):
    request=urllib.request.Request(url,data=data,headers={'User-Agent':'PastraStack Gaia DR3 calibration'})
    with urllib.request.urlopen(request,timeout=25,context=ssl.create_default_context(cafile=certifi.where())) as response:
        raw=response.read(limit+1)
    if len(raw)>limit:
        raise CalibrationError('Catalogue response is too large; reduce the search radius or magnitude limit.')
    return raw


def resolve_field(value):
    """Comma-separated RA/Dec (degrees or hourangle/degree strings), or CDS name."""
    value=value.strip()
    if not value:
        raise CalibrationError('Enter a field centre (RA, Dec) or a target name; no coordinates were found in the header.')
    if ',' in value:
        ra,dec=value.split(',',1)
        try:
            if ':' in ra or 'h' in ra or len(ra.split())>1:
                coordinate=SkyCoord(ra.strip(),dec.strip(),unit=(u.hourangle,u.deg))
            else:
                coordinate=SkyCoord(float(ra)*u.deg,float(dec)*u.deg)
        except (ValueError,TypeError) as exc:
            raise CalibrationError('Use RA, Dec in degrees, or e.g. 13:29:52.7, +47:11:43.') from exc
        if not np.isfinite([coordinate.ra.deg,coordinate.dec.deg]).all():
            raise CalibrationError('Field coordinates must be finite.')
        return coordinate
    try:
        raw=_download('https://cds.unistra.fr/cgi-bin/nph-sesame/-oxp/~SNV?'+urllib.parse.quote(value,safe=''),limit=100000)
        tree=ET.fromstring(raw)
        ra,dec=tree.find('.//jradeg'),tree.find('.//jdedeg')
        if ra is None or dec is None:
            raise ValueError('Name not found')
        return SkyCoord(float(ra.text)*u.deg,float(dec.text)*u.deg)
    except Exception as exc:
        raise CalibrationError('Target-name lookup failed. Enter approximate RA, Dec directly instead.') from exc


def _cache_folder():
    if sys.platform=='darwin':
        return Path.home()/'Library/Caches/PastraStack/gaia_dr3'
    if sys.platform=='win32':
        return Path(os.environ.get('LOCALAPPDATA',Path.home()))/'PastraStack/Cache/gaia_dr3'
    return Path(os.environ.get('XDG_CACHE_HOME',Path.home()/'.cache'))/'pastrastack/gaia_dr3'


def _check_cancel(cancel):
    if cancel is not None and cancel.is_set():
        raise CalibrationError('Calibration cancelled.')


def _retry_delay(headers):
    """Retry-After can be seconds or an HTTP date; never shorten its delay."""
    value = headers.get('Retry-After') if headers is not None else None
    if value is not None:
        try:
            seconds = float(value)
        except (ValueError, TypeError):
            try:
                seconds = parsedate_to_datetime(value).timestamp()-time.time()
            except (ValueError, TypeError, OverflowError):
                seconds = 5.
        if np.isfinite(seconds):
            return max(0., seconds)
    return 5.


def _wait_retry(delay, cancel):
    if cancel is not None:
        if cancel.wait(delay):
            raise CalibrationError('Calibration cancelled.')
    else:
        time.sleep(delay)


def _parse_catalogue(raw, *, vizier_field=None):
    document = parse(BytesIO(raw))
    infos = list(document.infos)
    for resource in document.resources:
        infos.extend(resource.infos)
    for info in infos:
        if info.name == 'QUERY_STATUS' and info.value == 'OVERFLOW':
            raise CatalogueCoverageError('Gaia returned a truncated query; reduce the search radius or magnitude limit.')
        if info.name == 'QUERY_STATUS' and info.value == 'ERROR':
            detail = ' '.join((info.content or 'Unspecified query error').split())[:400]
            raise CalibrationError('Gaia rejected the query: '+detail)
    table = (vizier.normalize(document, *vizier_field) if vizier_field is not None else
             document.get_first_table().to_table(use_names_over_ids=True))
    for column in list(table.colnames):
        table.rename_column(column, column.lower())
    if not all(c in table.colnames for c in COLUMNS.split(',')):
        raise CalibrationError('Gaia service returned an unexpected catalogue schema.')
    if len(table) > 5000:
        raise CatalogueCoverageError('More than 5000 Gaia sources; reduce the search radius or magnitude limit.')
    if len(table) < 2:
        raise InsufficientSources('Fewer than two usable Gaia DR3 sources in the search area. Check the field centre, radius and magnitude limit. Calibration requires at least two reference stars inside the image; two-star matching also needs a known pixel scale, with provisional identification when orientation is missing.')
    return table


def _inside_cone(table, center, radius_arcmin):
    sky = SkyCoord(np.asarray(table['ra'], float), np.asarray(table['dec'], float), unit='deg')
    return sky.separation(center).arcmin <= radius_arcmin + 1e-8


def _covering_cache(cache, center, radius_arcmin, magnitude, ruwe_limit):
    """Reuse a complete, deeper cone only when it fully encloses this request."""
    try:
        paths = sorted(cache.glob('*.ecsv'),key=lambda p:p.stat().st_mtime,reverse=True)[:64]
    except OSError:
        return None
    for path in paths:
        try:
            table = Table.read(path,format='ascii.ecsv')
            meta = table.meta
            # Versioned policy ensures identical DR3 quality/proper-motion cuts.
            if meta.get('ruwe_limit', STRICT_RUWE) != ruwe_limit:
                continue
            if meta.get('cache_policy') != 1 or meta.get('magnitude_limit',0) < magnitude:
                continue
            if not all(c in table.colnames for c in COLUMNS.split(',')) or not 2<=len(table)<=5000:
                continue
            old_center = SkyCoord(meta['center_ra'],meta['center_dec'],unit='deg')
            if old_center.separation(center).arcmin+radius_arcmin > float(meta['radius_arcmin'])+1e-8:
                continue
            keep = (_inside_cone(table, center, radius_arcmin) &
                    (np.asarray(table['phot_g_mean_mag'],float) <= magnitude))
            subset = table[keep].copy()
            if len(subset) >= 2:
                subset.sort('phot_g_mean_mag')
                subset.meta.update(center_ra=float(center.ra.deg),center_dec=float(center.dec.deg),
                                   radius_arcmin=radius_arcmin,magnitude_limit=magnitude,
                                   reused_cone=True)
                return subset
        except (ValueError,TypeError,KeyError,OSError):
            continue
    return None


def query_gaia(center,radius_arcmin=30.,magnitude=18.,*,cache_dir=None,cancel=None,progress=None,relaxed=False):
    _check_cancel(cancel)
    ruwe_limit = RELAXED_RUWE if relaxed else STRICT_RUWE
    radius_arcmin,magnitude=float(radius_arcmin),float(magnitude)
    if not np.isfinite(radius_arcmin) or not 0<radius_arcmin<=60:
        raise CalibrationError('Search radius must be between 0 and 60 arcminutes.')
    if not np.isfinite(magnitude) or not 3<=magnitude<=21:
        raise CalibrationError('Gaia G magnitude limit must be between 3 and 21.')
    ra,dec=float(center.ra.deg),float(center.dec.deg)
    query=(f'SELECT TOP 5001 {COLUMNS} FROM gaiadr3.gaia_source '
           f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{radius_arcmin/60:.10f})) "
           f'AND phot_g_mean_mag <= {magnitude:.4f} AND ruwe < {ruwe_limit} '
           'AND pmra IS NOT NULL AND pmdec IS NOT NULL ORDER BY phot_g_mean_mag')
    cache=Path(cache_dir) if cache_dir is not None else _cache_folder()
    key=sha256(query.encode()).hexdigest()
    path=cache/(key+'.ecsv')
    if path.exists():
        try:
            table=Table.read(path,format='ascii.ecsv')
            if table.meta.get('query')==query and 2<=len(table)<=5000 and all(c in table.colnames for c in COLUMNS.split(',')):
                if progress: progress('Using cached Gaia DR3 catalogue')
                return table
        except (ValueError,OSError):
            pass
    table = _covering_cache(cache,center,radius_arcmin,magnitude,ruwe_limit)
    if table is not None:
        if progress: progress('Using a previously downloaded Gaia DR3 search area')
        return table
    failures = {}
    retry = []
    busy = False
    payload = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='votable', QUERY=query)).encode()

    def attempt(endpoint):
        nonlocal busy
        _check_cancel(cancel)
        host = urllib.parse.urlparse(endpoint).hostname
        remaining = _COOLDOWNS.get(endpoint, 0.)-time.monotonic()
        if remaining > 0:
            busy = True
            failures[host] = f'Service cooldown: retry in {int(np.ceil(remaining))} seconds.'
            return None
        if progress: progress('Querying Gaia DR3: '+host)
        try:
            if endpoint == vizier.ENDPOINT:
                params = vizier.parameters(ra, dec, radius_arcmin, magnitude, ruwe_limit)
                raw = _download(endpoint+'?'+urllib.parse.urlencode(params))
                field = (center, radius_arcmin, magnitude, ruwe_limit)
            else:
                raw = _download(endpoint, payload)
                field = None
            _check_cancel(cancel)
            table = _parse_catalogue(raw, vizier_field=field)
        except CatalogueCoverageError:
            # A completed query with too few/many stars is not a connection failure.
            raise
        except urllib.error.HTTPError as exc:
            if exc.code in _TRANSIENT_STATUS:
                delay = _retry_delay(exc.headers)
                _COOLDOWNS[endpoint] = time.monotonic()+delay
                busy = True
                failures[host] = f'HTTP {exc.code}: service busy; retry after {int(np.ceil(delay))} seconds.'
                if progress: progress(host+' is busy; trying another Gaia DR3 service…')
            else:
                failures[host] = f'HTTP {exc.code}: {exc.reason}'
                try:
                    document = ET.fromstring(exc.read(16000))
                    detail = next((' '.join((node.text or '').split())[:400]
                                   for node in document.iter()
                                   if node.tag.rsplit('}', 1)[-1] == 'INFO'
                                   and node.get('name') == 'QUERY_STATUS'
                                   and node.get('value') == 'ERROR'), '')
                    if detail: failures[host] += ': '+detail
                except (ET.ParseError, OSError):
                    pass
            exc.close()
            return None
        except Exception as exc:
            _check_cancel(cancel)
            failures[host] = str(exc)
            return None
        _COOLDOWNS.pop(endpoint, None)
        table.meta = {'catalogue':'Gaia DR3', 'endpoint':endpoint, 'query':query,
                      'center_ra':ra, 'center_dec':dec, 'radius_arcmin':radius_arcmin,
                      'magnitude_limit':magnitude, 'cache_policy':1, 'ruwe_limit':ruwe_limit}
        try:
            cache.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=cache, suffix='.ecsv', delete=False) as handle:
                temp = Path(handle.name)
            try:
                table.write(temp, format='ascii.ecsv', overwrite=True)
                temp.replace(path)
            finally:
                temp.unlink(missing_ok=True)
        except OSError:
            if progress: progress('Catalogue downloaded; local cache could not be written.')
        return table

    # Try each independent mirror before waiting on a busy one. Retry each busy
    # endpoint at most once, with a bounded wait; longer Retry-After values remain
    # in the cooldown map and are never bypassed by an immediate second click.
    for endpoint in ENDPOINTS:
        table = attempt(endpoint)
        if table is not None: return table
        if endpoint in _COOLDOWNS: retry.append(endpoint)
    for endpoint in retry:
        _check_cancel(cancel)
        delay = max(0., _COOLDOWNS.get(endpoint, 0.)-time.monotonic())
        if delay > _MAX_RETRY_WAIT: continue
        if progress:
            progress(f'Gaia service busy; retrying {urllib.parse.urlparse(endpoint).hostname} in {int(np.ceil(delay))} s…')
        _wait_retry(delay, cancel)
        table = attempt(endpoint)
        if table is not None: return table
    _check_cancel(cancel)
    summary = ('Gaia catalogue services are busy or temporarily unavailable (rate limit/server overload). '
               'Please wait and try Match Gaia again. Your selected stars are retained.' if busy else
               'Gaia lookup failed. Check your connection or retry later.')
    raise CalibrationError(summary+'\n'+'\n'.join(f'{host}: {message}' for host, message in failures.items()))


def match_gaia(points, center, date, shape, radius, magnitude, *, cancel=None, progress=None,
               sigma_px=None, scale_hint=None, fluxes=None, orientation_hint=None):
    """Try the requested cone first at each quality limit, then a small central field."""
    def solve(catalog, relaxed, search_radius):
        _check_cancel(cancel)
        if progress:
            progress(f'Matching {len(points)} image stars against {len(catalog)} Gaia DR3 sources '
                     f'within {search_radius:g} arcmin…')
        return solve_astrometry(points, catalog, center, date, shape, sigma_px=sigma_px,
                                scale_hint=scale_hint, cancel=cancel, fluxes=fluxes,
                                orientation_hint=orientation_hint, relaxed=relaxed)

    def attempt(relaxed):
        _check_cancel(cancel)
        catalog = query_gaia(center, radius, magnitude, cancel=cancel, progress=progress,
                             relaxed=relaxed)
        try:
            return solve(catalog, relaxed, float(radius))
        except NoPatternMatch:
            # A wide cone can swamp a small field with unrelated catalogue pairs.
            # Use one predefined pointing prior, never a scan for a lucky subset.
            _check_cancel(cancel)
            if len(points) < 4 or len(catalog) <= 120 or float(radius) <= 1:
                raise
            inner = catalog[_inside_cone(catalog, center, 1.)]
            if not 4 <= len(inner) < len(catalog):
                raise
            result = solve(inner, relaxed, 1.)
            height, width = shape
            corners = result.wcs.pixel_to_world(
                np.array([0, width, width, 0]) - .5, np.array([0, 0, height, height]) - .5)
            if len(result.matches) < 4 or not np.all(corners.separation(center).arcmin <= 1.):
                raise
            result.catalogue_info['match_radius_arcmin'] = 1.
            result.warnings.append(
                f'Used the central 1 arcmin after the {float(radius):g} arcmin search failed. '
                'Verify the supplied field centre.')
            return result

    try:
        return attempt(False)
    except (InsufficientSources, NoPatternMatch):
        if len(points) < 3:
            raise
    _check_cancel(cancel)
    if progress:
        progress(f'No standard match. Retrying with Gaia RUWE < {RELAXED_RUWE}…')
    return attempt(True)
