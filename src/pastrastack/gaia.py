"""Bounded HTTPS Gaia DR3 queries, explicit epoch handling and reusable cache."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json
import os
import ssl
import sys
import tempfile
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import certifi
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse
from astropy.table import Table

from .astrometry import CalibrationError

ENDPOINTS = ('https://gea.esac.esa.int/tap-server/tap/sync', 'https://gaia.aip.de/tap/sync')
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


def query_gaia(center,radius_arcmin=30.,magnitude=18.,*,cache_dir=None,cancel=None,progress=None):
    radius_arcmin,magnitude=float(radius_arcmin),float(magnitude)
    if not np.isfinite(radius_arcmin) or not 0<radius_arcmin<=60:
        raise CalibrationError('Search radius must be between 0 and 60 arcminutes.')
    if not np.isfinite(magnitude) or not 3<=magnitude<=21:
        raise CalibrationError('Gaia G magnitude limit must be between 3 and 21.')
    ra,dec=float(center.ra.deg),float(center.dec.deg)
    query=(f'SELECT TOP 5001 {COLUMNS} FROM gaiadr3.gaia_source '
           f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{radius_arcmin/60:.10f})) "
           f'AND phot_g_mean_mag <= {magnitude:.4f} AND ruwe < 1.4 '
           'AND pmra IS NOT NULL AND pmdec IS NOT NULL ORDER BY phot_g_mean_mag')
    cache=Path(cache_dir) if cache_dir is not None else _cache_folder()
    key=sha256(query.encode()).hexdigest()
    path=cache/(key+'.ecsv')
    if path.exists():
        try:
            table=Table.read(path,format='ascii.ecsv')
            if table.meta.get('query')==query and all(c in table.colnames for c in COLUMNS.split(',')):
                if progress: progress('Using cached Gaia DR3 catalogue')
                return table
        except (ValueError,OSError):
            pass
    failures=[]
    payload=urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='votable',QUERY=query)).encode()
    for endpoint in ENDPOINTS:
        if cancel and cancel.is_set():
            raise CalibrationError('Calibration cancelled.')
        if progress: progress('Querying Gaia DR3: '+urllib.parse.urlparse(endpoint).hostname)
        try:
            raw=_download(endpoint,payload)
            document=parse(BytesIO(raw))
            # Detect TAP truncation and service errors, even when HTTP returned 200.
            infos=list(document.infos)
            for resource in document.resources:
                infos.extend(resource.infos)
            if any(info.name=='QUERY_STATUS' and info.value in ('ERROR','OVERFLOW') for info in infos):
                raise CalibrationError('Gaia returned a truncated or failed query; narrow the field.')
            table=document.get_first_table().to_table(use_names_over_ids=True)
            for column in list(table.colnames):
                table.rename_column(column,column.lower())
            if not all(c in table.colnames for c in COLUMNS.split(',')):
                raise CalibrationError('Gaia service returned an unexpected catalogue schema.')
            if len(table)>5000:
                raise CalibrationError('More than 5000 Gaia sources; narrow the field or lower the magnitude limit.')
            if len(table)<3:
                raise CalibrationError('Fewer than three usable Gaia DR3 sources. Increase the search area or magnitude limit.')
            table.meta={'catalogue':'Gaia DR3','endpoint':endpoint,'query':query,
                        'center_ra':ra,'center_dec':dec,'radius_arcmin':radius_arcmin}
            try:
                cache.mkdir(parents=True,exist_ok=True)
                with tempfile.NamedTemporaryFile(dir=cache,suffix='.ecsv',delete=False) as handle:
                    temp=Path(handle.name)
                try:
                    table.write(temp,format='ascii.ecsv',overwrite=True)
                    temp.replace(path)
                finally:
                    temp.unlink(missing_ok=True)
            except OSError:
                if progress: progress('Catalogue downloaded; local cache could not be written.')
            return table
        except Exception as exc:
            failures.append(f'{urllib.parse.urlparse(endpoint).hostname}: {exc}')
    raise CalibrationError('Gaia lookup failed. Check your connection or retry later.\n'+'\n'.join(failures))
