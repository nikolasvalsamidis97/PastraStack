"""Translate the CDS I/355/gaiadr3 mirror without changing epoch or units.

Column descriptions: https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=I/355/gaiadr3
Use the published ICRS J2016 positions, never the CDS-added J2000 columns.
"""
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

from .astrometry import CalibrationError, CatalogueCoverageError, STRICT_RUWE

ENDPOINT = 'https://vizier.cfa.harvard.edu/viz-bin/votable'
COLUMNS = {
    'Source': 'source_id', 'RA_ICRS': 'ra', 'DE_ICRS': 'dec',
    'pmRA': 'pmra', 'pmDE': 'pmdec', 'e_RA_ICRS': 'ra_error', 'e_DE_ICRS': 'dec_error',
    'e_pmRA': 'pmra_error', 'e_pmDE': 'pmdec_error', 'Plx': 'parallax', 'e_Plx': 'parallax_error',
    'RADEcor': 'ra_dec_corr', 'RApmRAcor': 'ra_pmra_corr', 'RApmDEcor': 'ra_pmdec_corr',
    'DEpmRAcor': 'dec_pmra_corr', 'DEpmDEcor': 'dec_pmdec_corr', 'pmRApmDEcor': 'pmra_pmdec_corr',
    'RAPlxcor': 'ra_parallax_corr', 'DEPlxcor': 'dec_parallax_corr',
    'PlxpmRAcor': 'parallax_pmra_corr', 'PlxpmDEcor': 'parallax_pmdec_corr',
    'Gmag': 'phot_g_mean_mag', 'RUWE': 'ruwe',
}
UNITS = {'ra': u.deg, 'dec': u.deg, 'pmra': u.mas/u.yr, 'pmdec': u.mas/u.yr,
         'ra_error': u.mas, 'dec_error': u.mas, 'pmra_error': u.mas/u.yr,
         'pmdec_error': u.mas/u.yr, 'parallax': u.mas, 'parallax_error': u.mas,
         'phot_g_mean_mag': u.mag}


def parameters(ra, dec, radius_arcmin, magnitude, ruwe_limit=STRICT_RUWE):
    return {'-source': 'I/355/gaiadr3', '-c': f'{ra:.10f} {dec:+.10f}',
            '-c.rm': f'{radius_arcmin:.10f}', '-out': ','.join(COLUMNS), '-out.max': '5001',
            '-out.form': 'VOTable', '-sort': 'Gmag', 'Gmag': f'<={magnitude:.4f}', 'RUWE': f'<{ruwe_limit}'}


def normalize(document, center, radius_arcmin, magnitude, ruwe_limit=STRICT_RUWE):
    source = document.get_first_table()
    if source.name != 'I/355/gaiadr3':
        raise CalibrationError('VizieR returned a different catalogue; Gaia DR3 is required.')
    systems = list(document.coordinate_systems)
    for resource in document.resources:
        systems.extend(resource.coordinate_systems)
    systems = {system.ID: system for system in systems}
    for name in ('RA_ICRS', 'DE_ICRS'):
        field = next((field for field in source.fields if field.name == name), None)
        frame = systems.get(field.ref) if field is not None else None
        try:
            epoch = float(str(frame.epoch).lstrip('Jj')) if frame is not None else np.nan
        except ValueError:
            epoch = np.nan
        if frame is None or (frame.system or '').upper() != 'ICRS' or epoch != 2016.:
            raise CalibrationError('VizieR Gaia coordinates must identify the ICRS J2016 epoch.')
    table = source.to_table(use_names_over_ids=True)
    if not all(name in table.colnames for name in COLUMNS):
        raise CalibrationError('VizieR Gaia response is missing required astrometry/covariance columns.')
    # Check the raw row count before filtering; never accept a silently capped cone.
    if len(table) > 5000:
        raise CatalogueCoverageError('More than 5000 Gaia sources; reduce the search radius or magnitude limit.')
    table = table[list(COLUMNS)].copy()
    table.rename_columns(list(COLUMNS), list(COLUMNS.values()))
    for name, unit in UNITS.items():
        try:
            if table[name].unit is None: raise ValueError('Missing unit')
            table[name].convert_unit_to(unit)
        except (ValueError, u.UnitConversionError) as exc:
            raise CalibrationError(f'Unexpected VizieR unit for {name}.') from exc
    if table['source_id'].dtype.kind not in 'iu' or np.any(np.ma.getmaskarray(table['source_id'])):
        raise CalibrationError('VizieR Gaia identifiers must be unmasked integers.')
    table['ref_epoch'] = np.full(len(table), 2016.)
    def values(name):
        return np.asarray(np.ma.filled(np.ma.asarray(table[name], dtype=float), np.nan))
    good = np.ones(len(table), bool)
    for name in ('ra', 'dec', 'pmra', 'pmdec', 'phot_g_mean_mag', 'ruwe'):
        good &= np.isfinite(values(name))
    good &= (values('phot_g_mean_mag') <= magnitude) & (values('ruwe') < ruwe_limit)
    table = table[good]
    sky = SkyCoord(table['ra'], table['dec'])
    table = table[sky.separation(center).arcmin <= radius_arcmin+1e-8]
    table.sort('phot_g_mean_mag')
    return table
