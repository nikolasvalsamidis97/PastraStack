"""Portable same-session cluster pixel scales, without transferring sky WCS.

Scales are stored per unbinned detector pixel. Only isotropic binning is
supported. A transferred scale does not determine target pointing or north.
"""
import json
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.time import Time

SCHEMA = 'pastrastack.scale-calibration.v1'


def observation_header(path, header=None):
    merged = fits.Header()
    for name in ('source_header.txt', 'observation_header.txt'):
        candidate = Path(path).parent / name
        if candidate.is_file():
            merged.update(fits.Header.fromtextfile(candidate))
    merged.update(fits.getheader(path) if header is None else header)
    return merged


def context(header):
    from .auto_calibration import _effective_header
    header = _effective_header(header, Path('calibration'))
    def first(keys, default=''):
        return next((header[k] for k in keys if k in header and str(header[k]).strip()), default)
    x = float(first(('XBINNING', 'HBIN', 'CCDXBIN'), 1))
    y = float(first(('YBINNING', 'VBIN', 'CCDYBIN'), x))
    output = float(header.get('OUTSCALE', 1))
    if not np.isfinite([x, y, output]).all() or min(x, y, output) <= 0 or x != y:
        raise ValueError('Scale transfer requires positive output scale and equal x/y binning.')
    date = str(first(('DATE-OBS',), ''))
    if not date and 'MJD-OBS' in header:
        date = Time(header['MJD-OBS'], format='mjd').utc.isot
    if date:
        Time(date)  # Reject malformed dates before writing reusable calibration.
    return dict(date=date, telescope=str(first(('TELESCOP',))),
                instrument=str(first(('INSTRUME',))), detector=str(first(('DETECTOR', 'DETNAME', 'CAMERA'))),
                filter=str(first(('FILTER', 'FILTER1'))), pixel_factor=x*output,
                binning_known=any(k in header for k in ('XBINNING','HBIN','CCDXBIN')) and any(k in header for k in ('YBINNING','VBIN','CCDYBIN')),
                output_scale_known='OUTSCALE' in header)


def create_profile(solution, header, source, points):
    from .binary_psf import reference_stars
    if len(solution.matches) < 3:
        raise ValueError('Use at least three Gaia-matched cluster stars for a reusable scale calibration.')
    ctx = context(header)
    if not ctx['date']:
        raise ValueError('An observation date is required for a same-night calibration.')
    refs = reference_stars(points, source=source, matches=solution.matches)
    refs = refs[refs['matched']]
    rows = [{key: (row[key].item() if hasattr(row[key], 'item') else row[key]) for key in refs.colnames} for row in refs]
    return dict(schema=SCHEMA, context=ctx, source=str(Path(source).resolve()),
                relaxed_matches=getattr(solution, 'catalogue_info', {}).get('relaxed_matches', 0),
                detector_scale=solution.scale_arcsec/ctx['pixel_factor'],
                detector_scale_std=solution.scale_std/ctx['pixel_factor'],
                reference_stars=rows, mode='scale-only')


def validate(profile):
    if profile.get('schema') != SCHEMA or profile.get('mode') != 'scale-only':
        raise ValueError('Not a supported PastraStack scale calibration.')
    values = [profile['detector_scale'], profile['detector_scale_std'], profile['context']['pixel_factor']]
    if not np.isfinite(values).all() or values[0] <= 0 or values[1] < 0 or values[2] <= 0:
        raise ValueError('Invalid calibration scale or uncertainty.')
    if not profile['context'].get('date') or len(profile.get('reference_stars', [])) < 3:
        raise ValueError('The calibration needs a date and at least three reference stars.')
    Time(profile['context']['date'])
    return profile


def save_profile(profile, path):
    validate(profile)
    # Explicit exclusive creation avoids silently replacing a night's reference.
    with Path(path).open('x') as stream:
        json.dump(profile, stream, indent=2)
    return Path(path)


def load_profile(path):
    if Path(path).stat().st_size > 5_000_000:
        raise ValueError('Calibration file is unexpectedly large.')
    try:
        return validate(json.loads(Path(path).read_text()))
    except (KeyError, TypeError) as exc:
        raise ValueError('Incomplete scale calibration file.') from exc


def compatibility(profile, header):
    """Return mismatches/unknowns for review; never infer optical equivalence."""
    validate(profile)
    target, origin = context(header), profile['context']
    issues = []
    if 'confirmed_output_scale' in origin:
        issues.append(f"Cluster pixel width manually set to {origin['confirmed_output_scale']} × native.")
    if profile.get('relaxed_matches'):
        issues.append('The cluster used a relaxed Gaia RUWE filter. Verify the scale independently.')
    if not origin.get('binning_known') or not target['binning_known']:
        issues.append('Missing detector binning is treated as 1; verify the images are unbinned.')
    if not origin.get('output_scale_known') or not target['output_scale_known']:
        issues.append('Missing OUTSCALE is treated as a native grid; verify no unrecorded resampling.')
    if not target['date']:
        issues.append('Target observation date is missing.')
    elif abs((Time(target['date'])-Time(origin['date'])).to_value('hour')) > 18:
        issues.append('The observations are more than 18 hours apart.')
    for key in ('telescope', 'instrument', 'detector', 'filter'):
        a, b = origin.get(key, ''), target[key]
        if a and b and a.casefold() != b.casefold():
            issues.append(f'{key.title()} differs: {a} / {b}.')
        elif not a or not b:
            issues.append(f'{key.title()} is not recorded for both images.')
    return issues


def apply_profile(profile, header):
    validate(profile)
    factor = context(header)['pixel_factor']
    return dict(scale_std=profile['detector_scale_std']*factor, north_std=0.,
                calibration_scale=profile['detector_scale']*factor, scale_only=True)


def discover(directory, header):
    """Bounded local discovery: image folder and three ancestors, no tree scan."""
    candidates = []
    for folder in [Path(directory), *list(Path(directory).parents)[:3]]:
        for path in sorted(folder.glob('*.pastracal.json'))[:50]:
            try:
                profile = load_profile(path)
                a, b = context(header), profile['context']
                if a['date'] and abs((Time(a['date'])-Time(b['date'])).to_value('hour')) <= 18:
                    if not any(a[k] and b.get(k) and a[k].casefold() != b[k].casefold() for k in ('telescope','instrument','detector','filter')):
                        candidates.append(path)
            except (OSError, ValueError, KeyError, TypeError):
                continue
    return candidates


def save_scaled_fits(source, profile, header, destination):
    """Copy pixels and existing target WCS intact; store scale and provenance."""
    from astropy.table import Table
    errors = apply_profile(profile, header)
    with fits.open(source, memmap=False) as original:
        hdus = fits.HDUList([h.copy() for h in original if h.name != 'SCALECAL'])
    h = hdus[0].header
    h['ASTMODE'] = ('SCALE', 'Cluster scale only; no sky transfer')
    h['ASTSCALE'] = (errors['calibration_scale'], 'Measured arcsec per output pixel')
    h['ASTSERR'] = (errors['scale_std'], 'Formal scale standard deviation')
    h['SCLFILE'] = profile['source']
    if 'confirmed_output_scale' in profile['context']:
        h['SCLOUT'] = (profile['context']['confirmed_output_scale'], 'Manually specified cluster OUTSCALE')
    if profile.get('relaxed_matches'):
        h.add_history('Cluster used a relaxed Gaia RUWE filter. Verify scale independently.')
    h.add_history('Cluster scale transferred; no cluster sky coordinates or north copied.')
    hdus.append(fits.BinTableHDU(Table(rows=profile['reference_stars']), name='SCALECAL'))
    hdus.writeto(destination, checksum=True, overwrite=False)
    return Path(destination)
