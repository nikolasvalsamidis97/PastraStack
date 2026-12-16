"""Discover labelled calibration data and build reusable detector masters.

No image-content classification or nearest-date guessing. Multiple compatible
settings/nights require explicit master paths or a more narrowly organised folder.
"""

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
import tempfile
import warnings

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clip
from astropy.table import Table

from .calibration import _load_calibration, _matching_headers, _check_dark


_CACHE_DIR = 'PastraStack_masters'
_ALGORITHM = 'sigma3-mad5-mean-flat-per-frame-median-v2'
_TILE_BYTES = 32 * 1024**2
_FIELDS = [('INSTRUME',), ('DETECTOR',), ('HEAD',), ('SERNO',),
           ('XBINNING', 'HBIN', 'CCDXBIN'), ('YBINNING', 'VBIN', 'CCDYBIN'),
           ('SUBRECT',), ('DETSEC',), ('CCDSEC',), ('OUTPTAMP',),
           ('GAIN',), ('EMGAIN',), ('PREAMP',), ('READMODE',), ('READTIME',),
           ('VSHIFT',), ('VCLKAMP',), ('HSSPEED',), ('VSSPEED',), ('BAYERPAT',), ('EXPTIME', 'EXPOSURE')]


@dataclass(frozen=True)
class _OptionalCalibrationFolder:
    """Internal marker: discovered candidates are optional for each science job."""
    path: str | Path


def _value(header, aliases):
    return next((header[k] for k in aliases if k in header and str(header[k]).strip()), None)


def _label(value):
    return re.sub(r'[^a-z0-9]', '', str(value).casefold())


def _units(header):
    value = _label(header.get('BUNIT', ''))
    return 'counts' if value in ('adu', 'dn', 'count', 'counts') else value


def _effective_header(header, path):
    header = header.copy()
    filter_value = _value(header, ('FILTER', 'FILTER1'))
    if filter_value is None and _label(header.get('INSTRUME', '')) in ('naosconica', 'naco', 'conica'):
        # NACO's science filter can occupy wheels 3–6. Full/empty/closed and
        # the wheel-3 neutral density elements are not observing passbands.
        # ESO association rules: observing/dfo/quality/NACO/pipeline/assoc_rules.html
        bands = {}
        for wheel in range(3, 7):
            name = _value(header, (f'ESO INS OPTI{wheel} NAME',))
            if name is None:
                continue
            label = _label(name)
            kind = str(header.get(f'ESO INS OPTI{wheel} TYPE', 'FILTER')).strip().upper()
            if kind != 'FILTER' or label in ('full', 'empty', 'closed', 'open', 'free', 'none'):
                continue
            if wheel == 3 and label in ('ndshort', 'ndlong'):
                continue
            bands[label] = str(name).strip()
        if len(bands) > 1:
            raise ValueError(f'Ambiguous NACO filter-wheel metadata: {path.name}')
        filter_value = next(iter(bands.values()), None)
    match = re.search(r'(?:^|[_\-.])SDSS?([ugriz])(?=$|[_\-.])', path.stem, re.I)
    filename_filter = 'SDSS'+match[1].lower() if match else None
    if filter_value is not None:
        compact = re.sub(r'\s+', '', str(filter_value))
        if re.fullmatch(r'SDSS?[ugriz]', compact, re.I):
            filter_value = 'SDSS'+compact[-1].lower()
        if filename_filter and _label(filter_value) != _label(filename_filter):
            raise ValueError(f'Filter header and filename disagree: {path.name}')
        header['FILTER'] = filter_value
    elif filename_filter:
        header['FILTER'] = filename_filter
    return header


def _classification(header, path):
    # Longer suffix first: a bias taken for flats must not become a science bias.
    name = path.stem.upper()
    if re.search(r'(?:^|[_\-])FLAT[_\-]BIAS(?:[_\-.].*)?$', name):
        filename_kind = 'flat_bias'
    elif name.startswith('MASTERBIAS') or re.search(r'(?:^|[_\-])BIAS(?:[_\-.].*)?$', name):
        filename_kind = 'bias'
    elif name.startswith('MASTERDARK') or re.search(r'(?:^|[_\-])DARK(?:[_\-.].*)?$', name):
        filename_kind = 'dark'
    elif name.startswith('MASTERFLAT') or re.search(r'(?:^|[_\-])FLAT(?:[_\-.].*)?$', name):
        filename_kind = 'flat'
    else:
        filename_kind = None
    types = {'bias': 'bias', 'biasframe': 'bias', 'masterbias': 'bias',
             'flatbias': 'flat_bias', 'flat': 'flat', 'flatfield': 'flat',
             'flatframe': 'flat', 'skyflat': 'flat', 'domeflat': 'flat', 'masterflat': 'flat',
             'dark': 'dark', 'darkframe': 'dark', 'masterdark': 'dark', 'light': 'science', 'object': 'science',
             'science': 'science', 'lightframe': 'science'}
    labels = [_label(header[k]) for k in ('IMAGETYP', 'OBSTYPE', 'CALTYPE') if k in header]
    header_kinds = {types[label] for label in labels if label in types}
    if header_kinds == {'bias', 'flat_bias'}:
        header_kinds = {'flat_bias'}
    if len(header_kinds) > 1:
        raise ValueError(f'Conflicting calibration type headers: {path.name}')
    header_kind = next(iter(header_kinds), None)
    if header_kind and filename_kind and header_kind != filename_kind:
        if header_kind == 'bias' and filename_kind == 'flat_bias':
            header_kind = 'flat_bias'
        else:
            raise ValueError(f'Calibration type header and filename disagree: {path.name}')
    kind = header_kind or filename_kind
    is_master = name.startswith(('MASTERBIAS', 'MASTERFLAT', 'MASTERDARK')) or any(
        label in ('masterbias', 'masterflat', 'masterdark') for label in labels)
    return kind, is_master


@dataclass
class _Input:
    path: Path
    header: fits.Header
    shape: tuple
    kind: str
    master: bool

    @property
    def count(self):
        return self.shape[0] if len(self.shape) == 3 else 1


def _discover(directory, source):
    records = []
    source_path = Path(source).expanduser().resolve() if isinstance(source, (str, Path)) else None
    for path in sorted(directory.rglob('*')):
        if not path.is_file() or path.suffix.lower() not in ('.fits', '.fit', '.fts'):
            continue
        if path.name.upper().startswith(('TELHDR_', 'CAMHDR_')):
            continue  # Metadata companions are never calibration images.
        if _CACHE_DIR in path.relative_to(directory).parts or path.resolve() == source_path:
            continue
        if 'pastrastack_results' in {p.lower() for p in path.relative_to(directory).parts}:
            continue
        # Never discover calibration snapshots inside an existing stack result.
        if any((parent/'processing.json').exists() or (parent/'data'/'processing.json').exists()
               for parent in path.parents if parent != directory and directory in parent.parents):
            continue
        with fits.open(path, memmap=False) as hdus:
            header = hdus[0].header.copy()
            kind, is_master = _classification(header, path)
            if kind not in ('bias', 'flat_bias', 'flat', 'dark'):
                continue
            shape = hdus[0].shape
        if shape is None or len(shape) not in (2, 3) or min(shape) < 1:
            raise ValueError(f'Calibration must be a nonempty 2-D image or 3-D cube: {path}')
        if is_master and len(shape) != 2:
            raise ValueError(f'A labelled master must be 2-D: {path}')
        records.append(_Input(path.resolve(), _effective_header(header, path), shape, kind, is_master))
    return records


def _compatible(record, header, shape, kind):
    if record.shape[-2:] != tuple(shape):
        return False
    try:
        _matching_headers(header, record.header, kind)
        if kind == 'dark':
            _check_dark(header, record.header)
    except ValueError:
        return False
    if kind == 'bias' and _units(header) and _units(record.header) and _units(header) != _units(record.header):
        return False
    if kind == 'flat' or record.kind == 'flat_bias':
        a, b = header.get('FILTER'), record.header.get('FILTER')
        if a is not None and b is not None and _label(a) != _label(b):
            return False
        if kind == 'flat' and (a is None or b is None):
            return False  # Flat filter must be identified for automatic selection.
    a = _value(header, ('CCD-TEMP', 'TEMP', 'CCDTEMP'))
    b = _value(record.header, ('CCD-TEMP', 'TEMP', 'CCDTEMP'))
    if a is not None and b is not None and abs(float(a)-float(b)) > 2:
        return False
    return True


def _select(records, header, shape, kind):
    candidates = [r for r in records if _compatible(r, header, shape, kind)]
    if not candidates:
        return []
    def signature(record):
        values = [str(_value(record.header, aliases)).strip().casefold() for aliases in _FIELDS]
        values += [str(_value(record.header, ('DATE-OBS', 'DATE')))[:10], _units(record.header)]
        if kind == 'dark':
            values += [str(record.header.get('BIASCOR', False))]
        if kind == 'flat':
            values += [_label(record.header.get('FILTER')), str(record.header.get('BIASCOR', False))]
        return tuple(values)
    if len({signature(r) for r in candidates}) > 1:
        raise ValueError(f'Ambiguous {kind} calibration: multiple settings or dates match. '
                         'Use a narrower calibration folder or explicit master paths.')
    temperatures = [float(_value(r.header, ('CCD-TEMP', 'TEMP', 'CCDTEMP'))) for r in candidates
                    if _value(r.header, ('CCD-TEMP', 'TEMP', 'CCDTEMP')) is not None]
    if temperatures and max(temperatures)-min(temperatures) > 2:
        raise ValueError(f'Ambiguous {kind} calibration temperatures; organise a narrower folder')
    masters = [r for r in candidates if r.master]
    if len(masters) > 1:
        raise ValueError(f'Multiple {kind} masters match; supply an explicit master path')
    return masters or candidates


def _sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _frames(records, ys=slice(None)):
    for record in records:
        with fits.open(record.path, memmap=False) as hdus:
            for index in range(record.count):
                data = (hdus[0].section[index, ys, :] if len(record.shape) == 3
                        else hdus[0].section[ys, :])
                data = np.array(data, dtype=float, copy=True)
                if 'SATURATE' in record.header:
                    data[data >= float(record.header['SATURATE'])] = np.nan
                yield data


def _build(records, kind, directory, report, bias=None, dark=None):
    inputs = [{'path': str(r.path), 'sha256': _sha256(r.path), 'frames': r.count} for r in records]
    if records[0].master:
        return records[0].path, {'inputs': inputs, 'supplied_master': True}
    nframes = sum(r.count for r in records)
    if nframes < 3:
        raise ValueError(f'At least three {kind} exposures are required to build a master')
    identity = {'algorithm': _ALGORITHM, 'kind': kind, 'inputs': inputs,
                'bias_sha256': _sha256(bias) if bias is not None else None,
                'dark_sha256': _sha256(dark) if dark is not None else None}
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    cache = directory/_CACHE_DIR
    path = cache/f'MASTER{kind.upper()}_{key}.fits'
    if path.exists():
        with fits.open(path, checksum=True, memmap=False) as hdus:
            if hdus[0].header.get('BUILDKEY') != key or hdus[0].shape != records[0].shape[-2:]:
                raise ValueError(f'Invalid cached calibration master: {path}')
            if any(h.verify_checksum() != 1 or h.verify_datasum() != 1 for h in hdus):
                raise ValueError(f'Cached calibration checksum failed: {path}')
            count = int(hdus[0].header['NCOMBINE'])
        report(f'Reusing master {kind}', 1, 1)
        return path, {**identity, 'build_key': key, 'usable_exposures': count}
    height, width = records[0].shape[-2:]
    bias_data = fits.getdata(bias).astype(float) if bias is not None else None
    if dark is not None:
        opts = {'dark': dark}
        if bias is not None:
            opts['bias'] = bias
        correction = _load_calibration(opts, (height,width), records[0].header)
        bias_data = correction.dark.copy()
        if correction.bias is not None:
            bias_data += correction.bias
    levels = np.ones(nframes)
    if kind == 'flat':
        report('Measuring flat illumination', 0, nframes)
        for i, frame in enumerate(_frames(records)):
            if bias_data is not None:
                frame -= bias_data
            finite = frame[np.isfinite(frame)]
            levels[i] = np.median(finite) if finite.size else np.nan
            report('Measuring flat illumination', i+1, nframes)
        levels[~np.isfinite(levels) | (levels <= 0)] = np.nan
    usable = np.isfinite(levels)
    if usable.sum() < 3:
        raise ValueError('Fewer than three flats have positive illumination after bias subtraction')
    # Four arrays' worth of space for data, clipping work and masks. A single
    # detector row is the minimum tile; no full calibration cube is loaded.
    rows = max(1, min(height, _TILE_BYTES//max(nframes*width*8*4, 1)))
    result = np.empty((height, width))
    report(f'Building master {kind}', 0, height)
    for y0 in range(0, height, rows):
        ys = slice(y0, min(y0+rows, height))
        tile = np.stack(list(_frames(records, ys)))
        if bias_data is not None:
            tile -= bias_data[ys]
        tile = tile[usable]/levels[usable, None, None]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', category=UserWarning)
            clipped = sigma_clip(tile, sigma=3, maxiters=5, axis=0,
                                 cenfunc='median', stdfunc='mad_std')
        # Require three remaining samples at each pixel for a usable master.
        combined = clipped.mean(axis=0).filled(np.nan)
        combined[clipped.count(axis=0) < 3] = np.nan
        result[ys] = combined
        report(f'Building master {kind}', ys.stop, height)
    valid = np.isfinite(result)
    if kind == 'flat':
        valid &= result > 0
        if valid.any():
            result /= np.median(result[valid])
    if not valid.any():
        raise ValueError(f'No usable pixels remain in master {kind}')
    result[~valid] = np.nan
    header = records[0].header.copy()
    for name in ('BZERO', 'BSCALE', 'BLANK', 'CHECKSUM', 'DATASUM', 'IMAGETYP', 'OBSTYPE', 'CALTYPE'):
        header.remove(name, ignore_missing=True)
    header['IMAGETYP'] = 'MASTER_'+kind.upper()
    header['NCOMBINE'] = int(usable.sum())
    header['BUILDKEY'] = key
    header['CALALG'] = _ALGORITHM
    if kind == 'dark':
        header['BIASCOR'] = bias is not None or records[0].header.get('BIASCOR') is True
    if kind == 'flat':
        header['DARKCOR'] = dark is not None
        header['BIASCOR'] = True
        header['BUNIT'] = 'dimensionless'
        if bias is not None:
            header['BIASFILE'] = bias.name
            header['BIASSHA'] = identity['bias_sha256']
    header.add_history('Pixelwise 3-sigma clipping, median/MAD, five iterations; clipped mean.')
    if kind == 'flat':
        header.add_history('Bias corrected; per-exposure median normalization before combination.')
    hdus = fits.HDUList([fits.PrimaryHDU(result, header),
                         fits.BinTableHDU(Table(rows=inputs), name='INPUTS')])
    cache.mkdir(exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=cache, suffix='.tmp', delete=False) as handle:
        temporary = Path(handle.name)
    try:
        hdus.writeto(temporary, overwrite=True, checksum=True)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path, {**identity, 'build_key': key, 'usable_exposures': int(usable.sum())}


def _automatic_calibration(directory, source, shape, science_header, report, *, optional=False):
    directory = Path(directory).expanduser().resolve()
    if not directory.is_dir():
        raise ValueError(f'Automatic calibration requires a folder: {directory}')
    header = _effective_header(science_header, Path(source) if isinstance(source, (str, Path)) else Path('array'))
    report('Discovering calibration', 0, 1)
    records = _discover(directory, source)
    report('Discovering calibration', 1, 1)
    if not records:
        report('No calibration files found; continuing without calibration', 1, 1)
        return None
    biases = _select([r for r in records if r.kind == 'bias'], header, shape, 'bias')
    darks = _select([r for r in records if r.kind == 'dark'], header, shape, 'dark')
    if not optional and any(r.kind == 'dark' for r in records) and not darks:
        raise ValueError('No compatible dark calibration: check exposure, temperature and detector settings')
    flats = _select([r for r in records if r.kind == 'flat'], header, shape, 'flat')
    if not optional and any(r.kind == 'flat' for r in records) and not flats:
        raise ValueError('No compatible flat calibration found. Check FILTER/SDSS filename, '
                         'shape, detector region, amplifier and camera metadata.')
    if not optional and any(r.kind == 'bias' for r in records) and not biases:
        raise ValueError('No compatible science bias found; check shape and camera settings.')
    if optional and not biases and not darks and not flats:
        report('No compatible calibration files found; continuing without calibration', 1, 1)
        return None
    # Plan every dependency before creating masters. Flat biases can differ from
    # science biases (e.g. gain), and never become the science bias by implication.
    flat_biases = []
    if flats and not flats[0].master and flats[0].header.get('BIASCOR') is not True:
        flat_biases = _select([r for r in records if r.kind == 'flat_bias'],
                              flats[0].header, shape, 'bias')
        if not flat_biases:
            flat_biases = _select([r for r in records if r.kind == 'bias'],
                                  flats[0].header, shape, 'bias')
        if not flat_biases:
            flat_darks = _select([r for r in records if r.kind == 'dark'],
                                 flats[0].header, shape, 'dark')
            if not flat_darks or flat_darks[0].header.get('BIASCOR') is True:
                raise ValueError('Raw flats require a compatible flat-bias calibration '
                                 'or a matched raw dark that includes bias.')
    if not biases and not flats and not darks:
        raise ValueError('No compatible science calibration found; flat-bias data alone is insufficient')
    paths, provenance = {}, {'folder': str(directory), 'algorithm': _ALGORITHM}
    if biases:
        paths['bias'], provenance['bias'] = _build(biases, 'bias', directory, report)
    if darks:
        dark_bias = paths.get('bias') if darks[0].header.get('BIASCOR') is not True else None
        paths['dark'], provenance['dark'] = _build(darks, 'dark', directory, report, bias=dark_bias)
    if flats:
        flat_bias = None
        if flat_biases:
            flat_bias, provenance['flat_bias'] = _build(flat_biases, 'bias', directory, report)
        flat_dark = None
        if not flats[0].master and flats[0].header.get('DARKCOR') is not True:
            fd = _select([r for r in records if r.kind == 'dark'], flats[0].header, shape, 'dark')
            if fd:
                flat_dark, provenance['flat_dark'] = _build(fd, 'dark', directory, report,
                    bias=flat_bias if fd[0].header.get('BIASCOR') is not True else None)
        paths['flat'], provenance['flat'] = _build(flats, 'flat', directory, report, bias=flat_bias, dark=flat_dark)
    masters = _load_calibration(paths, shape, header)
    masters.metadata['automatic'] = provenance
    return masters
