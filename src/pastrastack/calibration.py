"""Optional detector-coordinate master calibration for the stacking pipeline."""

from collections.abc import Mapping
from dataclasses import dataclass
import hashlib
from pathlib import Path

import numpy as np
from astropy.io import fits


def exposure_seconds(header):
    """FITS EXPTIME is seconds; honour explicit ms units on EXPOSURE."""
    key = 'EXPTIME' if 'EXPTIME' in header else 'EXPOSURE'
    if key not in header:
        raise ValueError('Dark calibration requires an exposure time')
    value = float(header[key])
    comment = header.comments[key].lower()
    if '[ms]' in comment or 'milliseconds' in comment:
        value /= 1000
    elif '[s]' not in comment and 'second' not in comment and comment.strip() and '[' in comment:
        raise ValueError('Unrecognised exposure-time units')
    if not np.isfinite(value) or value <= 0:
        raise ValueError('Dark calibration requires a positive exposure time')
    return value


def _check_dark(science, dark):
    _matching_headers(science, dark, 'dark')
    if not np.isclose(exposure_seconds(science), exposure_seconds(dark), rtol=1e-6, atol=1e-9):
        raise ValueError('Dark exposure time must match science; automatic dark scaling is disabled')
    for header in (science, dark):
        if 'BIASCOR' in header and not isinstance(header['BIASCOR'], bool):
            raise ValueError('BIASCOR must be a FITS logical value')
    a = next((science[k] for k in ('CCD-TEMP','CCDTEMP','TEMP') if k in science), None)
    b = next((dark[k] for k in ('CCD-TEMP','CCDTEMP','TEMP') if k in dark), None)
    if a is not None and b is not None and (not np.isfinite([float(a),float(b)]).all() or abs(float(a)-float(b)) > 2):
        raise ValueError('Dark temperature differs by more than 2 degrees')
    if science.get('BUNIT') and dark.get('BUNIT'):
        units = lambda v: 'counts' if str(v).lower() in ('adu','dn','count','counts') else str(v).lower()
        if units(science['BUNIT']) != units(dark['BUNIT']):
            raise ValueError('Dark count units do not match science')


def _matching_headers(science, master, kind):
    # Check only metadata actually present in both files. No filename inference,
    # automatic subarray cropping, amplifier reversal, or gain conversion.
    fields = [('INSTRUME',), ('DETECTOR',), ('HEAD',), ('SERNO',),
              ('XBINNING', 'HBIN', 'CCDXBIN'), ('YBINNING', 'VBIN', 'CCDYBIN'),
              ('SUBRECT',), ('DETSEC',), ('CCDSEC',), ('OUTPTAMP',), ('BAYERPAT',)]
    if kind == 'flat':
        fields += [('FILTER', 'FILTER1')]
    else:
        fields += [('GAIN',), ('EMGAIN',), ('PREAMP',), ('READMODE',),
                   ('READTIME',), ('VSHIFT',), ('VCLKAMP',), ('HSSPEED',), ('VSSPEED',)]
    checked = []
    for aliases in fields:
        a = next((science[k] for k in aliases if k in science and str(science[k]).strip()), None)
        b = next((master[k] for k in aliases if k in master and str(master[k]).strip()), None)
        if a is None or b is None:
            continue
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            equal = np.isclose(a, b, rtol=1e-8, atol=0)
        else:
            equal = ''.join(str(a).split()).casefold() == ''.join(str(b).split()).casefold()
        if not equal:
            raise ValueError(f'{kind} calibration {aliases[0]} mismatch: science={a!r}, master={b!r}')
        checked.append(aliases[0])
    return checked


@dataclass
class _Calibration:
    bias: np.ndarray | None
    flat: np.ndarray | None
    invalid: np.ndarray
    metadata: dict
    headers: dict
    dark: np.ndarray | None = None

    def apply(self, frames, saturation=None):
        # Always copy: input cubes and master arrays must never be modified.
        raw = np.asarray(frames, dtype=float)
        corrected = raw.copy()
        with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
            if self.bias is not None:
                corrected -= self.bias
            if self.dark is not None:
                corrected -= self.dark
            if self.flat is not None:
                corrected /= self.flat
        corrected[:, self.invalid] = np.nan
        if saturation is not None:
            corrected[raw >= saturation] = np.nan
        corrected[~np.isfinite(corrected)] = np.nan
        return corrected

    def save(self, data_dir):
        hdus = [fits.PrimaryHDU()]
        hdus[0].header['CALORDER'] = ','.join(self.metadata['order']).upper()
        for kind in ('bias', 'dark', 'flat'):
            data = getattr(self, kind)
            if data is None:
                continue
            header = self.headers[kind].copy()
            # The stored arrays are physical floating-point values, not the
            # original FITS integer encoding or its now-obsolete checksums.
            for key in ('BZERO', 'BSCALE', 'BLANK', 'CHECKSUM', 'DATASUM'):
                header.remove(key, ignore_missing=True)
            header['ORIGFILE'] = self.metadata[kind]['path']
            header['ORIGSHA'] = self.metadata[kind]['sha256']
            if kind == 'flat':
                header['FLATNORM'] = self.metadata[kind]['normalization']
                header['BUNIT'] = 'dimensionless'
            hdus.append(fits.ImageHDU(data, header, name=kind.upper()))
        hdus.append(fits.ImageHDU(self.invalid.astype(np.uint8), name='BADPIX'))
        fits.HDUList(hdus).writeto(Path(data_dir)/'calibration.fits', checksum=True)


def _load_calibration(options, shape, science_header):
    if options is None:
        return None
    if not isinstance(options, Mapping):
        raise ValueError("calibration must map bias/dark/flat/bad_pixels to FITS paths")
    if any(key not in ('bias', 'dark', 'flat', 'bad_pixels') for key in options):
        raise ValueError("calibration supports bias, dark, flat and bad_pixels FITS files")
    if not options:
        return None
    arrays, headers, metadata = {}, {}, {
        'file': 'calibration.fits', 'order': [kind for kind in ('bias', 'dark', 'flat') if kind in options],
        'science_bias_corrected': science_header.get('BIASCOR') is True,
    }
    invalid = np.zeros(shape, dtype=bool)
    for kind, filename in options.items():
        if not isinstance(filename, (str, Path)):
            raise ValueError(f"calibration['{kind}'] must be a master FITS file path")
        path = Path(filename).expanduser().resolve()
        if not path.is_file():
            raise ValueError(f'Missing calibration file: {path}')
        with fits.open(path, memmap=False) as hdus:
            header = hdus[0].header.copy()
            if hdus[0].shape != tuple(shape):
                raise ValueError(f'{kind} master must be a 2-D image with science shape {tuple(shape)}; '
                                 f'got {hdus[0].shape}. Supply a matching detector region/orientation.')
            array = np.array(hdus[0].data, dtype=float, copy=True)
        checked = _matching_headers(science_header, header, kind)
        if kind == 'dark':
            _check_dark(science_header, header)
        if kind == 'bad_pixels':
            invalid |= ~np.isfinite(array) | (array != 0)
            metadata['bad_pixels'] = {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
            continue
        valid = np.isfinite(array)
        if kind == 'flat':
            valid &= array > 0
        if not valid.any():
            raise ValueError(f'{kind} master has no usable calibration pixels')
        digest = hashlib.sha256()
        with path.open('rb') as handle:
            for chunk in iter(lambda: handle.read(1024*1024), b''):
                digest.update(chunk)
        entry = {'path': str(path), 'sha256': digest.hexdigest(), 'checked_header_fields': checked}
        if kind == 'flat':
            normalization = float(np.median(array[valid]))
            if not np.isfinite(normalization) or normalization <= 0:
                raise ValueError('Flat normalization must be finite and positive')
            with np.errstate(over='ignore', invalid='ignore'):
                array /= normalization
            valid &= np.isfinite(array) & (array > 0)
            entry['normalization'] = normalization
        array[~valid] = np.nan
        invalid |= ~valid
        arrays[kind], headers[kind], metadata[kind] = array, header, entry
    if 'dark' in arrays:
        corrected_dark = headers['dark'].get('BIASCOR', False)
        if corrected_dark and 'bias' not in arrays and science_header.get('BIASCOR') is not True:
            raise ValueError('Bias-corrected dark requires a science bias or BIASCOR=True science')
        if not corrected_dark and science_header.get('BIASCOR') is True:
            raise ValueError('Raw dark includes bias; cannot subtract it from bias-corrected science')
        if not corrected_dark and 'bias' in arrays:
            arrays['dark'] = arrays['dark'] - arrays['bias']
            headers['dark']['BIASCOR'] = True
        metadata['dark']['input_bias_corrected'] = bool(corrected_dark)
        metadata['dark']['exposure_seconds'] = exposure_seconds(headers['dark'])
    if 'bias' in arrays and science_header.get('BIASCOR') is True:
        raise ValueError('Science is already bias corrected; do not supply another bias')
    if invalid.all():
        raise ValueError('Calibration masters have no common usable pixels')
    metadata['invalid_pixels'] = int(invalid.sum())
    return _Calibration(arrays.get('bias'), arrays.get('flat'), invalid, metadata, headers, arrays.get('dark'))
