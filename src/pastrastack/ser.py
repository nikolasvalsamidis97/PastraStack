"""Read astronomical SER recordings without converting or copying the movie.

SER v3: https://free-astro.org/images/5/51/SER_Doc_V3b.pdf
Use the de-facto Siril/SER Player endian convention: flag 0 = little endian,
flag 1 = big endian. This is reversed relative to the original specification:
https://siril.readthedocs.io/en/stable/file-formats/SER.html
"""
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime, timedelta
from pathlib import Path
import struct

import numpy as np
from astropy.io import fits

_HEADER = struct.Struct('<14s7I40s40s40sQQ')
_BAYER = {8: 'RGGB', 9: 'GRBG', 10: 'GBRG', 11: 'BGGR'}


def _text(raw):
    return ''.join(c for c in raw.split(b'\0', 1)[0].decode('ascii', errors='replace')
                   if ' ' <= c <= '~').strip()


def _utc(ticks):
    # SER timestamps are 100-ns ticks since 0001-01-01. Zero means unknown.
    if not ticks:
        return None
    try:
        date = datetime(1, 1, 1) + timedelta(microseconds=int(ticks)//10)
        return date.isoformat(timespec='microseconds')
    except (OverflowError, ValueError):
        return None


@dataclass(frozen=True)
class SerInfo:
    shape: tuple
    storage_shape: tuple
    dtype: np.dtype
    header: fits.Header
    timestamps: bool


def inspect_ser(path):
    """Validate complete payload/trailer and read only the small SER header."""
    path = Path(path)
    with path.open('rb') as stream:
        raw = stream.read(_HEADER.size)
        if len(raw) != _HEADER.size:
            raise ValueError('SER header is incomplete; wait for the download or recording to finish.')
        magic, camera_id, color, endian, width, height, depth, count, observer, camera, telescope, local, utc = _HEADER.unpack(raw)
        if magic != b'LUCAM-RECORDER':
            raise ValueError('Not an astronomical SER file (missing LUCAM-RECORDER header).')
        if color not in (0, 100, 101, *_BAYER):
            raise ValueError(f'Unsupported SER colour layout {color}; use mono, RGB/BGR or standard RGGB/GRBG/GBRG/BGGR Bayer data.')
        if endian not in (0, 1) or not 1 <= depth <= 16 or min(width, height, count) < 1:
            raise ValueError('Invalid SER dimensions, frame count, bit depth or byte-order flag.')
        channels = 3 if color in (100, 101) else 1
        dtype = np.dtype('u1' if depth <= 8 else ('<u2' if endian == 0 else '>u2'))
        shape = (count, height, width)
        storage_shape = (*shape, 3) if channels == 3 else shape
        end = _HEADER.size + count*height*width*channels*dtype.itemsize
        size = path.stat().st_size
        if size < end:
            raise ValueError(f'SER data is incomplete: {size:,} of at least {end:,} bytes. Wait for the download or recording to finish.')
        if size not in (end, end+8*count):
            raise ValueError('SER timestamp trailer is incomplete or file size does not match the header. Wait for the download or recording to finish.')
        timestamps = size == end+8*count
        first = last = 0
        if timestamps:
            stream.seek(end); first = struct.unpack('<Q', stream.read(8))[0]
            stream.seek(end+8*(count-1)); last = struct.unpack('<Q', stream.read(8))[0]
    h = fits.Header({'SIMPLE': True, 'BITPIX': 8 if depth <= 8 else 16,
                     'NAXIS': 3, 'NAXIS1': width, 'NAXIS2': height, 'NAXIS3': count,
                     'SRCFMT': 'SER', 'SERDEPTH': depth, 'SERCOLOR': color,
                     'SERORDER': 'little' if endian == 0 else 'big',
                     'SERTIMES': timestamps, 'SERLUID': camera_id})
    # A logical FITS header accompanies physical unsigned pixel samples.
    if depth > 8:
        h['BZERO'] = 32768
    for key, value in [('OBSERVER', observer), ('INSTRUME', camera), ('TELESCOP', telescope)]:
        if _text(value):
            h[key] = _text(value)
    if color in _BAYER:
        h['BAYERPAT'] = _BAYER[color]
    if channels == 3:
        h['SERCHAN'] = ('GREEN', 'Use green plane of interleaved RGB/BGR; no colour conversion')
    # Never label the local timestamp UTC when UTC is absent.
    for key, ticks in [('DATE-OBS', first or utc), ('DATE-END', last)]:
        value = _utc(ticks)
        if value:
            h[key] = value
            h['TIMESYS'] = 'UTC'
    h.add_history('Read directly from SER; no exposure time, sky coordinates or pixel scale inferred.')
    return SerInfo(shape, storage_shape, dtype, h, timestamps)


@contextmanager
def ser_source(path, hdu=0):
    if hdu != 0:
        raise ValueError('SER recordings have no FITS extensions; use hdu=0.')
    info = inspect_ser(path)
    movie = np.memmap(path, dtype=info.dtype, mode='r', offset=_HEADER.size,
                      shape=info.storage_shape, order='C')
    def read(ids):
        ids = np.asarray(ids)
        if ids.ndim != 1 or ids.dtype.kind not in 'iu' or np.any(ids < 0) or np.any(ids >= info.shape[0]):
            raise ValueError('SER frame indices must be integers inside the recording.')
        # Copy only requested exposures, so callers never retain mmap views.
        frames = np.empty((len(ids), *info.shape[1:]), dtype=float)
        for j, i in enumerate(ids):
            frames[j] = movie[int(i), ..., 1] if len(info.storage_shape) == 4 else movie[int(i)]
        return frames
    read.quantization_step = 1.0
    try:
        yield info.shape, read, info.header.copy()
    finally:
        movie._mmap.close()
