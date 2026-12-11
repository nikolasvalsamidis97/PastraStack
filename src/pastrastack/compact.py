"""Reproducible, source-backed resampling without persistent aligned cubes."""
from contextlib import contextmanager
from dataclasses import fields
import hashlib
import math
import os
from pathlib import Path

import numpy as np
from astropy.io import fits

from .calibration import _Calibration
from ._progress import _progress_scope
from .inputs import exposure_source
from .processing import ProcessingConfig, prepare, clipped_combine
from .resampling import resample_frame
from .drizzling import drizzle_frame

def _tile_cache_budget():
    """Scale the strip cache with physical RAM (1/32), within 128–512 MiB.

    Larger strips avoid repeated full-exposure resampling in compact mode.
    The budget covers both float32 arrays; median work tiles stay bounded
    separately. Platforms without sysconf retain the previous 128 MiB limit.
    """
    try:
        memory = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES')
    except (AttributeError, ValueError, OSError):
        return 128*1024**2
    return max(128*1024**2, min(512*1024**2, memory//32))


_TILE_CACHE_BYTES = _tile_cache_budget()


def digest(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024**2), b''): value.update(block)
    return value.hexdigest()


def snapshot_source(source, output):
    """File inputs stay external; array inputs get one lossless native copy."""
    output = Path(output)
    if isinstance(source, (str, Path)):
        kind, paths = 'ser' if Path(source).suffix.lower() == '.ser' else 'fits', [source]
    elif isinstance(source, (list, tuple)) and source and isinstance(source[0], (str, Path)):
        kind, paths = 'files', source
    else:
        path = output/'data/source.npy'
        np.save(path, np.asarray(source), allow_pickle=False)
        kind, paths = 'array', [path]
    files = []
    for path in paths:
        path = Path(path).expanduser().resolve()
        before = path.stat()
        sha = digest(path)
        after = path.stat()
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise OSError('Source changed while recording compact storage: '+str(path))
        try: relative = os.path.relpath(path, output)
        except ValueError: relative = None  # Different Windows drive.
        files.append(dict(path=str(path), relative=relative, size=after.st_size, sha256=sha))
    return dict(kind=kind, files=files)


def resolve_source(result):
    """Verify content before new calculations, also accepting relocated inputs."""
    spec = result._metadata['source_manifest']
    override = result._source_override
    if override is not None:
        supplied = list(override) if isinstance(override, (list, tuple)) else [override]
        if len(supplied) != len(spec['files']):
            raise ValueError('Replacement source must have the same number and order of exposure files.')
    else: supplied = None
    resolved = []
    for index, info in enumerate(spec['files']):
        candidates = ([Path(supplied[index]).expanduser().resolve()] if supplied is not None else
                      ([result.output_dir/info['relative']] if info.get('relative') else []) + [Path(info['path'])])
        selected = None
        for path in candidates:
            path = path.resolve()
            if not path.is_file(): continue
            stat = path.stat()
            stamp = (str(path), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
            if stat.st_size != info['size']: continue
            if result._verified_sources.get(stamp) != info['sha256']:
                if digest(path) != info['sha256']: continue
                result._verified_sources[stamp] = info['sha256']
            selected = path
            break
        if selected is None:
            raise FileNotFoundError('Compact result needs the unchanged original data to create a new percentage: '
                +info['path']+'. Restore it or use StackResult.open(folder, source=original_path). Saved stacks still open without it.')
        resolved.append(selected)
    if spec['kind'] == 'array': return np.load(resolved[0], mmap_mode='r', allow_pickle=False)
    return resolved if spec['kind'] == 'files' else resolved[0]


@contextmanager
def prepared_source(result):
    """Replay the saved calibration, saturation, Bayer, crop and defect mask."""
    folder = result.output_dir/'data'
    source = resolve_source(result)
    metadata = result._metadata
    header = fits.Header.fromtextfile(folder/'observation_header.txt')
    options = {f.name: result.processing[f.name] for f in fields(ProcessingConfig) if f.name in result.processing}
    config = ProcessingConfig(**options)
    bad = fits.getdata(folder/'bad_pixels.fits').astype(bool)
    masters = None
    if result.calibration:
        with fits.open(folder/'calibration.fits', memmap=False) as hdus:
            get = lambda key: hdus[key].data.copy() if key in hdus else None
            masters = _Calibration(get('BIAS'), get('FLAT'), get('BADPIX').astype(bool),
                                   result.calibration, {}, get('DARK'))
    saturation = metadata.get('raw_saturation')
    with exposure_source(source, 0 if metadata['source_manifest']['kind'] == 'array' else metadata['hdu']) as (shape, read, _):
        if tuple(shape) != tuple(metadata['source_shape']):
            raise ValueError('Original source dimensions differ from the compact result.')
        def prepared(index):
            raw = read([int(index)])
            if masters is not None: data = masters.apply(raw, saturation=saturation)
            else:
                data = raw  # Fresh read buffer, never the caller's source array.
                if saturation is not None: data[raw >= saturation] = np.nan
            data = prepare(data, header, config, _copy=False)[0]
            if data.shape != bad.shape: raise ValueError('Saved preparation/mask dimensions are inconsistent.')
            data[bad] = np.nan
            return data
        yield prepared


def resampled(result, read, position):
    index = int(result.ranked_indices[position])
    frame = read(index)
    matrix = result._matrices[index]
    shape, origin = tuple(result._metadata['output_shape']), tuple(result._metadata['origin_xy'])
    if result.method == 'drizzle':
        values, weights = drizzle_frame(frame, matrix, shape, origin, result.output_scale, result.pixfrac)
    else: values, weights = resample_frame(frame, matrix, shape, origin)
    # Match the existing cache's precision exactly before float64 accumulation.
    return np.asarray(values, np.float32), np.asarray(weights, np.float32)


class _Tiles:
    """Pair of virtual cache arrays for the unchanged median/MAD clipper.

    Keep a wider strip in bounded RAM so successive small median/MAD tiles
    share one resampling pass. Full-frame resampling preserves exactly the
    same float32 values as cached storage; no persistent arrays are written.
    """
    def __init__(self, result, read):
        self.result, self.read = result, read
        self.shape = (len(result.ranked_indices), *result._metadata['output_shape'])
        self.key = self.pair = None
        self.strip_key = self.strip_height = None

    def get(self, frames, rows):
        frame_key = frames.indices(self.shape[0])
        y0, y1, step = rows.indices(self.shape[1])
        if step != 1:
            raise ValueError('Clipping tiles must use contiguous rows')
        if (self.key is None or self.key[0] != frame_key or
                not self.key[1] <= y0 < y1 <= self.key[2]):
            self.pair = None
            indices = range(*frame_key)
            if self.strip_key != frame_key or self.strip_height is None or y1-y0 > self.strip_height:
                tile_rows = y1-y0
                budget_rows = _TILE_CACHE_BYTES//max(1, len(indices)*self.shape[2]*8)
                # Whole clipping tiles keep successive strips disjoint and the
                # pass total exact, including the short final clipping tile.
                self.strip_height = max(tile_rows, budget_rows//tile_rows*tile_rows)
                self.strip_key = frame_key
            nominal_height = self.strip_height
            height = min(nominal_height, self.shape[1]-y0)
            block = slice(y0, y0+height)
            a = np.empty((len(indices), height, self.shape[2]), np.float32)
            b = np.empty_like(a)
            for i, position in enumerate(indices):
                values, weights = resampled(self.result, self.read, position)
                a[i], b[i] = values[block], weights[block]
                if i == 0 or i+1 == len(indices) or (i+1) % 32 == 0:
                    with _progress_scope(pass_index=y0//nominal_height+1,
                            passes=math.ceil(self.shape[1]/nominal_height),
                            row_start=y0, row_stop=y0+height, rows=self.shape[1]):
                        self.result._report('Resampling for outlier rejection', i+1, len(indices))
            self.key, self.pair = (frame_key, block.start, block.stop), (a, b)
        subset = slice(y0-self.key[1], y1-self.key[1])
        return tuple(array[:, subset] for array in self.pair)


class _TileArray:
    def __init__(self, tiles, which): self.tiles, self.which, self.shape = tiles, which, tiles.shape
    def __getitem__(self, key): return self.tiles.get(*key)[self.which]


def combine(result, start, stop):
    shape = tuple(result._metadata['output_shape'])
    with prepared_source(result) as read:
        sigma, minimum = result.processing.get('clip_sigma'), result.processing.get('clip_min_frames', 8)
        if sigma is not None and stop-start >= minimum:
            tiles = _Tiles(result, read)
            return clipped_combine(_TileArray(tiles, 0), _TileArray(tiles, 1), start, stop,
                                   sigma, minimum, result._report,
                                   quantization_step=result.processing.get('quantization_step', 0.0))
        total, weight = np.zeros(shape), np.zeros(shape)
        coverage = np.zeros(shape, np.int32)
        # Preserve the cached combiner's grouping and float64 summation order.
        for offset in range(start, stop, 32):
            subtotal, subweight = np.zeros(shape), np.zeros(shape)
            for position in range(offset, min(offset+32, stop)):
                values, weights = resampled(result, read, position)
                subtotal += values; subweight += weights
                coverage += weights > 1e-8
                result._report('Resampling selected exposures', position-start+1, stop-start)
            total += subtotal; weight += subweight
    return total, weight, coverage, np.zeros(shape, np.int32)
