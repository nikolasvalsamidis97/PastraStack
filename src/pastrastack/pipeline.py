"""Rank once, align once, and lazily combine any requested percentile range."""

from contextlib import contextmanager
from dataclasses import asdict, dataclass
from datetime import datetime
import json
import math
from pathlib import Path
import shutil
import tempfile
import warnings

import numpy as np
from astropy.io import fits
from astropy.table import Table

from .alignment import AlignmentConfig, align
from .core import ideal_peak_fraction, locate_core
from .detection import detect_stars
from .io import validate_indices
from .resampling import AlignedStack, resample_frame, output_canvas, stacking_options
from .drizzling import drizzle_backend, drizzle_frame


@dataclass
class StackImage(AlignedStack):
    """A saved equal-exposure-weight mean and its coverage maps."""
    path: Path
    percentage_range: tuple[float, float]


class PercentileGroups:
    """Lazy percentile lookup: '43' means 0–43%; '10-20' means 10–20%."""

    def __init__(self, result):
        self.result = result

    def __getitem__(self, key):
        if isinstance(key, str) and key.lower() in ('luckyimage', 'lucky_image'):
            return self.result.lucky_image
        try:
            parts = str(key).split('-')
            if len(parts) == 1:
                low, high = 0., float(parts[0])
            elif len(parts) == 2:
                low, high = map(float, parts)
            else:
                raise ValueError
        except (TypeError, ValueError):
            raise ValueError("Use a percentage such as '43' or a range such as '10-20'") from None
        if not (np.isfinite([low, high]).all() and 0 <= low < high <= 100):
            raise ValueError('Percentages must satisfy 0 <= low < high <= 100')
        return self.result._group(low, high)


class StackResult:
    """Persistent aligned cache. Reopen with StackResult.open(output_dir).

    Percentages refer to the accepted, quality-ranked exposures. Adjacent groups
    use shared ceil(N * percentage / 100) boundaries, so never overlap. A group
    containing no exposures raises ValueError. Later groups sum cached pixels;
    they do not rerun detection, alignment, ranking, or interpolation.
    """

    @classmethod
    def open(cls, output_dir):
        result = cls()
        result.output_dir = Path(output_dir).resolve()
        data_dir = result.output_dir / 'data'
        result._metadata = json.loads((data_dir / 'processing.json').read_text())
        if result._metadata.get('format_version') not in (1, 2):
            raise ValueError('Unsupported PastraStack cache format')
        result.diagnostics = Table.read(data_dir / 'ranking.fits')
        result.ranked_indices = np.asarray(result._metadata['ranked_indices'], dtype=int)
        result.reference_index = result._metadata['reference_index']
        result.quality_method = result._metadata['quality_method']
        # Version 1 runs contain native-scale bilinear mean stacks.
        result.method = result._metadata.get('method', 'mean')
        result.output_scale = result._metadata.get('output_scale', 1.)
        result.pixfrac = result._metadata.get('pixfrac')
        result._values = np.load(data_dir / 'aligned_values.npy', mmap_mode='r')
        result._weights = np.load(data_dir / 'aligned_weights.npy', mmap_mode='r')
        expected = (len(result.ranked_indices), *result._metadata['output_shape'])
        if result._values.shape != expected or result._weights.shape != expected:
            raise ValueError('Incomplete or inconsistent aligned cache')
        result.group = PercentileGroups(result)
        return result

    @property
    def lucky_image(self):
        return self.group['0-5']

    @property
    def all_image(self):
        """All accepted exposures; rejected alignments remain in diagnostics."""
        return self.group['100']

    def _group(self, low, high):
        n = len(self.ranked_indices)
        start, stop = int(np.ceil(n*low/100)), int(np.ceil(n*high/100))
        if start == stop:
            raise ValueError(f'No exposures in {low:g}–{high:g}% of {n} accepted frames')
        label = f'{low:.17g}_{high:.17g}'
        path = self.output_dir / 'data' / f'stack_{label}.fits'
        if not path.exists():
            shape = self._values.shape[1:]
            total, weight = np.zeros(shape), np.zeros(shape)
            coverage = np.zeros(shape, dtype=np.int32)
            for offset in range(start, stop, 32):
                end = min(stop, offset+32)
                total += np.sum(self._values[offset:end], axis=0, dtype=np.float64)
                weights = self._weights[offset:end]
                weight += np.sum(weights, axis=0, dtype=np.float64)
                coverage += np.sum(weights > 1e-8, axis=0, dtype=np.int32)
            mean = np.full(shape, np.nan)
            np.divide(total, weight, out=mean, where=weight > 1e-8)
            header = fits.Header()
            for name, value in {
                'ORIGINX': self._metadata['origin_xy'][0],
                'ORIGINY': self._metadata['origin_xy'][1],
                'NCOMBINE': stop-start, 'NACCEPT': n,
                'NINPUT': self._metadata['n_input'], 'REFINDEX': self.reference_index,
                'PCTLOW': low, 'PCTHIGH': high,
                'ALIGNMOD': self._metadata['config']['model'],
                'QUALITY': self.quality_method, 'COMBINE': self.method.upper(),
                'BGNSUB': False,
            }.items():
                header[name] = value
            header['OUTSCALE'] = (self.output_scale, 'Output pixel size in reference/input pixels')
            header['KERNEL'] = 'square' if self.method == 'drizzle' else 'bilinear'
            header['FLXSCALE'] = (self.output_scale**2, 'Input counts scaled by output/input pixel area')
            if self.method == 'drizzle':
                header['PIXFRAC'] = (self.pixfrac, 'Drop width as a fraction of input pixel width')
                header['DRIZVER'] = self._metadata['drizzle_version']
                header.add_history('Original pixels drizzled directly; no bilinear pre-shifting.')
                header.add_history('Counts per output pixel per exposure; output pixel area scaling applied.')
            header.add_history('Equal input exposure weights; output weights include pixel overlap.')
            header.add_history('No background subtraction applied to science pixels.')
            header.add_history('Percentages refer to accepted exposures, ordered best first.')
            lookup = {int(row['frame_index']): i for i, row in enumerate(self.diagnostics)}
            rows = [lookup[int(i)] for i in self.ranked_indices[start:stop]]
            hdus = fits.HDUList([
                fits.PrimaryHDU(mean, header),
                fits.ImageHDU(coverage, name='COVERAGE'),
                fits.ImageHDU(weight, name='WEIGHT'),
                fits.BinTableHDU(self.diagnostics[rows], name='FRAMES'),
            ])
            # A failed write must not masquerade as a completed cached product.
            temporary = path.with_suffix('.fits.tmp')
            try:
                hdus.writeto(temporary, overwrite=True)
                temporary.replace(path)
            finally:
                temporary.unlink(missing_ok=True)
        with fits.open(path, memmap=False) as hdus:
            return StackImage(
                hdus[0].data.copy(), hdus['COVERAGE'].data.copy(), hdus['WEIGHT'].data.copy(),
                tuple(self._metadata['origin_xy']), self.ranked_indices[start:stop].copy(),
                path, (low, high),
                pixel_scale=self.output_scale, method=self.method, pixfrac=self.pixfrac,
            )


@contextmanager
def _source(source, hdu):
    if isinstance(source, (str, Path)):
        with fits.open(source, memmap=False) as hdus:
            image = hdus[hdu]
            if image.shape is None or len(image.shape) != 3:
                raise ValueError('Expected a FITS cube shaped (exposures, height, width)')
            yield image.shape, lambda ids: np.stack([
                np.asarray(image.section[int(i), :, :], dtype=float) for i in ids
            ]), image.header.copy()
    else:
        array = np.asarray(source)
        if array.ndim != 3:
            raise ValueError('Expected a cube shaped (exposures, height, width)')
        yield array.shape, lambda ids: np.asarray(array[ids], dtype=float), fits.Header()


def _output_folder(source, output_dir):
    if output_dir is not None:
        path = Path(output_dir).expanduser().resolve()
        path.mkdir(parents=True, exist_ok=True)
        if any(path.iterdir()):
            raise FileExistsError(f'Output folder is not empty: {path}')
    elif isinstance(source, (str, Path)):
        source = Path(source).expanduser().resolve()
        path = Path(tempfile.mkdtemp(prefix=f'{source.stem}_pastrastack_', dir=source.parent))
    else:
        path = Path(tempfile.mkdtemp(prefix='pastrastack_'))
    (path / 'data').mkdir()
    return path


def _reference(frames, config):
    """Choose a usable sharp reference from a deterministic preview sample."""
    choices = []
    for i, frame in enumerate(frames):
        catalog = detect_stars(frame, config.detection)
        required = config.min_matches if config.model == 'rigid' else 1
        if len(catalog) < required:
            continue
        anchor = config.core.reference_xy
        if anchor is None:
            anchor = catalog.xy[0]
        try:
            measured = locate_core(frame, anchor, config.core)
        except ValueError:
            continue
        choices.append((measured.quality, i, measured))
    if not choices:
        raise ValueError('No reliable reference in preview; supply reference_index or tune CoreConfig')
    return max(choices, key=lambda item: item[0])


def _diagnostic_table(diagnostics, scores):
    table = Table()
    table['frame_index'] = [d.frame_index for d in diagnostics]
    table['accepted'] = [d.accepted for d in diagnostics]
    table['method'] = [d.method for d in diagnostics]
    table['quality'] = scores
    for name in ('core_snr', 'peak_ratio', 'peak', 'flux', 'background', 'correlation',
                 'n_detected', 'n_matched', 'rms_pixels', 'rotation_deg'):
        table[name] = [getattr(d, name) for d in diagnostics]
    table['matrix'] = [d.matrix if d.matrix is not None else np.full((3, 3), np.nan)
                       for d in diagnostics]
    table['reason'] = [d.reason for d in diagnostics]
    return table


def stack(source, *, output_dir=None, config=None, ideal_psf=None, frame_indices=None,
          reference_index=None, hdu=0, batch_size=32, max_output_pixels=100_000_000,
          progress=None, method='mean', output_scale=None, pixfrac=None):
    """Align a cube, rank it, cache aligned pixels, save best 5% and all-frame means.

    Default local-core alignment assumes translation only. Pass an explicit
    AlignmentConfig(model='rigid') for fields with distinct reference stars.
    Without ideal_psf, quality is sampled peak / aperture flux, NOT Strehl.
    With a detector-sampled theoretical PSF, divide by its matching peak/flux
    ratio to obtain a finite-aperture Strehl estimate (no clipping to [0, 1]).

    method='mean' uses bilinear interpolation at native sampling (the default).
    method='drizzle' uses STScI square-drop Drizzle directly on original pixels,
    default output_scale=.5 (2x sampling per axis) and pixfrac=.8. Output counts
    are scaled by output_scale**2 to account for the output pixel area.
    Small pixfrac or insufficient subpixel coverage can leave NaN holes.

    Every accepted original exposure is resampled once onto the same full
    union canvas. On-disk float32 numerator/validity caches allow later groups
    without rereading the original cube or repeating registration/interpolation.
    Means are accumulated in float64. Cache size is approximately
    8 * accepted_frames * canvas_height * canvas_width bytes.
    The optional progress callback receives (stage, completed, total).
    """
    output_scale, pixfrac = stacking_options(method, output_scale, pixfrac)
    backend_version = drizzle_backend()[1] if method == 'drizzle' else None
    config = config or AlignmentConfig(model='core')
    if not isinstance(batch_size, (int, np.integer)) or batch_size < 1:
        raise ValueError('batch_size must be a positive integer')
    if not isinstance(max_output_pixels, (int, np.integer)) or max_output_pixels < 1:
        raise ValueError('max_output_pixels must be a positive integer')
    ideal_fraction = None if ideal_psf is None else ideal_peak_fraction(
        ideal_psf, config.core.aperture_radius,
    )
    quality_method = 'peak_fraction' if ideal_fraction is None else 'strehl_estimate'
    if ideal_fraction is None:
        warnings.warn('No ideal_psf supplied: ranking by flux-normalized peak fraction, not Strehl.',
                      UserWarning, stacklevel=2)
    report = progress or (lambda stage, done, total: None)
    with _source(source, hdu) as (shape, read, source_header):
        if not shape[0] or min(shape[1:]) < 8:
            raise ValueError('Cube must be nonempty with exposure dimensions >= 8 pixels')
        indices = validate_indices(frame_indices, shape[0])
        if reference_index is None:
            preview_ids = indices[np.unique(np.linspace(0, len(indices)-1, min(32, len(indices))).astype(int))]
            preview = read(preview_ids)
            _, offset, reference_core = _reference(preview, config)
            reference_index = int(preview_ids[offset])
            reference_frame = preview[offset].copy()
            del preview
        else:
            if not isinstance(reference_index, (int, np.integer)) or reference_index not in indices:
                raise ValueError('reference_index must be an original selected integer cube index')
            reference_index = int(reference_index)
            reference_frame = read([reference_index])[0]
            _, _, reference_core = _reference(reference_frame[None], config)
        report('reference', 1, 1)
        diagnostics = []
        for start in range(0, len(indices), batch_size):
            ids = indices[start:start+batch_size]
            batch = read(ids)
            # The reference is prepended to each bounded batch so all matrices
            # share one coordinate system, without accumulating temporal drift.
            aligned = align(np.concatenate([reference_frame[None], batch]),
                            reference_index=0, config=config)
            for i, d in enumerate(aligned.diagnostics[1:]):
                d.frame_index = int(ids[i])
                if d.frame_index == reference_index:
                    # Avoid numerical identity jitter for the actual reference.
                    d = aligned.diagnostics[0]
                    d.frame_index = reference_index
                if d.accepted and config.model != 'core':
                    try:
                        predicted = (np.linalg.inv(d.matrix) @ np.r_[reference_core.xy, 1.])[:2]
                        measured = locate_core(batch[i], predicted, config.core)
                        d.core_snr, d.peak_ratio = measured.snr, measured.peak_ratio
                        d.quality, d.peak, d.flux = measured.quality, measured.peak, measured.flux
                        d.background = measured.background
                    except ValueError as exc:
                        d.accepted = False
                        d.reason = f'Quality measurement failed: {exc}'
                diagnostics.append(d)
            report('alignment', min(start+batch_size, len(indices)), len(indices))
        accepted = [i for i, d in enumerate(diagnostics) if d.accepted and np.isfinite(d.quality)]
        if not accepted:
            raise ValueError('No exposures passed alignment and quality checks')
        scores = np.array([d.quality for d in diagnostics])
        if ideal_fraction is not None:
            scores /= ideal_fraction
        # Ties always use original cube index, independent of input subset order.
        ranked = sorted(accepted, key=lambda i: (-scores[i], diagnostics[i].frame_index))
        output_shape, origin = output_canvas(shape[1:], [diagnostics[i].matrix for i in accepted], output_scale)
        if math.prod(output_shape) > max_output_pixels:
            raise ValueError('Expanded canvas exceeds max_output_pixels; inspect alignment shifts')
        output = _output_folder(source, output_dir)
        data_dir = output / 'data'
        required_bytes = len(accepted)*math.prod(output_shape)*8
        if shutil.disk_usage(output).free < required_bytes + 64*1024**2:
            raise OSError(f'Aligned cache needs about {required_bytes/1024**3:.2f} GiB of free disk space')
        if ideal_psf is not None:
            fits.writeto(data_dir / 'ideal_psf.fits', np.asarray(ideal_psf, dtype=float))
        source_header.tofile(data_dir / 'source_header.txt', sep='\n', endcard=True, padding=False)
        _diagnostic_table(diagnostics, scores).write(data_dir / 'ranking.fits')
        cache_shape = (len(accepted), *output_shape)
        values = np.lib.format.open_memmap(data_dir / 'aligned_values.npy', mode='w+',
                                          dtype=np.float32, shape=cache_shape)
        weights = np.lib.format.open_memmap(data_dir / 'aligned_weights.npy', mode='w+',
                                           dtype=np.float32, shape=cache_shape)
        for start in range(0, len(ranked), batch_size):
            positions = ranked[start:start+batch_size]
            batch = read([diagnostics[i].frame_index for i in positions])
            for offset, (frame, i) in enumerate(zip(batch, positions)):
                if method == 'drizzle':
                    numerator, validity = drizzle_frame(
                        frame, diagnostics[i].matrix, output_shape, origin, output_scale, pixfrac,
                    )
                else:
                    numerator, validity = resample_frame(frame, diagnostics[i].matrix, output_shape, origin)
                values[start+offset], weights[start+offset] = numerator, validity
            report('resampling', min(start+batch_size, len(ranked)), len(ranked))
        values.flush()
        weights.flush()
        del values, weights
        metadata = {
            'format_version': 2, 'created': datetime.now().isoformat(),
            'source': str(Path(source).resolve()) if isinstance(source, (str, Path)) else '<array>',
            'hdu': hdu, 'n_input': len(indices), 'reference_index': reference_index,
            'ranked_indices': [diagnostics[i].frame_index for i in ranked],
            'quality_method': quality_method, 'ideal_peak_fraction': ideal_fraction,
            'config': asdict(config), 'origin_xy': origin, 'output_shape': output_shape,
            'method': method, 'output_scale': output_scale, 'pixfrac': pixfrac,
            'drizzle_version': backend_version,
        }
        (data_dir / 'processing.json').write_text(json.dumps(
            metadata, indent=2, default=lambda value: np.asarray(value).tolist(),
        )+'\n')
    result = StackResult.open(output)
    result.lucky_image
    result.all_image
    report('complete', len(accepted), len(indices))
    return result


def pastraPlot(image, *, ax=None, show=True, **imshow_kwargs):
    """Plot a StackImage or array with Matplotlib's interactive pan/zoom toolbar."""
    import matplotlib.pyplot as plt
    from .visualization import image_display_norm
    if ax is None:
        _, ax = plt.subplots()
    data = image.data if isinstance(image, AlignedStack) else np.asarray(image)
    options = dict(origin='lower', cmap='magma', interpolation='nearest')
    if not any(key in imshow_kwargs for key in ('norm', 'vmin', 'vmax')):
        options['norm'] = image_display_norm(data)
    if isinstance(image, AlignedStack):
        x, y = image.origin_xy
        scale = image.pixel_scale
        options['extent'] = (x-scale/2, x+(data.shape[1]-.5)*scale,
                             y-scale/2, y+(data.shape[0]-.5)*scale)
    options.update(imshow_kwargs)
    ax.imshow(data, **options)
    ax.set(xlabel='Reference x (pixels)', ylabel='Reference y (pixels)')
    if isinstance(image, StackImage):
        lo, hi = image.percentage_range
        ax.set_title(f'{lo:g}–{hi:g}% · {len(image.frame_indices)} exposures · {image.method}')
    if show:
        plt.show()
    return ax
