"""Rank once, align once, and lazily combine any requested percentile range."""

from contextlib import contextmanager
from dataclasses import asdict, dataclass, replace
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

from .alignment import AlignmentConfig, align, _align_frames
from .auto_selection import AUTO_VERSION, AutoSelection, select_auto
from .calibration import _load_calibration
from .observation import _observation_header
from .psf import _automatic_psf, _save_psf
from .core import ideal_peak_fraction, locate_core
from .detection import detect_stars
from .io import validate_indices, _frame_rejection_reason
from .resampling import AlignedStack, resample_frame, output_canvas, resolve_method
from .drizzling import drizzle_backend, drizzle_frame
from ._progress import _progress_reporter, _progress_scope
from .processing import (ProcessingConfig, prepare, persistent_bad_pixels, clipped_combine,
                         _calibrated_quantization_step)
from .inputs import exposure_source, stack_folder


_MAX_OUTPUT_PIXELS = 100_000_000


@dataclass
class StackImage(AlignedStack):
    """A saved equal-exposure-weight mean and its coverage maps."""
    path: Path
    percentage_range: tuple[float, float]
    auto_selection: AutoSelection | None = None


class PercentileGroups:
    """Lazy percentile lookup: '43' means 0–43%; '10-20' means 10–20%."""

    def __init__(self, result):
        self.result = result

    def __getitem__(self, key):
        if isinstance(key, str) and key.strip().lower() == 'auto':
            return self.result.auto_image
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
    """Persistent compact or cached result. Reopen with StackResult.open(output_dir).

    Percentages refer to the accepted, quality-ranked exposures. Adjacent groups
    use shared ceil(N * percentage / 100) boundaries, so never overlap. A group
    containing no exposures raises ValueError. Alignment and ranking are reused.
    Compact groups resample originals; cached groups sum saved aligned pixels.
    With alignment model='none', usable exposures without a quality score are
    retained after scored frames, in original index order. Explicit percentage
    groups may include these unranked frames; lucky_image requires a scored top 5%.
    """

    @classmethod
    def open(cls, output_dir, *, verbose=True, source=None):
        """Reopen without realigning; compact mode resamples for new groups.

        output_dir is the run folder containing data/, not an individual FITS
        file. Keep the whole folder to compute new percentile groups. Existing
        images load immediately even without originals. In compact mode, new
        groups need unchanged source data. source optionally relinks the original
        cube/file list; its content is verified before use.
        """
        result = cls()
        result.output_dir = Path(output_dir).expanduser().resolve()
        data_dir = result.output_dir / 'data'
        result._metadata = json.loads((data_dir / 'processing.json').read_text())
        if result._metadata.get('format_version') not in (1, 2, 3, 4, 5):
            raise ValueError('Unsupported PastraStack cache format')
        result.diagnostics = Table.read(data_dir / 'ranking.fits')
        result.ranked_indices = np.asarray(result._metadata['ranked_indices'], dtype=int)
        result.reference_index = result._metadata['reference_index']
        result.quality_method = result._metadata['quality_method']
        # Version 1 runs contain native-scale bilinear mean stacks.
        result.method = result._metadata.get('method', 'mean')
        result.output_scale = result._metadata.get('output_scale', 1.)
        result.pixfrac = result._metadata.get('pixfrac')
        result.calibration = result._metadata.get('calibration') or {}
        result.psf_info = result._metadata.get('psf_info') or {'status': 'legacy'}
        result.processing = result._metadata.get('processing') or {}
        result.header_info = result._metadata.get('header_info') or {'files': [], 'issues': []}
        result._report = _progress_reporter(verbose, method=result.method)
        result.storage = result._metadata.get('storage', 'cached')
        result._closed = False
        result._source_override = source
        result._verified_sources = {}
        result._matrices = {int(row['frame_index']): np.array(row['matrix']) for row in result.diagnostics}
        result._values = result._weights = None
        if result.storage == 'cached':
            result._values = np.load(data_dir / 'aligned_values.npy', mmap_mode='r')
            result._weights = np.load(data_dir / 'aligned_weights.npy', mmap_mode='r')
            expected = (len(result.ranked_indices), *result._metadata['output_shape'])
            if result._values.shape != expected or result._weights.shape != expected:
                raise ValueError('Incomplete or inconsistent aligned cache')
        elif result.storage != 'compact':
            raise ValueError('Unsupported result storage mode')
        result.group = PercentileGroups(result)
        return result

    def close(self):
        """Release mapped cache files, allowing the run folder to be moved/deleted.

        Finish group requests before closing. Already returned StackImage objects
        remain usable; reopen the run to request further groups.
        """
        self._values = None
        self._weights = None
        self._closed = True

    def __enter__(self):
        if self._closed:
            raise ValueError('StackResult is closed; reopen the saved run')
        return self

    def __exit__(self, *exc):
        self.close()

    @property
    def lucky_image(self):
        if self._metadata['config']['model'] == 'none':
            count = math.ceil(len(self.ranked_indices)*.05)
            quality = dict(zip(map(int, self.diagnostics['frame_index']),
                               np.asarray(np.ma.filled(self.diagnostics['quality'], np.nan), float)))
            if not all(np.isfinite(quality[int(i)]) for i in self.ranked_indices[:count]):
                raise ValueError('Not enough quality-ranked exposures for a lucky image. Use all_image or an explicit group; unranked exposures are last in original order.')
        return self.group['0-5']

    @property
    def all_image(self):
        """All accepted exposures; rejected alignments remain in diagnostics."""
        return self.group['100']

    @property
    def saved_auto(self):
        """Read the saved Auto decision without loading pixels or creating a stack."""
        return self._auto_product()[1]

    def _auto_product(self, update=False):
        """Resolve the saved file and its decision together, never replace old work."""
        data = self.output_dir/'data'
        updated = data/f'stack_auto_v{AUTO_VERSION}.fits'
        path = updated if updated.is_file() else data/'stack_auto.fits'
        decision = AutoSelection.from_header(fits.getheader(path)) if path.is_file() else None
        if update and decision is not None and decision.version < AUTO_VERSION:
            return updated, None
        return path, decision

    @property
    def auto_image(self):
        """Load or calculate the automatic selection. See image.auto_selection for details."""
        return self._auto_group(create=True)

    def update_auto(self):
        """Create Auto with the current algorithm, preserving any earlier FITS."""
        return self._auto_group(create=True, update=True)

    def _auto_group(self, *, create, update=False):
        if self._closed:
            raise ValueError('StackResult is closed; reopen the saved run')
        path, decision = self._auto_product(update)
        if decision is None:
            if not create:
                raise FileNotFoundError('Auto has not been saved for this observation.')
            with _progress_scope(group='Auto', auto_stage='preview'):
                decision = select_auto(self)
        high = 100*decision.count/len(self.ranked_indices)
        with _progress_scope(group=f'Auto · {decision.count}/{len(self.ranked_indices)} frames',
                             auto_stage='combine'):
            return self._group_impl(0., high, create=create, auto=decision, auto_path=path)

    @property
    def saved_groups(self):
        """Explicit percentage ranges on disk. Check saved_auto for the Auto group."""
        ranges = []
        for path in (self.output_dir/'data').glob('stack_*.fits'):
            try:
                low, high = map(float, path.stem[6:].split('_'))
                if (0 <= low < high <= 100 and
                        path.name == f'stack_{low:.17g}_{high:.17g}.fits'):
                    ranges.append((low, high))
            except ValueError:
                continue
        return sorted(ranges)

    def _group(self, low, high, *, create=True):
        with _progress_scope(group=f'{low:g}–{high:g}%'):
            return self._group_impl(low, high, create=create)

    def _group_impl(self, low, high, *, create=True, auto=None, auto_path=None):
        if self._closed:
            raise ValueError('StackResult is closed; reopen the saved run')
        n = len(self.ranked_indices)
        # A fractional percentage can round up to one extra frame. Auto has
        # already selected an exact rank, including for non-divisible counts.
        start, stop = (0, auto.count) if auto else (math.ceil(n*low/100), math.ceil(n*high/100))
        if start == stop:
            raise ValueError(f'No exposures in {low:g}–{high:g}% of {n} accepted frames')
        path = auto_path or self.output_dir / 'data' / f'stack_{low:.17g}_{high:.17g}.fits'
        if not path.exists():
            if not create:
                raise FileNotFoundError(f'{low:g}–{high:g}% is not saved. Explicitly request a new group to calculate it.')
            stage = f'Stacking {low:g}–{high:g}%'
            self._report(stage, 0, stop-start)
            shape = tuple(self._metadata['output_shape'])
            total, weight = np.zeros(shape), np.zeros(shape)
            coverage = np.zeros(shape, dtype=np.int32)
            clipping = self.processing.get('clip_sigma')
            rejected = np.zeros(shape, dtype=np.int32)
            if self.storage == 'compact':
                from .compact import combine
                total, weight, coverage, rejected = combine(self, start, stop)
            elif clipping is not None and stop-start >= self.processing.get('clip_min_frames', 8):
                total, weight, coverage, rejected = clipped_combine(
                    self._values, self._weights, start, stop, clipping,
                    self.processing.get('clip_min_frames', 8), self._report,
                    quantization_step=self.processing.get('quantization_step', 0.0))
            else:
                for offset in range(start, stop, 32):
                    end = min(stop, offset+32)
                    total += np.sum(self._values[offset:end], axis=0, dtype=np.float64)
                    weights = self._weights[offset:end]
                    weight += np.sum(weights, axis=0, dtype=np.float64)
                    coverage += np.sum(weights > 1e-8, axis=0, dtype=np.int32)
                    if end < stop:
                        self._report(stage, end-start, stop-start)
            self._report('Writing group FITS', 0, 1)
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
            if auto:
                auto.write_header(header)
            header['KERNEL'] = 'square' if self.method == 'drizzle' else 'bilinear'
            header['FLXSCALE'] = (self.output_scale**2, 'Input counts scaled by output/input pixel area')
            calibration = self.calibration
            header['PSFSRC'] = self.psf_info['status']
            if self.psf_info.get('reason'):
                # JSON keeps the original Unicode reason; FITS cards require ASCII.
                reason = self.psf_info['reason'].encode('ascii', 'backslashreplace').decode('ascii')
                header.add_history('PSF fallback: '+reason)
            if self.psf_info.get('model'):
                header['PSFMODEL'] = self.psf_info['model']
                header.add_history('Finite-aperture PSF normalization; see data/ideal_psf.fits.')
            if self.psf_info.get('measurement_filter'):
                header.add_history(self.psf_info['measurement_filter'])
            header['BIASCOR'] = ('bias' in calibration
                                 or calibration.get('science_bias_corrected', False)
                                 or ('dark' in calibration and not calibration['dark'].get('input_bias_corrected', True)))
            header['DARKCOR'] = 'dark' in calibration
            header['SIGCLIP'] = clipping is not None and stop-start >= self.processing.get('clip_min_frames',8)
            if clipping is not None:
                header['CLIPSIG'] = clipping
                header['CLIPQ'] = (self.processing.get('quantization_step', 0.0),
                                   'Conservative intensity step in output units')
                header.add_history('Rejection: '+self.processing.get('rejection_algorithm', 'legacy'))
            header['NBADPIX'] = self.processing.get('masked_pixels',0)
            if self.processing.get('quality_bad_pixel_algorithm') and header['NBADPIX']:
                header.add_history('Ranking flux may estimate isolated masked wing pixels from neighbours;')
                header.add_history('missing area and signal <=1%. Science defects remain masked.')
            header['FLATCOR'] = 'flat' in calibration
            if calibration:
                header['CALFILE'] = calibration['file']
                header['CALMASK'] = calibration['invalid_pixels']
                for kind in ('bias', 'dark', 'flat'):
                    if kind in calibration:
                        header[kind.upper()+'FILE'] = Path(calibration[kind]['path']).name
                        header[kind.upper()+'SHA'] = calibration[kind]['sha256']
                if 'flat' in calibration:
                    header['FLATNORM'] = calibration['flat']['normalization']
                header.add_history('Detector calibration applied before alignment, ranking and resampling.')
            if self.method == 'drizzle':
                header['PIXFRAC'] = (self.pixfrac, 'Drop width as a fraction of input pixel width')
                header['DRIZVER'] = self._metadata['drizzle_version']
                header.add_history('Original pixels drizzled directly; no bilinear pre-shifting.')
                header.add_history('Counts per output pixel per exposure; output pixel area scaling applied.')
            header.add_history('Equal input exposure weights; output weights include pixel overlap.')
            header.add_history('No sky-background subtraction applied to science pixels.')
            header.add_history('Percentages refer to accepted exposures, ordered best first.')
            lookup = {int(row['frame_index']): i for i, row in enumerate(self.diagnostics)}
            rows = [lookup[int(i)] for i in self.ranked_indices[start:stop]]
            header['NUNRANK'] = int(np.count_nonzero(~np.isfinite(np.ma.filled(self.diagnostics['quality'][rows], np.nan))))
            if self._metadata['config']['model'] == 'none':
                header.add_history('No alignment: input pixel positions retained; identity transforms.')
                header.add_history('Unmeasured-quality exposures follow ranked frames in original index order.')
            hdus = fits.HDUList([
                fits.PrimaryHDU(mean, header),
                fits.ImageHDU(coverage, name='COVERAGE'),
                fits.ImageHDU(weight, name='WEIGHT'),
                fits.ImageHDU(rejected, name='REJECTED'),
                fits.BinTableHDU(self.diagnostics[rows], name='FRAMES'),
            ])
            # A failed write must not masquerade as a completed cached product.
            # Separate callers may request the same uncached group concurrently.
            # Each writes its own complete file before atomically replacing it.
            with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f'.{path.stem}_',
                                             suffix='.fits.tmp', delete=False) as handle:
                temporary = Path(handle.name)
            try:
                hdus.writeto(temporary, overwrite=True)
                try:
                    temporary.replace(path)
                except PermissionError:
                    # Windows cannot replace a file while another caller reads
                    # it. Another writer has already published this immutable
                    # group, so use that complete file and discard our duplicate.
                    if not path.is_file():
                        raise
            finally:
                temporary.unlink(missing_ok=True)
            self._report(stage, stop-start, stop-start)
        self._report('Loading saved group', 1, 1)
        with fits.open(path, memmap=False) as hdus:
            return StackImage(
                hdus[0].data.copy(), hdus['COVERAGE'].data.copy(), hdus['WEIGHT'].data.copy(),
                tuple(self._metadata['origin_xy']), self.ranked_indices[start:stop].copy(),
                path, (low, high), auto_selection=auto,
                pixel_scale=self.output_scale, method=self.method, pixfrac=self.pixfrac,
            )


@contextmanager
def _source(source, hdu):
    with exposure_source(source, hdu) as opened:
        yield opened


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


def _reference(frames, config, rejections=None):
    """Choose a usable sharp reference from a deterministic preview sample."""
    from collections import Counter
    choices = []
    failures = Counter()
    for i, frame in enumerate(frames):
        rejection = rejections[i] if rejections is not None else _frame_rejection_reason(frame)
        if rejection is not None:
            failures[str(rejection)] += 1
            continue
        catalog = detect_stars(frame, config.detection)
        required = config.min_matches if config.model == 'rigid' else 1
        if len(catalog) < required:
            failures[f'Fewer than {required} detected reference stars'] += 1
            continue
        anchor = config.core.reference_xy
        if anchor is None:
            anchor = catalog.xy[0]
        try:
            measured = locate_core(frame, anchor, config.core,
                                   background=catalog.background, noise=catalog.noise)
        except ValueError as exc:
            failures[str(exc)] += 1
            continue
        choices.append((measured.quality, i, measured))
    if not choices:
        if config.model == 'none':
            for i, frame in enumerate(frames):
                if ((rejections[i] if rejections is not None else _frame_rejection_reason(frame)) is None
                        and _frame_rejection_reason(frame) is None):
                    return np.nan, i, None
        detail = '; '.join(f'{reason} ({count}/{len(frames)} exposures)'
                           for reason, count in failures.most_common(3))
        raise ValueError('No reliable reference in preview. '+detail+
                         '. Try another reference exposure or inspect the anchor and bad-pixel mask.')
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


def _requested_groups(groups):
    """Validate requested groups before reading science or creating output."""
    if groups is None:
        return []
    if isinstance(groups, str):
        groups = groups.split(',')
    result = []
    for value in groups:
        key = str(value).strip()
        if key.lower() in ('lucky', 'lucky_image', 'luckyimage'):
            canonical = 'lucky'
        elif key.lower() == 'auto':
            canonical = 'auto'
        else:
            try:
                parts = key.split('-')
                low, high = (0., float(parts[0])) if len(parts) == 1 else map(float, parts)
                if not (np.isfinite([low, high]).all() and 0 <= low < high <= 100):
                    raise ValueError
            except (TypeError, ValueError):
                raise ValueError(f'Invalid group {value!r}. Use 5, auto, 100 or 10-20.') from None
            canonical = f'{low:.17g}-{high:.17g}'
        if canonical not in result:
            result.append(canonical)
    return result


def stack(source, *, output_dir=None, method: str | tuple[str, float, float] = 'mean',
          verbose=True, groups=None, storage='compact', calibration=None, config=None, ideal_psf=None, instrument=None, frame_indices=None,
          reference_index=None, hdu=0, batch_size=32, processing=None):
    """Align and rank a cube; combine and save only requested percentile groups.

    Default local-core alignment assumes translation only. Pass an explicit
    AlignmentConfig(model='rigid') for fields with distinct reference stars.
    Generate an ideal PSF from known instrument information when possible.
    Otherwise quality is sampled peak / aperture flux, NOT Strehl.
    With a detector-sampled theoretical PSF, divide by its matching peak/flux
    ratio to obtain a finite-aperture Strehl estimate (no clipping to [0, 1]).

    method='mean' uses bilinear interpolation at native sampling (the default).
    method=('drizzle', .8, .5) uses STScI square-drop Drizzle directly on original
    pixels with footprint .8 and half-size output pixels (2x sampling per axis).
    method='drizzle' uses those same defaults. Output counts
    are scaled by output_scale**2 to account for the output pixel area.
    Small pixfrac or insufficient subpixel coverage can leave NaN holes.

    Compact storage retains source references, transformations and calibration,
    and resamples requested groups on demand without aligned-cube files. Array
    inputs get a lossless native copy. Cached storage instead saves float32
    numerator/validity cubes (~8 * accepted_frames * canvas_height * canvas_width
    bytes). Both use the same float32 resampled values and float64 accumulation.
    Parameters
    ----------
    source : path, sequence of paths, or ndarray
        FITS cube, SER recording, list of compatible 2-D FITS exposures, observing folder,
        or array shaped (exposure, row, column). A folder returns a dictionary
        of named StackResults; each cube is a job and compatible 2-D files
        are grouped by target, filter, directory and detector setup.
    output_dir : path, optional
        Empty/new output folder. By default, create a unique folder beside the
        input file (or a temporary folder for an array).
    method : str or tuple, default 'mean'
        'mean' for native-scale bilinear stacking; ('drizzle', pixfrac,
        output_scale) for Drizzle, e.g. ('drizzle', 0.8, 0.5). The tuple order
        is method name, footprint width, output pixel width. Both widths are
        relative to an original detector pixel. 'drizzle' alone uses 0.8, 0.5.
        Footprint must be in (0, 1]; output pixel width must be positive.
        Both methods include alignment and ranking.
    verbose : bool, default True
        Print stage progress and the saved output location. False silences these
        messages, including later group creation. Scientific warnings remain.
    groups : sequence or comma-separated str, optional
        Groups to combine and save now, e.g. [5, 'auto', 100] or '1,5,10-20'.
        Auto selects a ranked prefix using quality gaps and core concentration.
        See result.auto_image.auto_selection for its measured preview changes.
        None prepares the ranked result without creating any stacked groups.
        Later .group[...] / .lucky_image / .all_image requests create and save
        just that selection. No 5% or 100% stack is created implicitly.
    storage : {'compact', 'cached'}, default 'compact'
        Compact needs original files only when creating new groups; existing
        saved stacks open independently. Cached uses more disk but avoids later
        resampling and works without originals. Exact sigma clipping in compact
        mode can require many resampling passes; cached is faster for large clipped jobs.
    calibration : mapping or folder path, optional
        Master FITS paths with optional bias, dark, flat and bad_pixels keys.
        Masters must be 2-D primary-HDU images matching
        the science detector region and orientation. Subtract bias, then divide by
        the flat normalized to its median positive finite value, before alignment,
        ranking and resampling. The supplied flat must already be bias-corrected.
        Invalid master pixels are masked. Raw saturation thresholds remain in raw
        counts. Darks must match the exposure time; no scaling is inferred.
        Raw darks include bias, which is subtracted only once. A bias-corrected
        dark requires a bias or already bias-corrected science. None applies no
        detector calibration for file/array inputs; folder inputs auto-discover
        labelled calibrations. No automatic cropping/flipping is performed. Masters are saved with
        the run; later percentile groups need no original calibration files.
        A folder path discovers labelled bias/flat data, builds missing masters
        with sigma clipping, and caches them in its PastraStack_masters subfolder.
        Ambiguous or incompatible automatic calibration raises an error.
    config : AlignmentConfig, optional
        Advanced alignment settings. Default local-core model measures translation
        only. Use model='rigid' for rotation with enough distinct reference stars.
        model='none' retains input positions and attempts quality measurements
        without requiring anchor matches. Unscored usable frames are kept last,
        in original index order, and remain in the full stack.
    ideal_psf : 2-D ndarray, optional
        Calibrated, detector-sampled theoretical PSF for a Strehl estimate.
        Overrides automatic PSF generation.
    instrument : mapping or JSON path, optional
        Optional instrument properties: diameter_m, obscuration (diameter ratio),
        pixel_scale_arcsec (input pixels), and wavelength_nm, or wavelengths_nm
        with photon_weights. A filters mapping may provide wavelength settings
        per FILTER name. Otherwise use instrument.json beside the cube or in its
        parent observation folder when the cube is inside science/.
        Header DIAM_M, OBSCFRAC, PIXSCALE and WAVE_NM are also supported, with
        celestial WCS as an alternative pixel scale. Explicit profile values win.
        Exact TELHDR_/CAMHDR_ companions supplement embedded headers from nearby
        headers/ or AstraLux_header/ directories. Missing/ambiguous information
        falls back to normalized peak sharpness. See result.psf_info for details.
    frame_indices : sequence of int, optional
        Original zero-based exposure indices to process; default all exposures.
    reference_index : int, optional
        Original index of the reference, among selected exposures. Default chooses
        a sharp usable exposure from up to 32 preview frames. Nearly blank exposures
        (at least 99% exact zeros among finite pixels) cannot be used, even explicitly.
    hdu : int or str, default 0
        FITS extension containing the cube.
    batch_size : int, default 32
        Exposures read per batch; reduce to limit working memory.
    processing : ProcessingConfig, optional
        Persistent isolated bad-pixel masking (enabled), optional science
        clipping (clip_sigma=None by default), Bayer green-superpixel conversion
        (auto from BAYERPAT), optional crop in the prepared grid and raw saturation.
        Calibration occurs before Bayer conversion; transforms and Drizzle widths
        use prepared pixels. See result.processing and data/bad_pixels.fits.

    Returns
    -------
    StackResult
        .lucky_image is the top 5%; .all_image includes all accepted exposures;
        .group['10'] selects the top 10%; .group['10-20'] selects ranks 10–20%.
        Each image has .data and .path. Reopen with StackResult.open(output_dir).

    Examples
    --------
    >>> result = stack('observation.fits', method=('drizzle', 0.8, 0.5))
    >>> pastraPlot(result.group['10'])
    """
    groups = _requested_groups(groups)
    if storage not in ('compact', 'cached'):
        raise ValueError("storage must be 'compact' or 'cached'")
    if isinstance(source, (str, Path)) and Path(source).expanduser().is_dir():
        return stack_folder(source, dict(output_dir=output_dir, method=method, verbose=verbose,
            storage=storage, groups=groups,
            calibration=calibration, config=config, ideal_psf=ideal_psf, instrument=instrument,
            frame_indices=frame_indices, reference_index=reference_index, hdu=hdu,
            batch_size=batch_size, processing=processing))
    processing = ProcessingConfig() if processing is None else processing
    if not isinstance(processing, ProcessingConfig):
        raise ValueError('processing must be a ProcessingConfig')
    source_anchor = source[0] if isinstance(source,(list,tuple)) and source and isinstance(source[0],(str,Path)) else source
    method, output_scale, pixfrac = resolve_method(method)
    backend_version = drizzle_backend()[1] if method == 'drizzle' else None
    config = config or AlignmentConfig(model='core')
    if (isinstance(batch_size, (bool, np.bool_))
            or not isinstance(batch_size, (int, np.integer)) or batch_size < 1):
        raise ValueError('batch_size must be a positive integer')
    ideal_fraction = None if ideal_psf is None else ideal_peak_fraction(
        ideal_psf, config.core.aperture_radius,
    )
    # Fail before reading/alignment; _output_folder checks again before writing.
    if output_dir is not None:
        destination = Path(output_dir).expanduser().resolve()
        if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
            raise FileExistsError(f'Output folder is not empty or is not a directory: {destination}')
    report = _progress_reporter(verbose, method=method)
    report('preparation', 0, 1)
    with _source(source, hdu) as (shape, read, source_header):
        source_shape = shape
        observation_header, header_info = _observation_header(source_anchor, source_header)
        if ideal_psf is None and processing.bayer != 'none' and observation_header.get('BAYERPAT'):
            psf_info = {'status':'fallback', 'reason':'Bayer superpixels need a supplied PSF matched to the green response and sampling.'}
        elif ideal_psf is None:
            ideal_psf, psf_info = _automatic_psf(
                source_anchor, observation_header, instrument, config.core.aperture_radius, header_info,
            )
            if ideal_psf is not None:
                ideal_fraction = ideal_peak_fraction(ideal_psf, config.core.aperture_radius)
        else:
            psf_info = {'status': 'supplied', 'model': 'user_supplied', 'reason': None}
        measurement_core = config.core
        if config.core.optics_filter:
            if config.model != 'core':
                raise ValueError('Experimental optics filtering currently supports single-star core alignment only.')
            if ideal_psf is None:
                warnings.warn('Optics filter unavailable without a theoretical PSF; using normal core measurements.', UserWarning)
                measurement_core = replace(config.core, optics_filter=False)
                psf_info['measurement_filter'] = 'unavailable; normal core measurements'
            else:
                from .optics_filter import psf_kernel, filtered_ideal_fraction
                kernel = psf_kernel(ideal_psf, config.core.aperture_radius)
                measurement_core = replace(config.core, _optics_kernel=kernel)
                ideal_fraction = filtered_ideal_fraction(ideal_psf, kernel, config.core.aperture_radius,
                                                         config.core.peak_oversample)
                psf_info['measurement_filter'] = f'Experimental PSF-OTF / {config.core.peak_oversample}x Fourier peak sampling'
        quality_method = 'peak_fraction' if ideal_fraction is None else 'strehl_estimate'
        if measurement_core.optics_filter:
            quality_method = 'filtered_peak_ratio'
        if ideal_fraction is None:
            warnings.warn('Ranking by flux-normalized peak fraction, not Strehl. '+psf_info['reason'],
                          UserWarning, stacklevel=2)
        if not shape[0] or min(shape[1:]) < 8:
            raise ValueError('Cube must be nonempty with exposure dimensions >= 8 pixels')
        indices = validate_indices(frame_indices, shape[0])
        if calibration:
            report('Loading calibration', 0, 1)
        from .auto_calibration import _automatic_calibration, _OptionalCalibrationFolder
        if isinstance(calibration, (str, Path, _OptionalCalibrationFolder)):
            optional = isinstance(calibration, _OptionalCalibrationFolder)
            masters = _automatic_calibration(calibration.path if optional else calibration,
                                             source_anchor, shape[1:], observation_header, report,
                                             optional=optional)
        else:
            masters = _load_calibration(calibration, shape[1:], observation_header)
        working_config = replace(config, core=replace(measurement_core, saturation=None),
                                 detection=replace(config.detection, saturation=None))
        raw_rejections = {}
        thresholds = [v for v in (config.core.saturation, config.detection.saturation,
                                  processing.saturation, source_header.get('SATURATE')) if v is not None]
        saturation = min(thresholds) if thresholds else None
        if masters is not None:
            masters.metadata['raw_saturation'] = saturation
        raw_read = read
        quantization_step = _calibrated_quantization_step(
            getattr(raw_read, 'quantization_step', 0.0), masters)
        # Drizzle returns flux per output pixel (iscale=output_scale**2).
        quantization_step *= output_scale**2
        def prepared_read(ids):
            raw = raw_read(ids)
            for index, frame in zip(ids, raw):
                raw_rejections[int(index)] = _frame_rejection_reason(frame)
            if masters is not None:
                data = masters.apply(raw, saturation=saturation)
            else:
                data = raw  # exposure_source returns an independent read buffer.
                if saturation is not None:
                    data[raw >= saturation] = np.nan
            return prepare(data, observation_header, processing, _copy=False)
        shape = (shape[0], *prepared_read([indices[0]]).shape[1:])
        if min(shape[1:]) < 8:
            raise ValueError('Prepared exposures must have dimensions >= 8 pixels')
        bad_mask = persistent_bad_pixels(prepared_read, indices, shape[1:], processing, report)
        working_config = replace(working_config, core=replace(
            working_config.core, _quality_bad_pixels=bad_mask))
        def read(ids):
            data = prepared_read(ids)
            data[:,bad_mask] = np.nan
            return data
        if masters is not None:
            report('Loading calibration', 1, 1)
        report('preparation', 1, 1)
        report('quality_reference' if config.model == 'none' else 'reference', 0, 1)
        if reference_index is None:
            preview_ids = indices[np.unique(np.linspace(0, len(indices)-1, min(32, len(indices))).astype(int))]
            preview = read(preview_ids)
            rejections = [raw_rejections[int(i)] for i in preview_ids]
            _, offset, reference_core = _reference(preview, working_config, rejections)
            reference_index = int(preview_ids[offset])
            reference_frame = preview[offset].copy()
            del preview
        else:
            if not isinstance(reference_index, (int, np.integer)) or reference_index not in indices:
                raise ValueError('reference_index must be an original selected integer cube index')
            reference_index = int(reference_index)
            reference_frame = read([reference_index])[0]
            rejection = raw_rejections[reference_index]
            if rejection is not None:
                raise ValueError(f'Selected reference {reference_index} rejected: {rejection}')
            _, _, reference_core = _reference(reference_frame[None], working_config, [rejection])
        report('quality_reference' if config.model == 'none' else 'reference', 1, 1)
        from .alignment import _selected_catalog
        reference_catalog = (_selected_catalog(detect_stars(reference_frame, working_config.detection), working_config)
                             if config.model != 'none' else None)
        reference_anchors = (np.empty((0, 2)) if config.model == 'none' else
                             reference_core.xy[None, :] if config.model == 'core' else reference_catalog.xy)
        report('quality' if config.model == 'none' else 'alignment', 0, len(indices))
        diagnostics = []
        for start in range(0, len(indices), batch_size):
            ids = indices[start:start+batch_size]
            batch = read(ids)
            # The reference is prepended to each bounded batch so all matrices
            # share one coordinate system, without accumulating temporal drift.
            prepared = np.concatenate([reference_frame[None], batch])
            aligned = _align_frames(prepared, np.arange(len(prepared)), 0, working_config,
                                    [None]+[raw_rejections[int(i)] for i in ids])
            for i, d in enumerate(aligned.diagnostics[1:]):
                d.frame_index = int(ids[i])
                if d.frame_index == reference_index:
                    # Avoid numerical identity jitter for the actual reference.
                    d = aligned.diagnostics[0]
                    d.frame_index = reference_index
                if d.accepted and config.model != 'core':
                    try:
                        if reference_core is None:
                            raise ValueError('No reliable quality reference in preview')
                        predicted = (np.linalg.inv(d.matrix) @ np.r_[reference_core.xy, 1.])[:2]
                        # Index zero is the prepended reference; reuse statistics
                        # from this exact prepared exposure, including after skips.
                        catalog = aligned.catalogs[i+1] if aligned.catalogs else None
                        measured = locate_core(batch[i], predicted, working_config.core,
                                               background=catalog.background if catalog is not None else None,
                                               noise=catalog.noise if catalog is not None else None)
                        d.core_snr, d.peak_ratio = measured.snr, measured.peak_ratio
                        d.quality, d.peak, d.flux = measured.quality, measured.peak, measured.flux
                        d.background = measured.background
                    except ValueError as exc:
                        d.accepted = config.model == 'none'
                        d.reason = (f'Alignment skipped; quality unavailable: {exc}' if d.accepted else
                                    f'Quality measurement failed: {exc}')
                diagnostics.append(d)
            report('quality' if config.model == 'none' else 'alignment', min(start+batch_size, len(indices)), len(indices))
        accepted = [i for i, d in enumerate(diagnostics)
                    if d.accepted and (config.model == 'none' or np.isfinite(d.quality))]
        if not accepted:
            raise ValueError('No exposures passed alignment and quality checks')
        scores = np.array([d.quality for d in diagnostics])
        if ideal_fraction is not None:
            scores /= ideal_fraction
        # Ties always use original cube index, independent of input subset order.
        ranked = sorted(accepted, key=lambda i: (not np.isfinite(scores[i]),
                        -scores[i] if np.isfinite(scores[i]) else 0., diagnostics[i].frame_index))
        unranked = sum(not np.isfinite(scores[i]) for i in accepted)
        if unranked:
            warnings.warn(f'No alignment: {unranked}/{len(accepted)} usable exposures have no reliable '
                          'quality score. They remain in the full stack and follow scored exposures '
                          'in original index order.', UserWarning, stacklevel=2)
        if unranked == len(accepted):
            quality_method = 'unranked'
        output_shape, origin = output_canvas(shape[1:], [diagnostics[i].matrix for i in accepted], output_scale)
        if math.prod(output_shape) > _MAX_OUTPUT_PIXELS:
            raise ValueError('Expanded canvas exceeds the internal pixel limit; inspect alignment shifts or output scale')
        output = _output_folder(source, output_dir)
        data_dir = output / 'data'
        required_bytes = len(accepted)*math.prod(output_shape)*8 if storage == 'cached' else 0
        # Each requested image: float64 science/weight + int32 maps.
        required_bytes += len(groups)*math.prod(output_shape)*24
        if storage == 'compact' and not isinstance(source, (str, Path)) and not (
                isinstance(source, (list, tuple)) and source and isinstance(source[0], (str, Path))):
            required_bytes += np.asarray(source).nbytes
        comparison_requested = '0-100' in groups
        if comparison_requested:
            required_bytes += math.prod(shape[1:])*8  # Native comparison + coverage.
        if masters is not None:
            required_bytes += sum(a.nbytes for a in (masters.bias, masters.dark, masters.flat, masters.invalid) if a is not None)
        if shutil.disk_usage(output).free < required_bytes + 64*1024**2:
            raise OSError(f'{storage.capitalize()} output needs about {required_bytes/1024**3:.2f} GiB of free disk space')
        source_manifest = None
        if storage == 'compact':
            from .compact import snapshot_source
            report('Recording original source', 0, 1)
            source_manifest = snapshot_source(source, output)
            report('Recording original source', 1, 1)
        fits.writeto(data_dir / 'bad_pixels.fits', bad_mask.astype(np.uint8), checksum=True)
        if isinstance(source,(list,tuple)) and source and isinstance(source[0],(str,Path)):
            (data_dir / 'input_files.json').write_text(json.dumps([str(Path(p).resolve()) for p in source],indent=2)+'\n')
        if ideal_psf is not None:
            _save_psf(data_dir / 'ideal_psf.fits', ideal_psf, psf_info, ideal_fraction)
        if masters is not None:
            masters.save(data_dir)
        source_header.tofile(data_dir / 'source_header.txt', sep='\n', endcard=True, padding=False)
        if header_info['files'] or storage == 'compact':
            observation_header.tofile(data_dir / 'observation_header.txt', sep='\n', endcard=True, padding=False)
        _diagnostic_table(diagnostics, scores).write(data_dir / 'ranking.fits')
        cache_shape = (len(accepted), *output_shape)
        if storage == 'cached':
            values = np.lib.format.open_memmap(data_dir / 'aligned_values.npy', mode='w+',
                                              dtype=np.float32, shape=cache_shape)
            weights = np.lib.format.open_memmap(data_dir / 'aligned_weights.npy', mode='w+',
                                               dtype=np.float32, shape=cache_shape)
        scan_frames = storage == 'cached' or comparison_requested
        scan_label = 'Cache aligned exposures' if storage == 'cached' else 'Build requested 100% comparison'
        report('resampling', 0, 1)
        if not scan_frames:
            report('Compact storage: reuse saved transforms for requested groups', 1, 1)
        unaligned_sum = np.zeros(shape[1:], dtype=np.float64)
        unaligned_count = np.zeros(shape[1:], dtype=np.int32)
        for start in range(0, len(ranked) if scan_frames else 0, batch_size):
            positions = ranked[start:start+batch_size]
            batch = read([diagnostics[i].frame_index for i in positions])
            for offset, (frame, i) in enumerate(zip(batch, positions)):
                if comparison_requested:
                    finite = np.isfinite(frame)
                    unaligned_sum += np.where(finite, frame, 0.)
                    unaligned_count += finite
                if storage == 'compact':
                    continue
                if method == 'drizzle':
                    numerator, validity = drizzle_frame(
                        frame, diagnostics[i].matrix, output_shape, origin, output_scale, pixfrac,
                    )
                else:
                    numerator, validity = resample_frame(frame, diagnostics[i].matrix, output_shape, origin)
                values[start+offset], weights[start+offset] = numerator, validity
            report(scan_label, min(start+batch_size, len(ranked)), len(ranked))
        if storage == 'cached':
            values.flush()
            weights.flush()
            del values, weights
        report('resampling', 1, 1)
        if comparison_requested:
            unaligned = np.full(shape[1:], np.nan)
            np.divide(unaligned_sum, unaligned_count, out=unaligned, where=unaligned_count > 0)
            comparison_header = fits.Header({'NCOMBINE': len(ranked), 'OUTSCALE': 1.,
                                             'ORIGINX': 0., 'ORIGINY': 0.})
            comparison_header.add_history('Unaligned arithmetic mean of the same accepted prepared exposures.')
            comparison_header.add_history('Calibration and masks applied; no registration or sigma clipping.')
            fits.HDUList([fits.PrimaryHDU(unaligned.astype(np.float32), header=comparison_header),
                          fits.ImageHDU(unaligned_count, name='COVERAGE')]).writeto(data_dir/'unaligned.fits', checksum=True)
        metadata = {
            # Older readers must not create groups that omit calibration provenance.
            'format_version': 5, 'created': datetime.now().isoformat(),
            'storage': storage, 'source_manifest': source_manifest,
            'source_shape': source_shape, 'raw_saturation': saturation,
            'source': str(Path(source).resolve()) if isinstance(source, (str, Path)) else '<array>',
            'hdu': hdu, 'n_input': len(indices), 'reference_index': reference_index,
            'reference_xy': reference_core.xy.tolist() if reference_core is not None else None,
            'reference_anchors': reference_anchors.tolist(),
            'ranked_indices': [diagnostics[i].frame_index for i in ranked],
            'quality_method': quality_method, 'ideal_peak_fraction': ideal_fraction,
            'psf_info': psf_info, 'header_info': header_info,
            'config': asdict(config), 'origin_xy': origin, 'output_shape': output_shape,
            'method': method, 'output_scale': output_scale, 'pixfrac': pixfrac,
            'drizzle_version': backend_version,
            'processing': {**asdict(processing), 'masked_pixels':int(bad_mask.sum()),
                           'bayer_pattern':source_header.get('BAYERPAT'), 'prepared_shape':shape[1:],
                           'bad_pixel_algorithm':'persistent-isolated-median5-v1',
                           'quality_bad_pixel_algorithm':'isolated-wing-neighbour-mean-area-and-signal-max1pct-v1',
                           'quantization_step':quantization_step,
                           'rejection_algorithm':'one-pass-median-mad-quantization-floor-v2'},
            'calibration': masters.metadata if masters is not None else None,
        }
        (data_dir / 'processing.json').write_text(json.dumps(
            metadata, indent=2, default=lambda value: np.asarray(value).tolist(),
        )+'\n')
    result = StackResult.open(output, verbose=verbose)
    result._report = report
    report('saving', 0, 1)
    for index, group in enumerate(groups):
        with _progress_scope(group_index=index+1, group_count=len(groups)):
            if group == 'lucky':
                result.lucky_image
            else:
                result.group[group]
    report('saving', 1, 1)
    report('complete', len(accepted), len(indices))
    if verbose:
        print(f'PastraStack: saved to {result.output_dir}', flush=True)
    return result


def pastraPlot(image, *images, ax=None, show=True, controls=None, titles=None,
              ncols=3, **imshow_kwargs):
    """Plot one image or several images with shared display controls.

    Accepts StackImage/AlignedStack objects or 2-D arrays, either as separate
    arguments or one list (a 3-D array is also a sequence of images).
    Brightness, contrast, black/white levels and Linear/Log/Asinh/Sqrt controls
    affect colour mapping only, never pixel data or saved FITS files. Panels
    share an intensity scale, initially based on the first image. Use controls=False
    for a plain figure. An interactive Matplotlib backend is needed for widgets.

    titles optionally supplies one title per image; ncols limits panels per row.
    Returns one Axes for a single image, or a flat array of Axes for several.
    Existing ax= calls remain supported for a single image without controls;
    controls default to enabled only when creating a new figure.
    Other keywords are passed to imshow (e.g. cmap='gray', norm=...). Reset
    restores the original normalization; moving controls selects a built-in stretch.

    >>> pastraPlot(result.lucky_image, result.group['30'], result.all_image)
    """
    from .plotting import plot_images
    return plot_images(image, *images, ax=ax, show=show, controls=controls,
                       titles=titles, ncols=ncols, **imshow_kwargs)
