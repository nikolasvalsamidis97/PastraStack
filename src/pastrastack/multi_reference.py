"""Independent automatic PSF measurements with a median across references."""
from concurrent.futures import CancelledError
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from astropy.table import Table

from .binary_psf import pixel_pair_measurements, write_measurement_csv
from .measurement_batch import file_stamp, fit_system, psf_sampling, system_type
from .reference_comparison import load_reference, reference_files


@dataclass
class ReferenceFit:
    """Keep scalar results only, even when the folder contains many images."""
    path: Path
    grade: str = 'Rejected'
    notes: str = ''
    pairs: dict = field(default_factory=dict)
    details: dict = field(default_factory=dict)
    included: bool = False


@dataclass(frozen=True)
class RatioSummary:
    pair: str
    count: int
    median: float
    low: float
    high: float
    mad: float

    @property
    def spread(self):
        return (self.high-self.low)/self.median

    @property
    def disagrees(self):
        return round(self.spread, 12) > .05


def summarize(rows):
    used = [r for r in rows if r.included and r.pairs]
    if len(used) < 2:
        return []
    summaries = []
    for pair in used[0].pairs:
        ratios = np.array([r.pairs[pair]['brightness_ratio'] for r in used])
        median = float(np.median(ratios))
        summaries.append(RatioSummary(pair, len(used), median, float(ratios.min()),
                                      float(ratios.max()), float(np.median(abs(ratios-median)))))
    return summaries


def review_notes(rows):
    used = [r for r in rows if r.included and r.pairs]
    if len(used) < 2:
        return 'At least two included fits are needed for a multi-reference result.'
    notes = []
    if len(used) == 2:
        notes.append('Two fits give a midpoint. Either fit can bias it.')
    if any(s.disagrees for s in summarize(rows)):
        notes.append('References disagree (>5% of median).')
    for grade in ('Unreliable', 'Uncertain'):
        count = sum(r.grade == grade for r in used)
        if count:
            notes.append(f'{count} {grade} included.')
    if any(not r.details.get('filter') for r in used):
        notes.append('Some filters are unverified.')
    if any(r.details.get('peak_pair') for r in used):
        notes.append('Fake triple. Candidate brightness ratio is provisional.')
    return ' '.join(notes)


def _measure(path, image, header, source, components, kind, scale, point, cancel):
    before = file_stamp(path)
    ref, rh, point, origin, band = load_reference(path, header, source, point)
    sampling = psf_sampling(header, rh, target_scale=scale)
    fit = fit_system(image, kind, components, point, psf_image=ref, cancel=cancel,
                     options=dict(automatic=True, psf_scale_ratio=sampling))
    if file_stamp(path) != before:
        raise ValueError('Reference changed during fitting. Run again.')
    meta = fit.metadata
    pairs = {}
    for pair in pixel_pair_measurements(fit):
        value = float(pair['brightness_ratio'])
        if not np.isfinite(value) or value <= 0:
            raise ValueError('No valid brightness ratio.')
        label = f"{pair['component_2']}/{pair['component_1']}"
        pairs[label] = dict(brightness_ratio=value, brightness_ratio_std=float(pair['brightness_ratio_std']),
                            separation_pixel=float(pair['separation_pixel']))
    details = dict(filter=band, psf_x_pixel=point[0], psf_y_pixel=point[1],
                   highpass_fwhm_pixel=fit.highpass_fwhm, psf_radius_pixel=fit.radius,
                   peak_pair=meta.get('peak_pair', ''))
    for key in ('fit_radius_pixel', 'search_radius_pixel', 'psf_scale_ratio', 'sampling_source',
                'successful_trials', 'attempted_trials'):
        details[key] = meta[key]
    notes = [meta['quality_notes'], origin or 'Current reference marker used.']
    if not band:
        notes.append('Filter compatibility unknown.')
    notes.extend(meta.get('trial_errors', ()))
    return ReferenceFit(path, meta['fit_quality'], ' '.join(notes), pairs, details, True)


def measure_folder(folder, image, header, source, components, kind, *, target_scale=None,
                   current_path=None, current_point=None, cancel=None, progress=None):
    """Refit each file from the original markers. Never return a cancelled median."""
    def check():
        if cancel is not None and cancel.is_set():
            raise CancelledError()

    check()
    kind = system_type(kind)
    if kind == 'wide_binary':
        raise ValueError('Wide binaries use aperture photometry.')
    if len(components) != (2 if kind == 'close_binary' else 3):
        raise ValueError('Mark all target components first.')
    stamp = file_stamp(source)
    current = Path(current_path).resolve() if current_path else None
    paths = reference_files(folder, target_path=source)
    if not paths:
        raise ValueError('No reference FITS files in this folder. Choose a different folder.')
    rows = []
    target = Path(source).stat()
    seen = {(target.st_dev, target.st_ino)}
    for index, path in enumerate(paths):
        check()
        if progress:
            progress(index, len(paths), path.name)
        try:
            info = path.stat()
            identity = (info.st_dev, info.st_ino)
            if info.st_ino and identity in seen:
                raise ValueError('Duplicate file or target image.')
            seen.add(identity)
            row = _measure(path, image, header, source, components, kind, target_scale,
                           current_point if current == path else None, cancel)
        except Exception as exc:
            # One malformed FITS or failed optimizer must not stop other fits.
            row = ReferenceFit(path, notes=str(exc))
        check()
        rows.append(row)
    if file_stamp(source) != stamp:
        raise ValueError('Target file changed. Reload the image before measuring again.')
    return rows


def save_report(path, rows, *, system_id, source, kind, components):
    """A median has no single fitted position, residual or formal covariance."""
    if Path(path).suffix.lower() != '.csv':
        raise ValueError('Choose a CSV filename.')
    common = dict(system_id=system_id, source_file=str(source), system_type=kind)
    for i, (x, y) in enumerate(components, 1):
        common.update({f'x{i}': x, f'y{i}': y})
    warnings = review_notes(rows)
    records = []
    for s in summarize(rows):
        records.append(dict(common, row_type='median', pair=s.pair, reference_count=s.count,
                            brightness_ratio=s.median, ratio_min=s.low, ratio_max=s.high,
                            ratio_mad=s.mad, spread_fraction=s.spread,
                            status='review' if warnings else 'ok', message=warnings))
    for row in rows:
        status = 'rejected' if not row.pairs else 'included' if row.included else 'excluded'
        for pair, values in (row.pairs or {'': {}}).items():
            records.append(dict(common, row_type='reference', pair=pair, psf_source_file=str(row.path),
                                status=status, fit_quality=row.grade, message=row.notes, **row.details, **values))
    write_measurement_csv(path, Table(rows=records))
