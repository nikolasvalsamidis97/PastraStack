"""Classified measurement jobs and two-table batch exports.

No input code is executed: batch input is a headered CSV of paths, coordinates
and numeric options. Close fake triples use the C3 binary correction.
"""
import csv
from dataclasses import dataclass, replace
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack
from astropy.wcs import WCS

from .binary_psf import (PSFFitError, PSFEvaluationLimitError, fit_binary, measurement_table,
                         reference_stars, write_measurement_tables)
from .wide_pairs import measure_wide

TYPES = {'Close binary': 'close_binary', 'Real triple': 'real_triple',
         'Wide binary': 'wide_binary', 'Fake triple': 'fake_triple'}
ALIASES = {'C3': 'fake_triple', 'Fake triple (unverified)': 'fake_triple',
           'C2': 'close_binary', 'W2': 'wide_binary', 'I2': 'wide_binary',
           'R3': 'real_triple', 'R3AB': 'real_triple', 'R3AC': 'real_triple', 'R3BC': 'real_triple'}
UNSUPPORTED = {'W3', 'I3'}
TRIPLES = ('real_triple', 'fake_triple')
DEFAULTS = dict(psf_radius=20., fit_radius=20., psf_scale_ratio=None, highpass_fwhm=10., search_radius=4., aperture_radius=10., sky_inner=15., sky_outer=25.,
                fit_psf_width=False, automatic=False)
FIELDS = ['system_id', 'source_file', 'system_type', 'pixel_origin', 'x1', 'y1', 'x2', 'y2', 'x3', 'y3',
          'psf_source_file', 'psf_x', 'psf_y', *DEFAULTS, 'calibration_header', 'calibration_references', 'source_stamp', 'psf_stamp']


def psf_filter(path, header):
    """Recover the observing band of a FITS image or an older saved group."""
    from .auto_calibration import _effective_header
    from .scale_calibration import observation_header

    path = Path(path)
    metadata = path.parent / 'processing.json'
    if path.stem.startswith('stack_') and metadata.is_file():
        # Only read the local sidecars. A moved stack can retain the original
        # input filename even when that file is no longer accessible.
        header = observation_header(path, header)
        try:
            with metadata.open(encoding='utf-8') as stream:
                info = json.load(stream)
        except (OSError, ValueError):
            info = {}
        source = info.get('source') if isinstance(info, dict) else None
        if isinstance(source, str) and source and source != '<array>':
            path = Path(source.replace('\\', '/'))
    return str(_effective_header(header, path).get('FILTER') or '').strip()


def check_psf_filters(target, reference):
    """Reject known mismatches. Missing labels cannot establish compatibility."""
    if target and reference and target.casefold() != reference.casefold():
        raise PSFFitError(f'The target uses {target} and this reference uses {reference}. '
                          f'Choose an isolated star observed through {target}.')


def psf_sampling(target_header, reference_header, *, target_scale=None):
    """Angular width of one reference pixel in output pixels, if known."""
    from .single_image import header_pixel_scale

    def scalar(header, key):
        try:
            value = float(header.get(key))
        except (TypeError, ValueError):
            return None
        return (value, value) if np.isfinite(value) and value > 0 else None

    def scales(header):
        return (scalar(header, 'ASTSCALE') or header_pixel_scale(header)
                or scalar(header, 'PIXSCALE'))

    target = scales(target_header) if target_scale is None else np.repeat(target_scale, 2)
    reference = scales(reference_header)
    if target is None or reference is None:
        return None
    ratio = np.array(reference)/target
    if not np.isclose(*ratio, rtol=.01, atol=0):
        raise PSFFitError('Pixel scale ratios differ along x and y. Resample the PSF to square target pixels first.')
    return 1. if np.allclose(ratio, 1., rtol=1e-10, atol=0.) else float(np.sqrt(np.prod(ratio)))


def system_type(value):
    value = TYPES.get(value, value)
    if value in UNSUPPORTED:
        raise PSFFitError('Wide and intermediate fake-triple corrections (W3/I3) are unverified.')
    result = ALIASES.get(value, value)
    if result not in TYPES.values():
        raise PSFFitError(f'Unknown system type: {value}. Choose close_binary, real_triple, fake_triple or wide_binary.')
    return result


def validate_job(job):
    kind = system_type(job['system_type'])
    if not str(job.get('system_id', '')).strip(): raise PSFFitError('Each system needs a unique nonempty ID.')
    count = 3 if kind in TRIPLES else 2
    coords = np.array([[float(job[f'x{i}']), float(job[f'y{i}'])] for i in range(1, count+1)])
    if not np.isfinite(coords).all(): raise PSFFitError('Component positions must be finite.')
    if count == 2 and any(str(job.get(k, '')).strip() for k in ('x3', 'y3')):
        raise PSFFitError('A binary has only A and B. Clear C or choose a triple mode.')
    if kind != 'wide_binary' and not np.isfinite([float(job['psf_x']), float(job['psf_y'])]).all():
        raise PSFFitError('Select a finite PSF reference position.')
    if not job.get('source_file'): raise PSFFitError('A stacked source FITS path is required.')
    return kind, coords


def read_jobs(path):
    path = Path(path).resolve()
    jobs = []
    with path.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        required = {'system_id', 'source_file', 'system_type', 'pixel_origin', 'x1', 'y1', 'x2', 'y2'}
        if not required.issubset(reader.fieldnames or []):
            raise PSFFitError('Batch CSV requires named columns: '+', '.join(sorted(required)))
        unknown = set(reader.fieldnames)-set(FIELDS)
        if unknown: raise PSFFitError('Unknown batch CSV columns: '+', '.join(sorted(unknown)))
        for line, row in enumerate(reader, 2):
            try:
                if None in row: raise ValueError('Too many CSV fields')
                job = {key: (row.get(key) or '').strip() for key in FIELDS}
                origin = float(job['pixel_origin'])
                if origin not in (0, 1): raise ValueError('pixel_origin must explicitly be 0 or 1')
                for key in ('x1', 'y1', 'x2', 'y2', 'x3', 'y3', 'psf_x', 'psf_y'):
                    if job[key] != '': job[key] = float(job[key])-origin
                job['pixel_origin'] = 0
                for key, default in DEFAULTS.items():
                    if key in ('fit_psf_width', 'automatic'):
                        if job[key].lower() not in ('', 'true', 'false', '1', '0'):
                            raise ValueError(f'{key} must be true/false or 1/0')
                        job[key] = job[key].lower() in ('true', '1')
                    else:
                        job[key] = float(job[key]) if job[key] != '' else default
                for key in ('source_file', 'psf_source_file'):
                    if job[key]:
                        file = Path(job[key]).expanduser()
                        job[key] = str((path.parent/file).resolve())
                for key in ('calibration_references', 'source_stamp', 'psf_stamp'):
                    job[key] = json.loads(job[key]) if job[key] else None
                # Recognize fake types on import so the batch can report that row
                # as unsupported rather than preventing unrelated jobs running.
                if TYPES.get(job['system_type'], job['system_type']) not in UNSUPPORTED: validate_job(job)
                jobs.append(job)
            except (ValueError, KeyError, TypeError) as exc:
                raise PSFFitError(f'CSV line {line}: {exc}') from exc
    ids = [job['system_id'] for job in jobs]
    if not jobs or any(not item.strip() for item in ids) or len(ids) != len(set(ids)):
        raise PSFFitError('Provide at least one system with a unique ID per row.')
    return jobs


def save_jobs(path, jobs):
    # Exclusive creation also guards against overwriting an observation file.
    with Path(path).open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        for job in jobs:
            row = {key: job.get(key, '') for key in FIELDS}
            row['pixel_origin'] = 0
            for key in ('calibration_references', 'source_stamp', 'psf_stamp'):
                row[key] = json.dumps(row[key]) if row[key] else ''
            writer.writerow(row)


def file_stamp(path):
    info = Path(path).stat()
    return [info.st_size, info.st_mtime_ns]


def check_job_sources(job):
    """Reject changed inputs before reusing queued positions and calibration."""
    for path_key, stamp_key, label in [('source_file', 'source_stamp', 'Source FITS'),
                                      ('psf_source_file', 'psf_stamp', 'PSF reference FITS')]:
        if (job.get(path_key) and job.get(stamp_key)
                and list(job[stamp_key]) != file_stamp(job[path_key])):
            raise PSFFitError(f'{label} changed since it was queued. Reload and reclassify this system.')


def calibration_for(source, header, *, snapshot=None, references=None):
    """Use only this image's WCS, or an explicitly captured same-image solution."""
    if snapshot:
        calibrated = fits.Header.fromstring(snapshot, sep='\n')
        if (calibrated.get('NAXIS1'), calibrated.get('NAXIS2')) != (header['NAXIS1'], header['NAXIS2']):
            raise PSFFitError('Captured calibration belongs to a different output grid.')
    else: calibrated = header
    errors = dict(scale_std=float(calibrated.get('ASTSERR', 0)), north_std=float(calibrated.get('ASTNERR', 0)),
                  calibration_scale=calibrated.get('ASTSCALE'))
    if calibrated.get('ASTPROV', False):
        errors['provisional'] = True
    if calibrated.get('ASTMODE') == 'SCALE' or errors.get('provisional'):
        errors['scale_only'] = True
    refs = Table(rows=references) if references else None
    if refs is None:
        with fits.open(source, memmap=False) as hdus:
            if errors.get('scale_only') and 'SCALECAL' in hdus:
                refs = Table(hdus['SCALECAL'].data)
            elif 'ASTROMETRY' in hdus:
                matches = Table(hdus['ASTROMETRY'].data)
                points = [dict(x=r['x'], y=r['y'], sigma_px=r['sigma_px']) for r in matches]
                matches['image_index'] = np.arange(len(matches))+1
                refs = reference_stars(points, source=source, matches=matches,
                                       provisional=errors.get('provisional', False))
    return WCS(naxis=2) if errors.get('scale_only') else WCS(calibrated).celestial, refs, errors


def result_references(result, source, psf_source='', refs=None):
    if result.method == 'wide_aperture':
        extra = reference_stars([dict(x=p[0], y=p[1], sigma_px=np.sqrt(result.covariance[3*i+1, 3*i+1]))
                                 for i, p in enumerate(result.positions)], source=source)
        extra['role'] = ['measured_component']*len(extra)
        extra['reference'] = [chr(65+i) for i in range(len(extra))]
    else:
        extra = reference_stars([dict(x=result.psf_position[0], y=result.psf_position[1])], source=psf_source or source)
        extra['role'] = ['empirical_psf']; extra['reference'] = ['PSF']
    return extra if refs is None else vstack([refs, extra])


def fit_system(image, kind, components, psf_xy=None, *, psf_image=None, options=None, progress=None, cancel=None):
    kind = system_type(kind)
    if len(components) != (3 if kind in TRIPLES else 2):
        raise PSFFitError('The selected component count does not match the system classification.')
    settings = {**DEFAULTS, **(options or {})}
    if kind == 'wide_binary':
        return measure_wide(image, components, **{k: settings[k] for k in ('aperture_radius', 'sky_inner', 'sky_outer', 'search_radius')},
                            progress=progress, cancel=cancel)
    def solve(budget):
        return fit_binary(image, components, psf_xy, psf_image=psf_image,
                      automatic=settings['automatic'], radius=settings['psf_radius'], fit_radius=settings['fit_radius'],
                      psf_scale_ratio=settings['psf_scale_ratio'], highpass_fwhm=settings['highpass_fwhm'],
                      search_radius=settings['search_radius'], fit_psf_width=settings['fit_psf_width'],
                      max_nfev=budget, progress=progress, cancel=cancel)
    try:
        fit = solve(250)
    except PSFEvaluationLimitError:
        # Fixed-setting chooser results must remain reproducible in Measure
        # system and batch exports. Retry once, on exactly the same problem.
        # Automatic fitting has its own trial/restart strategy.
        if settings['automatic']:
            raise
        if cancel is not None and cancel.is_set():
            raise PSFFitError('PSF fitting cancelled.') from None
        if progress is not None:
            progress({'stage':'Fit reached its evaluation limit; retrying with a larger budget…'})
        fit = solve(1000)
        fit.metadata['evaluation_limit_retry'] = dict(initial_budget=250,retry_budget=1000)
    return _correct_fake_triple(fit) if kind == 'fake_triple' else fit


def _correct_fake_triple(fit):
    """Reduce three apparent PSF peaks to one tentative binary (all_pairs.py C3)."""
    peaks = fit.positions
    flux = fit.amplitudes
    if not np.isfinite(peaks).all() or not np.isfinite(flux).all() or np.any(flux <= 0):
        raise PSFFitError('Fake triple needs three distinct peaks with positive flux.')
    # The outer peaks span the longest baseline. Accept either click order.
    distances = np.linalg.norm(peaks[:, None] - peaks[None, :], axis=2)
    i, j = np.unravel_index(distances.argmax(), distances.shape)
    if i == j:
        raise PSFFitError('Select three distinct peaks for Fake triple.')
    mid = 3 - i - j
    if flux[i] < flux[j]:
        i, j = j, i
    centre, bright, faint = flux[[mid, i, j]]
    spacing = (distances[mid, i] + distances[mid, j]) / 2
    mismatch = np.linalg.norm(peaks[i] + peaks[j] - 2*peaks[mid])
    if mismatch > .25 * spacing or centre <= bright:
        raise PSFFitError('Fake triple needs a bright central peak and two nearly symmetric '
                          'opposite peaks. Check all three markers and the residuals.')

    # Stable smaller root of faint*r**2 - centre*r + bright = 0.
    # A nonphysical or singular solution cannot yield a measured flux ratio.
    disc = centre**2 - 4*bright*faint
    if disc <= 0 or centre < bright + faint:
        raise PSFFitError('The fitted peak fluxes cannot give a reliable fake-triple ratio. '
                          'Check the reference PSF or try a different stack.')
    root = np.sqrt(disc)
    ratio = 2*bright / (centre + root)
    primary = flux.sum() / (1 + ratio)
    # Propagate all correlations, including the third peak, through the
    # flux-conserving transformation. Parameter blocks are (flux, x, y).
    jac = np.zeros((6, 9))
    dr = np.array([-ratio, 1., ratio**2]) / root
    jac[0, 3*np.array([mid, i, j])] = (1 - primary*dr) / (1 + ratio)
    jac[3, ::3] = 1 - jac[0, ::3]
    for row, index in ((1, mid), (4, i)):
        jac[row:row+2, 3*index+1:3*index+3] = np.eye(2)

    pair = chr(65+mid) + '–' + chr(65+i)
    note = (f'Fake triple · candidate binary from peaks {pair}. '
            'Brightness ratio provisional. Position angle ambiguous by 180°.')
    meta = dict(fit.metadata, fake_triple=True, peak_pair=pair,
                peak_positions=peaks.tolist(), peak_amplitudes=flux.tolist(),
                opposite_separation_pixel=float(distances[mid, j]))
    # Trial ranges for three apparent peaks are not binary uncertainties.
    for key in ('separation_range_pixel', 'flux_ratio_range_fraction', 'min_companion_improvement'):
        meta.pop(key, None)
    if 'trial_details' in meta:
        # Per-trial ratios describe three apparent peaks, not the corrected pair.
        meta['trial_details'] = [{k: v for k, v in t.items() if k != 'pairs'}
                                 for t in meta['trial_details']]
    warnings = list(fit.warnings)
    if 'fit_quality' in meta:
        if meta['fit_quality'] == 'Good':
            meta['fit_quality'] = 'Uncertain'
            warnings = [w for w in warnings if not w.startswith('Good.')]
        else:
            note += ' ' + meta['quality_notes']
    meta['quality_notes'] = note
    return replace(fit, positions=peaks[[mid, i]], amplitudes=np.array([primary, primary*ratio]),
                   covariance=jac @ fit.covariance @ jac.T, metadata=meta, warnings=[note, *warnings])


def measured_tables(job, result, wcs, refs, errors):
    """Snapshot a finished fit with its references, including pixel-only targets."""
    from .gui_worker import observation_folder

    source = job['source_file']
    pairs = measurement_table(result, wcs, source=source, psf_source=job.get('psf_source_file'),
                              system_id=job['system_id'], system_type=job['system_type'],
                              observation_folder=observation_folder(Path(source).parent), **errors)
    if job['system_type'] in ('R3AB', 'R3AC', 'R3BC'):
        selected = job['system_type'][2:]
        pairs = pairs[(pairs['component_1'] == selected[0]) & (pairs['component_2'] == selected[1])]
    refs = refs.copy()
    refs['system_id'] = str(job['system_id'])
    return pairs, refs


@dataclass
class BatchMeasurements:
    references: Table
    measurements: Table
    statuses: list

    def save(self, directory):
        return write_measurement_tables(directory, self.references, self.measurements)


def _identity(job):
    return {key: str(job[key]) for key in ('system_id', 'source_file', 'system_type')}


def _combine(tables, references, statuses):
    if references:
        refs = vstack(references)
    else:
        refs = reference_stars([dict(x=np.nan, y=np.nan)])[:0]
        refs['system_id'] = np.array([], dtype='U1')
    # Keep the measurements visible before long file paths, even when a
    # status-only row precedes the first successful fit.
    pairs = vstack(tables)
    summary = ['system_id', 'separation_pixel', 'separation_std_pixel',
               'brightness_ratio', 'brightness_ratio_std', 'fit_quality', 'status']
    columns = [key for key in summary if key in pairs.colnames]
    columns.extend(key for key in pairs.colnames if key not in summary)
    return BatchMeasurements(refs, pairs[columns], statuses)


def update_queue(jobs, previous=None, *, changed_id=None, measured=None):
    """Keep completed rows on queue edits, replacing all pairs of the edited system."""
    existing = {row['system_id']: row for row in previous.statuses} if previous else {}
    tables, references, statuses = [], [], []
    for job in jobs:
        key = job['system_id']
        if key == changed_id and measured is not None:
            pairs, refs = measured
            status = dict(_identity(job), status=str(pairs['status'][0]), message=str(pairs['message'][0]))
            tables.append(pairs)
            references.append(refs)
        elif key != changed_id and key in existing:
            status = existing[key]
            if status['status'] in ('ok', 'review'):
                tables.append(previous.measurements[previous.measurements['system_id'] == key])
                references.append(previous.references[previous.references['system_id'] == key])
        else:
            status = dict(_identity(job), status='queued', message='Run all systems to measure this job.')
        if status['status'] not in ('ok', 'review'):
            tables.append(Table(rows=[status]))
        statuses.append(status)
    if not any(row['status'] != 'queued' for row in statuses):
        return None
    return _combine(tables, references, statuses)


def run_measurements(jobs, *, cancel=None, progress=None):
    """Sequential, bounded-memory batch. Errors/cancellation get explicit rows."""
    if not jobs or any(not str(j.get('system_id', '')).strip() for j in jobs) or len({j['system_id'] for j in jobs}) != len(jobs):
        raise PSFFitError('Provide at least one system; system IDs must be unique.')
    tables, references, statuses = [], [], []
    for index, job in enumerate(jobs):
        identity = _identity(job)
        status = {**identity, 'status': 'not_run', 'message': ''}
        if cancel is not None and cancel.is_set():
            status['message'] = 'Batch cancelled before this system.'
        else:
            try:
                if progress: progress(dict(index=index, total=len(jobs), **identity, status='running'))
                kind, coords = validate_job(job)
                source = job['source_file']
                check_job_sources(job)
                data, header = fits.getdata(source, header=True, memmap=False)
                wcs, refs, errors = calibration_for(source, header, snapshot=job.get('calibration_header'),
                                                    references=job.get('calibration_references'))
                options = {k: job.get(k, v) for k, v in DEFAULTS.items()}
                psf = None
                psf_source = job.get('psf_source_file', '')
                if kind != 'wide_binary' and psf_source and Path(psf_source).resolve() != Path(source).resolve():
                    psf, psf_header = fits.getdata(psf_source, header=True, memmap=False)
                    check_psf_filters(psf_filter(source, header), psf_filter(psf_source, psf_header))
                    if options['psf_scale_ratio'] is None:
                        target = (fits.Header.fromstring(job['calibration_header'], sep='\n')
                                  if job.get('calibration_header') else header)
                        options['psf_scale_ratio'] = psf_sampling(target, psf_header)
                def report(value):
                    if progress: progress(dict(index=index, total=len(jobs), **identity, status='running', preview=value))
                psf_xy = None if kind == 'wide_binary' else (job['psf_x'], job['psf_y'])
                result = fit_system(data, kind, coords, psf_xy, psf_image=psf,
                                    options=options, cancel=cancel, progress=report)
                if cancel is not None and cancel.is_set(): raise PSFFitError('Measurement cancelled.')
                refs = result_references(result, source, psf_source, refs)
                pairs, refs = measured_tables(job, result, wcs, refs, errors)
                status.update(status=str(pairs['status'][0]), message=str(pairs['message'][0]))
                tables.append(pairs)
                references.append(refs)
            except Exception as exc:
                status.update(status='cancelled' if cancel is not None and cancel.is_set() else 'error', message=str(exc))
        if status['status'] not in ('ok', 'review'): tables.append(Table(rows=[status]))
        statuses.append(status)
        if progress: progress(dict(index=index, total=len(jobs), **status))
    return _combine(tables, references, statuses)
