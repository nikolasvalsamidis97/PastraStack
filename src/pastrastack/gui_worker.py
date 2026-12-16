"""Isolated jobs for the desktop prototype; stdin/stdout use a small JSON protocol."""

from functools import lru_cache
import re
import json
from pathlib import Path
import sys
import traceback
from dataclasses import replace

RESULT_PREFIX = 'PASTRA_GUI_RESULT '
ERROR_PREFIX = 'PASTRA_GUI_ERROR '
PROGRESS_PREFIX = 'PASTRA_GUI_PROGRESS '
SOURCE_PREFIX = 'PASTRA_GUI_SOURCE '


class JobProgress:
    """Monotonic completion of equally weighted steps, not a time estimate."""
    phases = {'preparation': 0, 'reference': 1, 'quality_reference': 1, 'alignment': 2, 'quality': 2, 'resampling': 3, 'saving': 4}
    labels = ['Prepare and calibrate', 'Choose reference', 'Align and rank',
              'Prepare storage', 'Save requested groups']

    def __init__(self, stacking):
        self.stacking = stacking
        self.jobs, self.job, self.phase, self.fraction = 1, 0, 0, 0.
        self.value = 0.
        self.displaying = not stacking
        self.current_source = None
        self.display_index, self.display_total = 0, 1

    def source(self, path):
        if path != self.current_source:
            self.current_source = path
            print(SOURCE_PREFIX + json.dumps({'path': path}), flush=True)

    def emit(self, label, units, **detail):
        total = self.jobs*5+1 if self.stacking else 1
        self.value = max(self.value, min(float(units), total))
        print(PROGRESS_PREFIX + json.dumps({'completed': int(self.value), 'total': total,
              'percent': 100*self.value/total, 'label': label, **detail}), flush=True)

    def __call__(self, stage, done, total):
        from ._progress import _detail, _progress_label
        detail = _detail.get()
        fraction = min(1., done/max(total, 1))
        if stage == 'batch':
            self.job, self.jobs = done, total
            self.phase, self.fraction = 0, 0.
            self.emit(f'Observation {done+1}/{total}: prepare', done*5)
            return
        if detail.get('group'):
            if stage == 'Loading saved group' or (stage.startswith('Stacking') and done == total):
                fraction = 1.
            elif stage == 'Writing group FITS':
                fraction = .98
            elif detail.get('passes'):
                fraction = .95*(detail['row_start'] + .7*(detail['row_stop']-detail['row_start'])*fraction)/detail['rows']
            else:
                fraction *= .95
            if detail.get('auto_stage') == 'preview':
                fraction *= .25
            elif detail.get('auto_stage') == 'combine':
                fraction = .25 + .75*fraction
            group_index = detail.get('group_index', self.display_index+1)
            group_count = detail.get('group_count', self.display_total)
            units = (group_index-1+fraction)/max(group_count, 1)
            if self.displaying:
                units = .95*units + (self.jobs*5 if self.stacking else 0)
            else:
                self.phase = 4
                units += self.job*5+4
            label = _progress_label(stage, done, total)
        elif self.displaying:
            return
        else:
            if stage in self.phases:
                self.phase = self.phases[stage]
                self.fraction = fraction
            elif stage in ('Cache aligned exposures', 'Build requested 100% comparison'):
                self.phase, self.fraction = 3, fraction
            label = self.labels[self.phase]
            if stage == 'quality_reference':
                label = 'Choose optional quality reference (no alignment)'
            elif stage == 'quality':
                label = 'Measure quality (no alignment)'
            if stage not in self.phases:
                label = _progress_label(stage, done, total)
            else:
                label += f' · {done:,}/{total:,}'
            units = self.job*5+self.phase+self.fraction
        observation = f'Observation {self.job+1}/{self.jobs} · ' if self.stacking else ''
        self.emit(observation+label, units, stage=stage, done=done, count=total,
                  step_percent=100*fraction, **detail)

    def display(self, done, total):
        self.displaying = True
        self.display_index, self.display_total = done, total
        label = 'Requested images ready' if done == total else f'Open requested images · {done}/{total} ready'
        self.emit(label, (self.jobs*5 if self.stacking else 0)+done/max(total,1))


def selected_options(options, selection):
    """Apply a preview's reference and anchors to just its own observation."""
    config = options['config']
    points = selection.get('anchors', [])
    if points and config.model != 'none':
        core = replace(config.core, reference_xy=tuple(points[0]))
        if len(points) >= 2:
            config = replace(config, model='rigid', core=core, reference_anchors=tuple(map(tuple, points)), min_matches=len(points))
        else:
            config = replace(config, model='core', core=core, reference_anchors=None)
    return {'config': config, 'reference_index': selection['reference_index']}


def saved_stack_label(path, fallback):
    """Distinguish earlier Auto files retained alongside a per-frame selection."""
    if path.stem == 'stack_auto' and path.with_name('stack_auto_v2.fits').is_file():
        return 'Auto (5% steps)'
    return 'Auto' if path.stem.startswith('stack_auto') else fallback


@lru_cache(maxsize=256)
def _source_folder(metadata, signature):
    """Read each job once across tabs and groups, even if its raw files moved."""
    info = json.loads(metadata.read_text(encoding='utf-8'))
    if not isinstance(info, dict):
        return None
    source = info.get('source')
    if not source or source == '<array>':
        manifest = info.get('source_manifest')
        if not isinstance(manifest, dict) or manifest.get('kind') == 'array':
            return None
        files = manifest.get('files')
        if not isinstance(files, list) or not files or not isinstance(files[0], dict):
            return None
        source = files[0].get('path')
    if isinstance(source, str) and source:
        parent = Path(source.replace('\\', '/')).parent
        if parent.name.casefold() == 'science' and parent.parent.name:
            parent = parent.parent
        return parent.name or None


def observation_folder(directory):
    """Return the input folder for a stack, falling back to its saved location."""
    directory = Path(directory)
    if directory.name == 'data':
        metadata = directory/'processing.json'
        try:
            stat = metadata.stat()
            # Rapid writes can share a timestamp on Windows. Include length and
            # file identity so rewritten/replaced sidecars invalidate the label.
            signature = (stat.st_mtime_ns, stat.st_ctime_ns, stat.st_size,
                         stat.st_dev, stat.st_ino)
            name = _source_folder(metadata, signature)
            if name:
                return name
        except (OSError, ValueError):
            pass
        collection = directory.parent.parent
        if collection.name == 'PastraStack_results' or (collection/'batch.json').is_file():
            return collection.parent.name or collection.name
        if metadata.is_file():
            return collection.name or directory.parent.name
    return directory.name


def stack_display_label(path, title=None):
    """Show the observation before the object so narrow selectors retain context."""
    path = Path(path)
    folder = observation_folder(path.parent)
    if path.parent.name == 'data' and path.stem.startswith('stack_'):
        # Drop the generated digest but keep repeat-run suffixes such as _002.
        name = re.sub(r'_[0-9a-f]{8}(?=(_[0-9]{3,})?$)', '', path.parent.parent.name)
        if title is None:
            fallback = path.stem.removeprefix('stack_').replace('_', '–')+'%'
            title = saved_stack_label(path, fallback)
        return f'{folder} / {name} · {title}'
    return f'{folder} / {path.name}' + (f' · {title}' if title else '')


def parse_groups(text):
    """Validate percentage selections before any potentially expensive work."""
    groups = [part.strip() for part in text.split(',') if part.strip()]
    if not groups or len(groups) > 9:
        raise ValueError('Enter between one and nine groups, separated by commas.')
    for group in groups:
        if group.lower() in ('auto', 'lucky', 'lucky_image', 'luckyimage'):
            continue
        try:
            parts = group.split('-')
            if len(parts) == 1:
                low, high = 0, float(parts[0])
            elif len(parts) == 2:
                low, high = map(float, parts)
            else:
                raise ValueError
            if not 0 <= low < high <= 100:
                raise ValueError
        except ValueError:
            raise ValueError(f'Invalid group {group!r}. Use 5, auto, 100 or a range such as 10-20.') from None
    return groups


def load_jobs(path):
    folder = Path(path).expanduser().resolve()
    if (folder / 'data' / 'processing.json').is_file():
        return {folder.name: str(folder)}
    if (folder / 'batch.json').is_file():
        jobs = json.loads((folder / 'batch.json').read_text())
        if not isinstance(jobs, dict) or not jobs:
            raise ValueError('The batch index contains no results.')
        # Batch names also allow reopening after moving the whole output folder.
        resolved = {}
        for name, saved in jobs.items():
            if Path(name).name != name:
                raise ValueError('Invalid job name in batch index.')
            nearby = folder / name
            resolved[name] = str(nearby if (nearby / 'data' / 'processing.json').exists() else Path(saved))
        return resolved
    if folder.name == 'data' and (folder / 'processing.json').is_file():
        return load_jobs(folder.parent)
    raise ValueError('Choose a saved result folder containing data/processing.json, or a batch output folder.')


def run_job(job, progress=None):
    from . import AlignmentConfig, CoreConfig, ProcessingConfig, StackResult, stack
    if job['action'] == 'measurement_batch':
        from .measurement_batch import run_measurements, read_jobs
        jobs = read_jobs(job['batch_csv']) if job.get('batch_csv') else job['jobs']
        result = run_measurements(jobs)
        saved = str(result.save(job['output_dir'])) if job.get('output_dir') else None
        return {'kind': 'measurement_batch', 'statuses': result.statuses,
                'measurement_rows': len(result.measurements), 'reference_rows': len(result.references), 'saved': saved}
    if job['action'] == 'binary_psf':
        from astropy.io import fits
        from .binary_psf import fit_binary
        image, header = fits.getdata(job['path'], header=True)
        options = dict(job.get('options', {}))
        psf_image = None
        if job.get('psf_path'):
            from .measurement_batch import check_psf_filters, psf_filter, psf_sampling
            psf_image, psf_header = fits.getdata(job['psf_path'], header=True)
            check_psf_filters(psf_filter(job['path'], header), psf_filter(job['psf_path'], psf_header))
            if options.get('psf_scale_ratio') is None:
                options['psf_scale_ratio'] = psf_sampling(header, psf_header)
        result = fit_binary(image, job['components'], job['psf_xy'], psf_image=psf_image,
                            **options)
        return {'kind': 'binary_psf', 'positions': result.positions.tolist(),
                'amplitudes': result.amplitudes.tolist(), 'rms': result.rms,
                'evaluations': result.evaluations, 'warnings': result.warnings,
                'fit_quality': result.metadata.get('fit_quality')}
    if job['action'] == 'astrometry':
        from astropy.io import fits
        from astropy.table import Table
        from .gaia import resolve_field, query_gaia
        from .astrometry import solve_astrometry, save_solution, header_orientation_hint
        header = fits.getheader(job['source'])
        if header.get('NAXIS') != 2:
            raise ValueError('Astrometric calibration requires a two-dimensional stacked image.')
        source_header = fits.Header()
        for name in ('source_header.txt', 'observation_header.txt'):
            companion = Path(job['source']).parent/name
            if companion.is_file():
                try:
                    source_header.update(fits.Header.fromtextfile(companion))
                except (OSError, ValueError):
                    pass
        orientation = job.get('orientation_hint')
        if orientation is None:
            orientation = header_orientation_hint(header, source_header)
        center = resolve_field(job['field'])
        catalogue = (Table.read(job['catalogue_path'], format='ascii.ecsv') if job.get('catalogue_path') else
                     query_gaia(center, job.get('radius_arcmin', 30), job.get('magnitude', 18)))
        result = solve_astrometry(job['points'], catalogue, center, job['date'],
                                  (header['NAXIS2'], header['NAXIS1']),
                                  sigma_px=job.get('sigma_px'), scale_hint=job.get('scale_hint'),
                                  orientation_hint=orientation)
        saved = save_solution(job['source'], result, job['save_to']) if job.get('save_to') else None
        return {'kind': 'astrometry', 'scale_arcsec': result.scale_arcsec, 'scale_std': result.scale_std,
                'north_deg': result.north_deg, 'north_std': result.north_std,
                'matched': len(result.matches), 'rms_arcsec': result.rms_arcsec,
                'warnings': result.warnings, 'path': str(saved) if saved else None,
                'wcs_header': result.wcs.to_header().tostring()}
    if job['action'] == 'preview':
        from .gui_preview import preview
        return preview(job)
    groups = parse_groups(job.get('groups', '5, 30, 100'))
    if job['action'] == 'stack':
        options = dict(job['options'])
        options['groups'] = groups
        if job.get('discover_calibration') and job.get('automatic_calibration'):
            from .gui_preview import calibration_context
            context = calibration_context(job['source'])
            if context.get('error'):
                raise ValueError(context['error'])
            options['calibration'] = context.get('folder')
        core = CoreConfig(**options.pop('core'))
        options['config'] = AlignmentConfig(model=options.pop('alignment'), core=core)
        options['processing'] = ProcessingConfig(**options['processing'])
        if isinstance(options['method'], list):
            options['method'] = tuple(options['method'])
        if job.get('automatic_calibration') and options.get('calibration'):
            from .auto_calibration import _OptionalCalibrationFolder
            options['calibration'] = _OptionalCalibrationFolder(options['calibration'])
        selections = job.get('selections', {})
        if isinstance(job['source'], str) and Path(job['source']).is_dir():
            from .inputs import stack_folder
            overrides = {name: selected_options(options, value) for name, value in selections.items()}
            result = stack_folder(job['source'], options, _job_overrides=overrides,
                                  _append=job.get('automatic_output', False),
                                  _selected_observations=job.get('selected_observations'))
        else:
            if job.get('selected_observations') is not None and set(job['selected_observations']) != {'input'}:
                raise ValueError('Select the input observation to align and stack.')
            if 'input' in selections:
                options.update(selected_options(options, selections['input']))
            collection = None
            if job.get('automatic_output'):
                from .inputs import _new_result_folder
                collection = Path(options['output_dir'])
                source = job['source']
                name = Path(source[0]).parent.name if isinstance(source, list) else Path(source).stem
                options['output_dir'] = _new_result_folder(collection, name)
            result = stack(job['source'], **options)
            if collection is not None:
                from .inputs import _index_result_collection
                _index_result_collection(collection)
        jobs = ({name: str(value.output_dir) for name, value in result.items()}
                if isinstance(result, dict) else {result.output_dir.name: str(result.output_dir)})
        for value in (result.values() if isinstance(result, dict) else [result]):
            value.close()
    elif job['action'] == 'open':
        jobs = load_jobs(job['path'])
    else:
        raise ValueError('Unknown desktop job action.')
    name = job.get('selected') or next(iter(jobs))
    if name not in jobs:
        raise ValueError('Selected observation is not in this batch.')
    result = StackResult.open(jobs[name])
    create_groups = job['action'] == 'stack' or job.get('create_groups', False)
    missing_groups = []
    if not create_groups:
        available = set(result.saved_groups)
        has_auto = result.saved_auto is not None
        # Include an existing Auto image when opening with the default view.
        # Switching observations must preserve the user's current selection.
        if has_auto and not job.get('keep_batch') and groups == ['5', '30', '100']:
            groups.insert(2, 'auto')
        def limits(group):
            if group.lower().startswith('lucky'): return (0., 5.)
            parts = group.split('-')
            return (0., float(parts[0])) if len(parts) == 1 else tuple(map(float, parts))
        def saved(group):
            return has_auto if group.lower() == 'auto' else limits(group) in available
        missing_groups = [group for group in groups if not saved(group)]
        groups = [group for group in groups if saved(group)]
        if not groups:
            groups = (['auto'] if has_auto else []) + [
                f'{lo:.17g}-{hi:.17g}' for lo, hi in sorted(available)[:9-int(has_auto)]]
        if not groups:
            result.close()
            raise ValueError('This result contains no completed saved images. Finish the stack or request a new percentage with the Python API.')
    images = []
    if progress:
        progress.display(0, len(groups))
    from ._progress import _progress_scope
    for index, group in enumerate(groups):
        with _progress_scope(group_index=index+1, group_count=len(groups)):
            if group.lower() == 'auto':
                selected = result.update_auto() if create_groups else result._auto_group(create=False)
            elif create_groups:
                selected = result.lucky_image if group.lower().startswith('lucky') else result.group[group]
            else:
                selected = result._group(*limits(group), create=False)
        lo, hi = selected.percentage_range
        title = f'Top {hi:g}%' if lo == 0 else f'{lo:g}–{hi:g}%'
        if lo == 0 and hi == 5:
            title = 'Lucky image · top 5%'
        if result._metadata['config']['model'] == 'none':
            import numpy as np
            measured = dict(zip(map(int, result.diagnostics['frame_index']),
                                np.isfinite(np.ma.filled(result.diagnostics['quality'], np.nan))))
            unranked = sum(not measured[int(i)] for i in selected.frame_indices)
            if lo == 0 and hi == 100:
                title = 'All usable exposures · no alignment'
            elif unranked:
                title = f'Selection {lo:g}–{hi:g}% · includes {unranked} unranked'
        info = {'path': str(selected.path), 'title': title, 'frames': len(selected.frame_indices)}
        if selected.auto_selection:
            info['title'] = f'Auto · top {hi:.4g}%'
            info['auto_summary'] = selected.auto_selection.summary
            if selected.auto_selection.version == 1:
                info['title'] += ' (5% steps)'
                info['auto_summary'] += ' Use Show / create groups with auto to check each frame.'
        images.append(info)
        if progress and index+1 < len(groups):
            progress.display(index+1, len(groups))
    metadata = result._metadata
    # Legacy outputs can show explicit coordinates, but do not invent an automatic anchor.
    reference_xy = metadata.get('reference_xy') or metadata.get('config', {}).get('core', {}).get('reference_xy')
    anchors = ([] if metadata['config']['model'] == 'none' else
               metadata.get('reference_anchors') or ([reference_xy] if reference_xy else []))
    from .diagnostics import quality_summary, comparison_summary
    quality = quality_summary(result, ','.join(groups))
    comparison = comparison_summary(result, quality)
    if progress:
        progress.display(len(groups), len(groups))
    payload = {'jobs': jobs, 'selected': name, 'images': images,
            'reference_xy': reference_xy, 'anchors': anchors, 'reference_index': result.reference_index,
            'accepted': len(result.ranked_indices), 'total': len(result.diagnostics),
            'quality': result.quality_method, 'method': result.method,
            'alignment': metadata['config']['model'],
            'storage': result.storage,
            'groups': groups, 'missing_groups': missing_groups,
            'clip_sigma': result.processing.get('clip_sigma'),
            'bad_pixels': result.processing.get('masked_pixels', 0),
            'diagnostics': quality, 'comparison': comparison}
    result.close()
    return payload


def main():
    from ._progress import _listener
    token = None
    try:
        job = json.load(sys.stdin)
        progress = JobProgress(job['action'] == 'stack')
        if job['action'] != 'preview':
            token = _listener.set(progress)
        result = run_job(job, progress)
        print(RESULT_PREFIX + json.dumps(result), flush=True)
    except Exception as exc:
        traceback.print_exc()
        print(ERROR_PREFIX + str(exc), flush=True)
        raise SystemExit(1)
    finally:
        if token is not None:
            _listener.reset(token)


if __name__ == '__main__':
    main()
