"""Read one prepared exposure at a time for the desktop preview."""

from pathlib import Path
import numpy as np

from .inputs import discover_science, exposure_source
from .processing import ProcessingConfig, prepare
from .detection import detect_stars
from .observation import _observation_header


def calibration_context(source, *, science_header=None, science_shape=None, science_source=None):
    """Stay within this observation; never search unrelated parent nights."""
    from .auto_calibration import _discover, _compatible, _effective_header
    files = source if isinstance(source, (list,tuple)) else [source]
    folders = {Path(p).resolve() if Path(p).is_dir() else Path(p).resolve().parent for p in files}
    if len(folders) != 1:
        return {'folder': None, 'count': 0, 'message': 'Files span folders; select a calibration folder explicitly.'}
    folder = folders.pop()
    science_root = next((p for p in (folder, *folder.parents) if p.name.lower() in ('science', 'light', 'lights')), None)
    if science_root is not None:
        folder = science_root.parent
    try:
        records = _discover(folder, None)
    except (OSError, ValueError) as exc:
        return {'folder': str(folder), 'count': 0, 'error': str(exc), 'message': f'Calibration discovery: {exc}'}
    compatible = None
    if science_header is not None:
        header = _effective_header(science_header, Path(science_source))
        compatible = sum(r.kind in ('bias','dark','flat') and _compatible(r, header, science_shape, r.kind)
                         for r in records)
    message = (f'Found {len(records)} calibration file(s) in {folder}. Compatibility is checked during stacking.'
               if records else f'No labelled calibration files found in {folder}. Stacking will continue without calibration.')
    if records and compatible == 0:
        message = 'No compatible calibration files for this observation. Stacking will continue without calibration.'
    return {'folder': str(folder) if records else None, 'count': len(records),
            'compatible_count': compatible, 'message': message}


def preview(job):
    source = job['source']
    jobs = job.get('preview_jobs')
    if not jobs:
        try:
            jobs = (discover_science(source, output=job.get('output'))
                    if isinstance(source, str) and Path(source).is_dir() else {'input': source})
        except ValueError as exc:
            if str(exc) != 'No science exposures found in observing folder':
                raise
            return {'kind': 'empty_preview', 'source_path': source, 'calibration_info': calibration_context(source)}
    name = job.get('preview_selected') or next(iter(jobs))
    selected = jobs[name]
    index = int(job.get('index', 0))
    config = ProcessingConfig(**job.get('processing', {}))
    with exposure_source(selected) as (shape, read, header):
        if not 0 <= index < shape[0]:
            raise ValueError(f'Exposure index must be between 0 and {shape[0]-1}')
        anchor = selected[0] if isinstance(selected, list) else selected
        header, _ = _observation_header(anchor, header)
        data = read([index])
        saturation = config.saturation if config.saturation is not None else header.get('SATURATE')
        if saturation is not None:
            data[data >= saturation] = np.nan
        data = prepare(data, header, config, _copy=False)[0]
    catalog = detect_stars(data)
    from .gui_measure import prepared_header
    measurement_header = prepared_header(header, config).tostring(sep='\n')
    np.save(job['preview_path'], data)
    calibration_info = job.get('calibration_info')
    if not calibration_info or calibration_info.get('science_key') != name:
        calibration_info = calibration_context(source, science_header=header, science_shape=shape[-2:], science_source=anchor)
        calibration_info['science_key'] = name
    return {'kind': 'preview', 'preview_jobs': jobs, 'preview_selected': name,
            'source_path': str(selected[index] if isinstance(selected, list) else selected),
            'calibration_info': calibration_info,
            'measurement_header': measurement_header,
            'index': index, 'count': shape[0], 'path': job['preview_path'],
            'stars': catalog.xy.tolist(), 'shape': list(data.shape)}
