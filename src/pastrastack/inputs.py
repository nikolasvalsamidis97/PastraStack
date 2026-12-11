"""FITS/SER exposure sequences and observing-folder dispatch."""
from contextlib import contextmanager
from pathlib import Path
import hashlib
import json
import re
import numpy as np
from astropy.io import fits
from .calibration import _matching_headers, exposure_seconds


def _encoded_step(header):
    """Smallest encoded intensity step, in physical FITS units.

    Floating-point storage does not establish a detector quantization step.
    Read this before Astropy applies BSCALE and changes the in-memory header.
    """
    if header.get('BITPIX', -64) <= 0:
        return 0.0
    step = abs(float(header.get('BSCALE', 1.0)))
    return step if np.isfinite(step) else 0.0


@contextmanager
def exposure_source(source, hdu=0):
    if isinstance(source, (str, Path)) and Path(source).suffix.lower() == '.ser':
        from .ser import ser_source
        from ._progress import _source_changed
        _source_changed(source)
        with ser_source(source, hdu) as opened:
            yield opened
    elif isinstance(source, (list, tuple)) and source and isinstance(source[0], (str,Path)):
        if any(Path(p).suffix.lower() == '.ser' for p in source):
            raise ValueError('Choose one SER recording or its parent folder to process multiple recordings.')
        files=[Path(p).expanduser().resolve() for p in source]
        if len(set(files)) != len(files):
            raise ValueError('Duplicate exposure files would count data twice')
        header=None; shape=None; quantization_step=0.0
        for path in files:
            with fits.open(path,memmap=False) as hdus:
                current=hdus[hdu].header.copy(); current_shape=hdus[hdu].shape
                quantization_step=max(quantization_step, _encoded_step(current))
                if current_shape is None or len(current_shape)!=2:
                    raise ValueError('A file list must contain individual 2-D FITS exposures')
                if header is None:
                    header,shape=current,current_shape
                else:
                    if shape!=current_shape:
                        raise ValueError('Exposure dimensions must agree')
                    _matching_headers(header,current,'bias')
                    for key in ('OBJECT','FILTER','FILTER1','BAYERPAT'):
                        if str(header.get(key,''))!=str(current.get(key,'')):
                            raise ValueError(f'Exposure sequence {key} mismatch')
                    if any(k in header or k in current for k in ('EXPTIME','EXPOSURE')):
                        if not np.isclose(exposure_seconds(header),exposure_seconds(current)):
                            raise ValueError('Exposure times must agree within a sequence')
        def read(ids):
            arrays=[]
            for i in ids:
                from ._progress import _source_changed
                _source_changed(files[int(i)])
                with fits.open(files[int(i)],memmap=False) as hdus:
                    arrays.append(np.array(hdus[hdu].data,dtype=float))
            return np.stack(arrays)
        read.quantization_step=quantization_step
        yield (len(files),*shape),read,header
    elif isinstance(source,(str,Path)):
        from ._progress import _source_changed
        _source_changed(source)
        with fits.open(source,memmap=False) as hdus:
            image=hdus[hdu]
            if image.shape is None or len(image.shape) not in (2,3):
                raise ValueError('Expected a 2-D exposure or 3-D FITS exposure cube')
            shape=image.shape
            header=image.header.copy()
            def read(ids):
                return np.stack([np.asarray(image.section[:,:] if len(shape)==2 else
                                            image.section[int(i),:,:],dtype=float) for i in ids])
            read.quantization_step=_encoded_step(header)
            yield (1,*shape) if len(shape)==2 else shape,read,header
    else:
        array=np.asarray(source)
        if array.ndim!=3:
            raise ValueError('Expected a cube shaped (exposures,height,width)')
        def read(ids):
            return np.asarray(array[ids],dtype=float)
        read.quantization_step=1.0 if array.dtype.kind in 'iu' else 0.0
        yield array.shape,read,fits.Header()


def image_info(path, hdu=0):
    """Read dimensions/metadata without reading the image payload."""
    if Path(path).suffix.lower() == '.ser':
        from .ser import inspect_ser
        if hdu != 0:
            raise ValueError('SER recordings have no FITS extensions; use hdu=0.')
        info = inspect_ser(path)
        return info.shape, info.header
    with fits.open(path, memmap=False) as hdus:
        return hdus[hdu].shape, hdus[hdu].header.copy()


def discover_science(folder, *, output=None, hdu=0):
    """Plan named science jobs identically for previews and folder stacking."""
    from .auto_calibration import _classification
    root=Path(folder).expanduser().resolve()
    output=Path(output or root/'results').expanduser().resolve()
    science=root/'science' if (root/'science').is_dir() else root
    groups={}
    # All files are planned before any result is written. Separate 3-D cubes
    # remain separate jobs. 2-D files group by directory, target and setup.
    for path in sorted(science.rglob('*')):
        if not path.is_file() or path.suffix.lower() not in ('.fits','.fit','.fts','.ser'):
            continue
        rel=path.relative_to(root)
        if any(p.lower() in ('results','pastrastack_results','pastrastack_masters','headers','calibration','diagnostics') for p in rel.parts):
            continue
        if path.resolve().is_relative_to(output) or path.name.upper().startswith(('TELHDR_','CAMHDR_')):
            continue
        if any((p/'processing.json').exists() or (p/'data/processing.json').exists() for p in path.parents if p.is_relative_to(root)):
            continue
        shape,h=image_info(path,hdu)
        kind,master=_classification(h,path)
        if master or kind in ('bias','flat_bias','flat','dark'):
            continue
        if shape is None or len(shape) not in (2,3):
            continue
        if len(shape)==3:
            key=('cube',str(path))
        else:
            keys=('OBJECT','FILTER','FILTER1','INSTRUME','DETECTOR','SERNO','GAIN','EMGAIN',
                  'PREAMP','HBIN','VBIN','XBINNING','YBINNING','BAYERPAT','SUBRECT',
                  'HSSPEED','VSSPEED','READMODE','CCD-TEMP','CCDTEMP','TEMP')
            exposure=exposure_seconds(h) if 'EXPTIME' in h or 'EXPOSURE' in h else None
            # Temperature is checked on calibration; ordinary within-night
            # thermal drift must not split each exposure into a separate group.
            keys=keys[:-3]
            key=('frames',str(path.parent),shape,exposure,tuple(str(h.get(k,'')) for k in keys))
        groups.setdefault(key,[]).append(path)
    if not groups:
        raise ValueError('No science exposures found in observing folder')
    jobs={}
    for key,files in groups.items():
        digest=hashlib.sha256(repr(key).encode()).hexdigest()[:8]
        _,header=image_info(files[0],hdu)
        name=header.get('OBJECT',files[0].stem if key[0]=='cube' else files[0].parent.name)
        name=re.sub(r'[^A-Za-z0-9_-]+','_',str(name)).strip('_') or 'science'
        name=f'{name}_{digest}'
        jobs[name]=str(files[0]) if key[0]=='cube' else list(map(str, files))
    return jobs


def _new_result_folder(output, name):
    """Reserve a fresh child folder without replacing previous or partial results."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    name = re.sub(r'[^A-Za-z0-9_-]+', '_', str(name)).strip('_') or 'observation'
    number = 1
    while True:
        candidate = output / (name if number == 1 else f'{name}_{number:03d}')
        try:
            candidate.mkdir()
            return candidate
        except FileExistsError:
            number += 1


def _index_result_collection(output):
    """Refresh the index from saved children, including results from earlier runs."""
    import tempfile
    output = Path(output)
    jobs = {p.name: str(p.resolve()) for p in sorted(output.iterdir())
            if p.is_dir() and (p/'data/processing.json').is_file()}
    with tempfile.NamedTemporaryFile(mode='w', dir=output, prefix='.batch-', suffix='.tmp',
                                     delete=False) as handle:
        temporary = Path(handle.name)
        json.dump(jobs, handle, indent=2)
        handle.write('\n')
    try:
        temporary.replace(output/'batch.json')
    finally:
        temporary.unlink(missing_ok=True)


def stack_folder(folder, options, *, _job_overrides=None, _append=False, _selected_observations=None):
    from .auto_calibration import _discover, _OptionalCalibrationFolder
    from .pipeline import stack
    from ._progress import _progress_reporter
    root=Path(folder).expanduser().resolve()
    options=dict(options)
    output=Path(options.pop('output_dir') or root/'results').expanduser().resolve()
    if output.exists() and (not output.is_dir() or (not _append and any(output.iterdir()))):
        raise FileExistsError(f'Batch output is not empty: {output}')
    jobs=discover_science(root, output=output, hdu=options.get('hdu',0))
    if _selected_observations is not None:
        selected = set(_selected_observations)
        if not selected:
            raise ValueError('Select at least one observation to align and stack.')
        missing = selected.difference(jobs)
        if missing:
            raise ValueError('Selected observations are no longer available. Reload the input folder: '
                             + ', '.join(sorted(missing)))
        jobs = {name: source for name, source in jobs.items() if name in selected}
    calibrations=_discover(root, None)
    report=_progress_reporter(options.get('verbose',True))
    results={}
    for index,(name,source) in enumerate(jobs.items()):
        report('batch', index, len(jobs))
        job=dict(options)
        job.update((_job_overrides or {}).get(name, {}))
        if job.get('calibration') is None and calibrations:
            job['calibration']=_OptionalCalibrationFolder(root)
        destination = _new_result_folder(output, name) if _append else output/name
        results[destination.name]=stack(source,output_dir=destination,**job)
        output.mkdir(parents=True,exist_ok=True)
        _index_result_collection(output)
    return results
