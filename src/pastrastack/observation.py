"""Read exactly associated external headers without modifying the raw FITS file."""

import hashlib
from pathlib import Path

from astropy.io import fits


def _digest(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _observation_roots(source):
    if not isinstance(source, (str, Path)):
        return []
    parent = Path(source).expanduser().resolve().parent
    return [parent, parent.parent] if parent.name.lower() == 'science' else [parent]


def _observation_header(source, embedded):
    """Embedded values win; only absent non-structural cards are supplemented.

    Exact TELHDR_<science filename> and CAMHDR_<science filename> FITS files are
    searched beside the cube and in nearby headers/ or AstraLux_header/ folders.
    Missing/ambiguous metadata can disable automatic PSF generation; it must not
    quietly override camera configuration or select an unrelated observation.
    """
    merged = embedded.copy()
    info = {'files': [], 'issues': []}
    roots = _observation_roots(source)
    if not roots:
        return merged, info
    directories = {folder for root in roots for folder in
                   (root, root/'headers', root/'AstraLux_header')}
    name = Path(source).name
    for prefix in ('TELHDR_', 'CAMHDR_'):
        paths = sorted({(folder/(prefix+name)).resolve() for folder in directories
                        if (folder/(prefix+name)).is_file()})
        if not paths:
            continue
        try:
            hashes = {_digest(path) for path in paths}
        except OSError as exc:
            info['issues'].append(f'Cannot read companion: {exc}')
            continue
        if len(hashes) != 1:
            info['issues'].append(f'Ambiguous {prefix}{name} companions: multiple different files')
            continue
        path = paths[0]
        try:
            with fits.open(path, memmap=False) as hdus:
                external = hdus[0].header.copy()
        except (OSError, ValueError) as exc:
            info['issues'].append(f'Cannot read companion {path.name}: {exc}')
            continue
        added = []
        for card in external.cards:
            key = card.keyword
            if (key in ('', 'COMMENT', 'HISTORY', 'SIMPLE', 'XTENSION', 'BITPIX',
                        'EXTEND', 'PCOUNT', 'GCOUNT', 'BSCALE', 'BZERO', 'BLANK',
                        'CHECKSUM', 'DATASUM', 'END') or key.startswith('NAXIS')):
                continue
            if key not in merged:
                merged.append(card)
                added.append(key)
            elif str(merged[key]).strip().casefold() != str(card.value).strip().casefold():
                if (key in ('DIAM_M', 'OBSCFRAC', 'PIXSCALE', 'WAVE_NM', 'FILTER', 'FILTER1')
                        or key.startswith(('CTYPE', 'CUNIT', 'CDELT', 'CD1_', 'CD2_', 'PC1_', 'PC2_'))):
                    info['issues'].append(f'Conflicting {key} in {path.name}; existing value retained')
        info['files'].append({'path': str(path), 'sha256': next(iter(hashes)), 'added_keys': added})
    return merged, info
