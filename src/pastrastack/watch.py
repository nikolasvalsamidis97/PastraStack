"""Conservative polling for newly completed science cubes (no file mutation)."""

import os
from pathlib import Path
import time
import warnings

from astropy.io import fits

EXCLUDED = {'results', 'pastrastack_results', 'pastrastack_masters', 'headers', 'calibration', 'diagnostics'}


def cube_candidates(root, output):
    root, output = Path(root).resolve(), Path(output).resolve()
    for folder, directories, files in os.walk(root, followlinks=False):
        path = Path(folder)
        if path.is_relative_to(output) or (path/'data/processing.json').is_file() or (path/'processing.json').is_file():
            directories[:] = []
            continue
        directories[:] = [name for name in directories if name.lower() not in EXCLUDED and not name.startswith('.')]
        for name in sorted(files):
            file = path/name
            if file.suffix.lower() in {'.fits', '.fit', '.fts', '.ser'} and not name.upper().startswith(('TELHDR_', 'CAMHDR_')):
                try:
                    stat = file.stat()
                    yield file, (stat.st_size, stat.st_mtime_ns)
                except OSError:
                    continue


def complete_science_cube(path):
    """Reject truncated payloads even when Astropy would only issue a warning."""
    from .auto_calibration import _classification
    if Path(path).suffix.lower() == '.ser':
        from .ser import inspect_ser
        info = inspect_ser(path)
        kind, master = _classification(info.header, Path(path))
        return not master and kind not in ('bias', 'flat_bias', 'flat', 'dark')
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        with fits.open(path, memmap=False, lazy_load_hdus=False) as hdus:
            hdus.verify('exception')
            size = Path(path).stat().st_size
            for hdu in hdus:
                info = hdu.fileinfo()
                if size < info['datLoc'] + info['datSpan']:
                    raise ValueError('FITS payload is incomplete')
            kind, master = _classification(hdus[0].header, Path(path))
            shape = hdus[0].shape
            return (not master and kind not in ('bias', 'flat_bias', 'flat', 'dark')
                    and shape is not None and len(shape) == 3 and shape[0] > 0)


class CubeWatcher:
    """Each path is submitted at most once per watching session.

    Existing files form the baseline. A producer should preferably write to a
    temporary name and rename atomically on completion; a quiet interval cannot
    detect an arbitrarily long pause in an in-place acquisition.
    """
    def __init__(self, root, output, *, quiet_seconds=20., clock=time.monotonic):
        self.root, self.output = Path(root), Path(output)
        if not self.root.is_dir():
            raise ValueError('Choose an existing folder to watch.')
        self.quiet_seconds, self.clock = quiet_seconds, clock
        self.handled = {path for path, _ in cube_candidates(root, output)}
        self.pending = {}

    def poll(self):
        if not self.root.is_dir():
            raise OSError('Watched folder is no longer available.')
        now = self.clock()
        ready, messages, visible = [], [], set()
        for path, signature in cube_candidates(self.root, self.output):
            visible.add(path)
            if path in self.handled:
                continue
            previous = self.pending.get(path)
            if previous is None or previous[0] != signature:
                self.pending[path] = (signature, now)
                continue
            if now-previous[1] < self.quiet_seconds:
                continue
            try:
                science = complete_science_cube(path)
                stat = path.stat()
                if signature != (stat.st_size, stat.st_mtime_ns):
                    continue
            except Exception as exc:
                # Retry incomplete files after a change, without flooding the log.
                if len(previous) == 2:
                    messages.append(f'Waiting for a complete exposure file: {path.name} ({exc})')
                    self.pending[path] = (*previous, 'reported')
                continue
            self.handled.add(path)
            self.pending.pop(path, None)
            if science:
                ready.append(str(path))
            else:
                messages.append(f'Skipped {path.name}: not a primary-HDU science cube.')
        self.pending = {path: value for path, value in self.pending.items() if path in visible}
        return ready, messages, len(self.pending)
