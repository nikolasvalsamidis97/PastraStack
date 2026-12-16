"""Local dialog locations and appearance; never stores image data or processing settings."""
import json
import os
from pathlib import Path
import sys


class DialogHistory:
    def __init__(self, path=None):
        if path is None:
            if sys.platform == 'darwin':
                base = Path.home()/'Library'/'Application Support'
            elif sys.platform == 'win32':
                base = Path(os.environ.get('APPDATA', Path.home()))
            else:
                base = Path(os.environ.get('XDG_CONFIG_HOME', Path.home()/'.config'))
            path = base/'PastraStack'/'gui.json'
        self.path = Path(path)
        try:
            saved = json.loads(self.path.read_text())
            self.locations = {k:v for k,v in saved.items() if isinstance(v, str)} if isinstance(saved, dict) else {}
        except (OSError, ValueError):
            self.locations = {}

    def start(self, purpose):
        candidate = Path(self.locations.get(purpose, self.locations.get('input', str(Path.cwd())))).expanduser()
        while not candidate.is_dir() and candidate != candidate.parent:
            candidate = candidate.parent
        return str(candidate)

    def remember(self, purpose, directory):
        self.locations[purpose] = str(Path(directory).expanduser().resolve())
        self.save()

    def source(self, source):
        first = Path(source[0] if isinstance(source, (list,tuple)) else source).expanduser().resolve()
        data_folder = first if first.is_dir() else first.parent
        self.locations['input'] = str(first.parent)
        # Save inside the selected folder, or alongside a selected FITS file.
        self.locations['output'] = str(data_folder)
        self.locations.setdefault('result', str(data_folder))
        self.locations['calibration'] = str(data_folder.parent)
        self.save()

    def save(self):
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            temporary = self.path.with_suffix('.tmp')
            temporary.write_text(json.dumps(self.locations, indent=2)+'\n')
            temporary.replace(self.path)
        except OSError:
            pass  # Unwritable preferences must not prevent scientific processing.


def observation_directory(image, fallback):
    """Start beside the raw observation, not inside generated result/data folders."""
    if not image:
        return str(fallback)
    directory = Path(image).expanduser().resolve().parent
    metadata = directory/'processing.json'
    if directory.name == 'data':
        try:
            info = json.loads(metadata.read_text())
            source = info.get('source')
            if not isinstance(source, str) or source == '<array>':
                files = info.get('source_manifest', {}).get('files', [])
                source = files[0].get('path') if files else None
            if source:
                source = Path(source).expanduser()
                if source.is_absolute():
                    folder = source if source.is_dir() else source.parent
                    if folder.name.casefold() == 'science':
                        folder = folder.parent
                    if folder.is_dir():
                        return str(folder)
        except (OSError, ValueError, TypeError, AttributeError, IndexError):
            pass
        # Reopened/moved results can retain stale original paths.
        for ancestor in directory.parents:
            if ancestor.name == 'PastraStack_results' or (ancestor/'batch.json').is_file():
                return str(ancestor.parent)
    return str(directory) if directory.is_dir() else str(fallback)
