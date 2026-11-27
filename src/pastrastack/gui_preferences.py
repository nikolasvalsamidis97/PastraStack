"""Local dialog locations; never stores image data or processing settings."""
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
        # Start Save beside the selected data directory, not at the filesystem root.
        self.locations['output'] = str(data_folder.parent)
        self.locations.setdefault('result', str(data_folder.parent))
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
