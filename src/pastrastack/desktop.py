"""Entry point shared by desktop applications and their bundled job worker."""

import os
from pathlib import Path
import sys


def configure_plot_cache():
    """Keep font discovery across launches of our stable, directory-based apps.

    PyInstaller's default Matplotlib hook creates a fresh temporary cache on
    every launch (needed for one-file bundles). Our installed app paths persist.
    Namespace by bundle path/version so moved apps never reuse stale font paths.
    """
    if not getattr(sys, 'frozen', False) or not hasattr(sys, '_MEIPASS'):
        return
    bundle = Path(sys._MEIPASS).resolve()
    if bundle.name.startswith('_MEI'):
        return  # Keep the default for any future one-file/extracting build.
    from hashlib import sha256
    from importlib.metadata import version, PackageNotFoundError
    import tempfile
    try:
        mpl_version = version('matplotlib')
        if sys.platform == 'darwin':
            base = Path.home()/'Library/Caches/PastraStack'
        elif sys.platform == 'win32':
            base = Path(os.environ.get('LOCALAPPDATA', Path.home()))/'PastraStack/Cache'
        else:
            base = Path(os.environ.get('XDG_CACHE_HOME', Path.home()/'.cache'))/'pastrastack'
        key = sha256(f'{bundle}\n{mpl_version}'.encode()).hexdigest()[:20]
        folder = base/'matplotlib'/key
        folder.mkdir(parents=True, exist_ok=True, mode=0o700)
        with tempfile.TemporaryFile(dir=folder):
            pass  # An existing but read-only cache must retain the safe fallback.
        os.environ['MPLCONFIGDIR'] = str(folder)
    except (OSError, PackageNotFoundError):
        pass


def worker_command():
    if getattr(sys, 'frozen', False):
        if sys.platform == 'win32':
            return [str(Path(sys.executable).with_name('PastraStackWorker.exe')), '--pastrastack-worker']
        return [sys.executable, '--pastrastack-worker']
    return [sys.executable, '-u', '-m', 'pastrastack.gui_worker']


def main():
    configure_plot_cache()
    if '--pastrastack-worker' in sys.argv[1:]:
        # A windowed executable may have no Python stream wrappers, even when
        # its parent supplied real pipes. Recreate them from inherited handles.
        for name, fd, mode in [('stdin', 0, 'r'), ('stdout', 1, 'w'), ('stderr', 2, 'w')]:
            if getattr(sys, name) is None:
                setattr(sys, name, os.fdopen(os.dup(fd), mode, encoding='utf-8', buffering=1))
            elif hasattr(getattr(sys, name), 'reconfigure'):
                getattr(sys, name).reconfigure(encoding='utf-8')
        from .gui_worker import main as run_worker
        run_worker()
    else:
        from .startup import open_window
        open_window()


if __name__ == '__main__':
    main()
