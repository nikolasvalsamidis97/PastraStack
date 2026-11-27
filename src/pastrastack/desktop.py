"""Entry point shared by the macOS application and its bundled job worker."""

import os
import sys


def worker_command():
    if getattr(sys, 'frozen', False):
        return [sys.executable, '--pastrastack-worker']
    return [sys.executable, '-u', '-m', 'pastrastack.gui_worker']


def main():
    if '--pastrastack-worker' in sys.argv[1:]:
        # A windowed executable may have no Python stream wrappers, even when
        # its parent supplied real pipes. Recreate them from inherited handles.
        for name, fd, mode in [('stdin', 0, 'r'), ('stdout', 1, 'w'), ('stderr', 2, 'w')]:
            if getattr(sys, name) is None:
                setattr(sys, name, os.fdopen(os.dup(fd), mode, encoding='utf-8', buffering=1))
        from .gui_worker import main as run_worker
        run_worker()
    else:
        from .gui import main as open_window
        open_window()


if __name__ == '__main__':
    main()
