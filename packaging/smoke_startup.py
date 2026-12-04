"""Exercise the real animated startup, cancellation and import-error paths."""
import json
import threading
import time
from unittest.mock import patch
import tkinter as tk

from pastrastack import startup


def main():
    loaded = startup._load_interface
    main_thread = threading.get_ident()
    complete = []

    def slow_load():
        assert threading.get_ident() != main_thread
        time.sleep(3)
        return loaded()

    def ready(root, app, metrics):
        assert threading.get_ident() == main_thread
        assert root.winfo_viewable()
        assert not any(isinstance(child, tk.Toplevel) for child in root.winfo_children())
        assert metrics['animation_ticks'] >= 3
        assert metrics['splash_seconds'] < metrics['ready_seconds']
        assert app.astrometry is not None and app.binary is not None
        print(json.dumps(metrics), flush=True)
        complete.append(True)
        root.after(100, app.close)

    with patch.object(startup, '_load_interface', slow_load):
        startup.open_window(_on_ready=ready)
    assert complete

    errors = []
    with patch.object(startup, '_load_interface', side_effect=RuntimeError('test import failure')), \
         patch.object(startup.messagebox, 'showerror', side_effect=lambda *a, **k: errors.append(a)):
        startup.open_window()
    assert errors == [('Cannot start PastraStack', 'test import failure')]

    # Closing while the loader is busy must not create a delayed main window.
    waiting, finished = threading.Event(), threading.Event()
    def cancelled_load():
        waiting.wait(5)
        finished.set()
        return loaded()
    original_toplevel = tk.Toplevel
    def cancellable(root):
        splash = original_toplevel(root)
        root.after(300, lambda: root.tk.call(splash.protocol('WM_DELETE_WINDOW')))
        return splash
    with patch.object(startup, '_load_interface', cancelled_load), \
         patch.object(startup.tk, 'Toplevel', cancellable):
        startup.open_window(_on_ready=lambda *a: complete.append(False))
    waiting.set()
    assert finished.wait(5)
    assert complete == [True]
    print('Animated startup, main-thread UI, cancellation and error handling: passed', flush=True)


if __name__ == '__main__':
    main()
