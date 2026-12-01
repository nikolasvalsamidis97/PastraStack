"""Run with a graphical desktop: preview, stack, diagnostics, and watched queue.

Uses temporary synthetic data and preferences. Run from an installed/editable
checkout with the plot extra. The ordinary pytest suite remains headless.
"""

from pathlib import Path
import tempfile
import tkinter as tk
from tkinter import messagebox
import traceback

import numpy as np
from astropy.io import fits

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def main():
    with tempfile.TemporaryDirectory(prefix='pastrastack_gui_check_') as temporary:
        folder = Path(temporary).resolve()
        yy, xx = np.indices((80,80))
        cube = np.stack([100+2000*np.exp(-((xx-40-d)**2+(yy-40)**2)/5) for d in np.linspace(-2,2,12)])
        fits.writeto(folder/'science.fits', cube)
        incoming = folder/'incoming'
        incoming.mkdir()
        root = tk.Tk()
        # Patch before constructing the app, so browsing cannot alter user history.
        import pastrastack.gui as gui
        gui.DialogHistory = lambda: DialogHistory(folder/'history.json')
        app = PastraStackApp(root)
        errors, done = [], []
        def fail(exc_type, value, tb):
            errors.append(str(value))
            traceback.print_exception(exc_type, value, tb)
            if app.watching:
                app.stop_watch()
            if app.busy:
                app.cancel()
            root.destroy()
        root.report_callback_exception = fail
        def error(*args, **kwargs):
            raise RuntimeError(str(args))
        messagebox.showerror = error
        app.set_source(str(folder/'science.fits'))
        state = 0
        def step():
            nonlocal state
            if app.busy:
                root.after(100, step)
                return
            if state == 0:
                assert app.preview_info['count'] == 12
                assert Path(app.output.get()).parent == folder
                if not app.browser.tree.exists(str(folder/'science.fits')):
                    root.after(100, step)
                    return
                automatic = app.output.get()
                custom = folder/'custom_output'
                custom.mkdir()
                app.browser.navigate(custom)
                app.browser.save_here.set(True)
                app.browser.toggle_save_here()
                assert Path(app.output.get()).parent == custom
                app.browser.navigate(folder)
                assert Path(app.output.get()).parent == custom  # Navigation does not move a pinned destination.
                app.browser.save_here.set(False)
                app.browser.toggle_save_here()
                assert app.output.get() == automatic
                app.method.set('Mean')
                app.output.set(str(folder/'result'))
                app.start_stack()
                state = 1
            elif state == 1:
                assert app.jobs and len(app.quality_figure.axes) == 4
                assert len(app.comparison_figure.axes) == 2
                app.tabs.select(2)
                app.set_source(str(incoming))
                state = 2
            elif state == 2:
                assert app.browser.save_here.get()  # Explicit output edits persist across input changes.
                app.browser.save_here.set(False)
                app.browser.toggle_save_here()
                assert app.output.get() == app.browser.default_output
                assert 'Empty observing folder' in app.summary.get()
                assert Path(app.output.get()).parent == incoming.parent
                app.output.set(str(folder/'watched_results'))
                app.toggle_watch()
                assert app.watching
                state = 3
            elif state == 3:
                if app.watch_status.get().startswith('0 queued'):
                    # Atomic completion handoff, after baseline inventory finishes.
                    fits.writeto(incoming/'new.tmp', cube)
                    (incoming/'new.tmp').rename(incoming/'new.fits')
                    state = 4
            elif state == 4:
                saved = list((folder/'watched_results').glob('*/data/processing.json'))
                if saved and app.jobs and next(iter(app.jobs)).startswith('new_'):
                    assert len(saved) == 1
                    assert (saved[0].parent/'unaligned.fits').is_file()
                    assert 'new.fits' in app.current_path.get()
                    app.stop_watch()
                    assert not app.watching and not app.watch_queue
                    done.append(True)
                    root.destroy()
                    return
            root.after(100, step)
        root.after(100, step)
        root.after(120000, lambda: error('GUI smoke test timed out'))
        root.mainloop()
        assert done and not errors, errors or 'GUI test did not finish'
    print('GUI preview, stack, diagnostics, empty-folder selection and watched-cube processing: passed')


if __name__ == '__main__':
    main()
