"""Check the compact workspace, panel switching and per-image state in real Tk."""
from pathlib import Path
from tempfile import TemporaryDirectory
import tkinter as tk
from unittest.mock import patch

import numpy as np
from astropy.io import fits

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def main():
    with TemporaryDirectory(prefix='pastrastack-laptop-') as name:
        folder = Path(name).resolve()
        source = folder/'target.fits'
        y, x = np.indices((81, 81))
        fits.writeto(source, 40 + 2000*np.exp(-((x-40)**2+(y-38)**2)/8))
        root = tk.Tk()
        errors = []
        root.report_callback_exception = lambda t, e, tb: errors.append(str(e))
        with patch('pastrastack.gui.DialogHistory', lambda: DialogHistory(folder/'preferences.json')):
            app = PastraStackApp(root)
        try:
            a, b = app.astrometry, app.binary

            def switch(index):
                app.shell.buttons[index][0].invoke()
                root.update()
                workspace = (app, a, b)[index]
                assert workspace.layout.actions.winfo_ismapped()
                assert workspace.layout.settings.winfo_ismapped()
                assert workspace.layout.plot.winfo_width() > 350

            root.geometry('1024x635')
            root.update()
            assert app.layout.current == 'files'
            app.expand_button.invoke()
            root.update()
            assert not app.shell.header.winfo_ismapped()
            assert app.layout.settings.winfo_ismapped()
            switch(1)
            assert not app.layout.focused
            with patch('tkinter.filedialog.askopenfilename', return_value=str(source)):
                a.files_button.invoke()
            root.update()
            assert a.data is not None
            a.brightness.set(.15)
            a.show_axes.set(False)
            a.sync_axes()
            ax = a.figure.axes[0]
            ax.set_xlim(20, 60)
            a.expand_button.invoke()
            root.update()
            assert a.layout.focused == 'astro' and not ax.axison
            switch(2)
            with patch('tkinter.filedialog.askopenfilename', return_value=str(source)):
                b.open_image()
            root.update()
            assert b.data is not None
            b.result_selector.current(3)
            b.result_selector.event_generate('<<ComboboxSelected>>')
            root.update()
            assert b.plot_tabs.index('current') == 3
            width = b.results_pane.winfo_width()
            b.expand_result.invoke()
            root.update()
            assert not b.selection_pane.winfo_ismapped()
            assert b.results_pane.winfo_width() > 1.5*width
            assert b.layout.settings.winfo_ismapped()
            root.focus_force()
            root.update()
            root.event_generate('<Escape>')
            root.update()
            assert b.selection_pane.winfo_ismapped() and app.shell.header.winfo_ismapped()
            b.expand_target.invoke()
            root.update()
            assert not b.results_pane.winfo_ismapped()
            switch(1)
            assert not ax.axison and a.brightness.get() == .15
            np.testing.assert_allclose(ax.get_xlim(), (20, 60))
            switch(2)
            assert b.results_pane.winfo_ismapped() and b.result_selector.current() == 3
            switch(0)
            assert app.layout.current == 'files'
            app.files_button.invoke()
            root.update()
            assert app.layout.current is None and not errors, errors
        finally:
            app.close()
    print('Laptop workspaces, direct opens, view state and maximize/restore: passed')


if __name__ == '__main__':
    main()
