"""Exercise the stacking PSF tabs without reading user data or preferences."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import tkinter as tk

import numpy as np
from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--preview', action='store_true')
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        root = tk.Tk()
        with patch('pastrastack.gui.DialogHistory', lambda: DialogHistory(Path(folder)/'preferences.json')):
            app = PastraStackApp(root)
        errors = []
        root.report_callback_exception = lambda t, e, tb: errors.append(str(e))
        try:
            root.update()
            for key, page in app.psf_views.pages.items():
                app.tabs.select(page); root.update()
                assert app.psf_views.figures[key].axes
            y, x = np.indices((81, 81))
            data = 30+1000*np.exp(-((x-40)**2+(y-40)**2)/14)
            data += 300*np.exp(-((x-49)**2+(y-34)**2)/10)
            data[1, 1] = np.nan
            original = data.copy()
            app.figure.clear()
            ax = app.figure.subplots()
            ax.set(title='Synthetic binary · Top 5%', xlabel='Reference x (pixels)', ylabel='Reference y (pixels)')
            app.arrays = [np.ma.masked_invalid(data)]
            app.artists = [ax.imshow(data, origin='lower', extent=(19.75,60.25,79.75,120.25))]
            app.reset_display()
            app.psf_views.reset((40, 100))
            app.theme_plots()
            for key, page in app.psf_views.pages.items():
                app.tabs.select(page); root.update()
                view = app.psf_views.figures[key]
                assert view.axes[0].name == ('3d' if key == '3d' else 'rectilinear')
                with patch.object(app.psf_views.toolbars[key], 'save_figure') as save:
                    app.save_plot()
                    save.assert_called_once()
            app.tabs.select(app.image_tab); root.update()
            event = SimpleNamespace(button=1, inaxes=ax, xdata=44.5, ydata=97.)
            app.pick_anchors.set(True)
            app.psf_views.pick(event)
            assert app.psf_views.centre == (40, 100)
            app.pick_anchors.set(False)
            app.psf_views.pick(event)
            assert app.psf_views.centre == (44.5, 97.)
            for key, page in app.psf_views.pages.items():
                app.tabs.select(page); root.update()
                app.theme_switch.invoke(); root.update()
                app.theme_switch.invoke(); root.update()
            np.testing.assert_array_equal(data, original)
            app.psf_views.radius.set('bad')
            app.psf_views.refresh()
            assert 'between 1 and 128' in app.psf_views.report.get()
            app.psf_views.radius.set('12')
            app.psf_views.reset((40, 100))
            app.psf_views.refresh(); root.update()
            assert not errors, errors
            print('PSF tabs: empty state, coordinate mapping, picking, export routing, red theme, radius validation and unchanged samples passed', flush=True)
            if args.preview:
                root.title('PastraStack PSF plot preview')
                root.mainloop()
        finally:
            if root.winfo_exists():
                app.close()


if __name__ == '__main__':
    main()
