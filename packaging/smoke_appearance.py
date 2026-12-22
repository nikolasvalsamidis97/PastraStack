"""Exercise live settings, persistence, spacing and bounded theme resources."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import tkinter as tk
import numpy as np
from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory
from pastrastack.gui_appearance import DEFAULTS, saved_appearance


def main():
    with TemporaryDirectory() as folder:
        path = Path(folder)/'gui.json'
        with patch('pastrastack.gui.DialogHistory', lambda: DialogHistory(path)):
            root = tk.Tk()
            app = PastraStackApp(root)
        errors = []
        root.report_callback_exception = lambda t, e, tb: errors.append(str(e))
        try:
            root.update()
            app.figure.clear()
            ax = app.figure.subplots()
            data = np.arange(400.).reshape(20,20)
            artist = ax.imshow(data)
            ax.set(xlim=(3,8), ylim=(2,7))
            app.theme_plots(); root.update()
            limits = (ax.get_xlim(), ax.get_ylim())
            baseline_size = ax.xaxis.label.get_fontsize()
            settings = app.appearance_settings
            settings.open(); root.update()
            image_count = len(root.tk.call('image','names'))
            theme_count = len(app.theme.style.theme_names())
            custom = dict(background='#121820', panels='#28313c', fields='#151b23', font_size=15)
            for iteration in range(3):
                for key, value in custom.items():
                    settings.values[key].set(value)
                settings.apply(); root.update()
                assert app.theme.colors['bg'] == custom['background']
                assert app.browser.result_name_entry.cget('background') == custom['fields']
                np.testing.assert_allclose(ax.xaxis.label.get_fontsize(), baseline_size*15/13)
                np.testing.assert_array_equal(artist.get_array(),data)
                assert (ax.get_xlim(),ax.get_ylim()) == limits
                app.theme_switch.invoke(); root.update()
                assert app.theme.colors['bg'] == '#100202'
                app.theme_switch.invoke(); root.update()
                assert app.theme.colors['surface'] == custom['panels']
                if iteration == 0:
                    # Navigation icons are cached lazily on the first red view.
                    image_count = len(root.tk.call('image','names'))
            assert len(root.tk.call('image','names')) == image_count
            assert len(app.theme.style.theme_names()) == theme_count
            assert saved_appearance(DialogHistory(path).locations) == custom
            assert int(app.theme.style.lookup('Sash','sashthickness')) == 24
            assert not app.binary.statistics_panel.winfo_ismapped()
            assert app.binary.layout.settings_canvas.winfo_reqwidth() >= 210
            settings.defaults(); settings.apply(); root.update()
            assert saved_appearance(DialogHistory(path).locations) == DEFAULTS
            assert not errors, errors
            print('Appearance colours/fonts, persistence, reset, red mode, panel gaps, bounded images/themes and unchanged data/view: passed')
        finally:
            app.close()


if __name__ == '__main__':
    main()
