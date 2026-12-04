"""Guard against idle Tcl callback leaks and cross-workspace redraws."""
from pathlib import Path
import tempfile
import tkinter as tk
from unittest.mock import patch
from time import perf_counter

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def main():
    with tempfile.TemporaryDirectory() as folder:
        with patch('pastrastack.gui.DialogHistory', lambda: DialogHistory(Path(folder)/'prefs.json')):
            root = tk.Tk()
            app = PastraStackApp(root)
        errors = []
        root.report_callback_exception = lambda t,v,tb: errors.append(str(v))
        timings = []
        def finish():
            try:
                current = len(root._tclCommands)
                assert current <= baseline+2, (baseline, current)
                for _ in range(10): app.bind_sidebar_wheel(app.binary.controls_scroller)
                assert len(root._tclCommands) == current, 'Wheel callback registration leaked'
                assert app.theme.family == 'Poppins', app.theme.family
                with patch.object(app, 'theme_plots', side_effect=AssertionError('Unrelated plots redrawn')):
                    app.draw_anchors()
                with patch.object(app.binary, 'apply_theme', side_effect=AssertionError('Rethemed on click')):
                    app.binary.activate_plot('selection')
                assert not errors, errors
                print(f'Idle callback registrations stable: {baseline} → {current}. '
                      f'Heartbeat maximum lateness: {max(timings)*1000:.1f} ms.', flush=True)
            finally:
                root.destroy()
        def heartbeat(expected):
            timings.append(max(0., perf_counter()-expected))
            if len(timings) < 100:
                root.after(20, heartbeat, perf_counter()+.020)
            else: finish()
        root.update()
        baseline = len(root._tclCommands)
        root.after(20, heartbeat, perf_counter()+.020)
        root.mainloop()
        assert not errors, errors


if __name__ == '__main__': main()
