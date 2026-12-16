"""Tk classification/queue roundtrip and mixed-method combined exports."""
from pathlib import Path
import tempfile
import tkinter as tk
from tkinter import messagebox
from types import SimpleNamespace
from unittest.mock import patch
import traceback

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.table import Table

from pastrastack.astrometry import _wcs
from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory
from pastrastack.measurement_batch import save_jobs


def main():
    with tempfile.TemporaryDirectory(prefix='pastrastack_batch_') as folder:
        folder = Path(folder)
        yy, xx = np.indices((240, 260))
        w = _wcs(np.array([.03, .04, 0, 0]), np.array([100, 100]), -1, SkyCoord(20*u.deg, 30*u.deg))
        paths = []
        points = [np.array([[63.35, 72.62], [69.72, 76.14]]), np.array([[60.3, 70.7], [145.6, 135.2]])]
        ref = (200.3, 190.6)
        for index, xy in enumerate(points):
            data = np.full(xx.shape, 80.)
            for (x, y), amplitude in zip([*xy, ref], [2400, 800, 4000]):
                data += amplitude*np.exp(-((xx-x)**2+(yy-y)**2)/8)
            source = folder/f'system_{index}.fits'; fits.writeto(source, data, w.to_header() if index == 0 else None); paths.append(source)
        import pastrastack.gui as gui
        gui.DialogHistory = lambda: DialogHistory(folder/'history.json')
        root = tk.Tk(); app = PastraStackApp(root); b = app.binary
        errors, done = [], []
        def fail(exc_type, value, tb):
            traceback.print_exception(exc_type, value, tb); errors.append(str(value)); root.destroy()
        root.report_callback_exception = fail
        messagebox.showerror = lambda *args, **kw: errors.append(str(args))
        b.add_result({'images': [{'path': str(p), 'title': p.stem} for p in paths], 'jobs': {}})
        app.workspaces.tab(app.binary_workspace, state='normal'); app.workspaces.select(app.binary_workspace)
        b.open_batch(); batch = b.batch
        for index, source in enumerate(paths):
            b.load(source)
            b.measurement_type.set('Close binary' if index == 0 else 'Wide binary'); b.type_changed()
            assert str(b.aperture_widgets[0].cget('state')) == ('normal' if index else 'disabled')
            for role, xy in zip(('A', 'B'), points[index]):
                b.role.set(role); b.role_changed()
                b.select_star(SimpleNamespace(button=1, inaxes=b.selection_ax, xdata=xy[0]+.2, ydata=xy[1]-.2))
            if not index:
                b.role.set('PSF reference')
                b.role_changed()
                b.select_star(SimpleNamespace(button=1, inaxes=b.selection_ax, xdata=ref[0], ydata=ref[1]))
            batch.add_current()
        assert len(batch.jobs) == 2, errors
        list_path = folder/'queue.csv'; save_jobs(list_path, batch.jobs)
        # Exercise the interactive Measure → Add → Export path without a batch rerun.
        b.fit()
        assert b.busy
        phase = -1
        def step():
            nonlocal phase
            if batch.busy or b.busy:
                root.after(100, step); return
            if phase == -1:
                assert b.result is not None, errors
                batch.add_current()
                assert batch.tree.set('1', 'status') == 'ok'
                assert abs(float(batch.tree.set('1', 'ratio')) - 1/3) < .001
                assert str(batch.csv_button.cget('state')) == 'normal'
                export = folder/'measured.csv'
                with patch('pastrastack.gui_measurement_batch.filedialog.asksaveasfilename', return_value=str(export)):
                    batch.csv_button.invoke()
                rows = Table.read(export, format='ascii.csv')
                assert rows.colnames[:5] == ['system_id', 'separation_pixel', 'separation_std_pixel',
                                            'brightness_ratio', 'brightness_ratio_std']
                assert list(rows['status']) == ['queued', 'ok']
                assert abs(rows[1]['separation_pixel'] - np.linalg.norm(points[1][1]-points[1][0])) < .01
                assert rows[1]['calibration_mode'] == 'pixel_only'
                assert abs(rows[1]['brightness_ratio'] - 1/3) < .001
                with patch('pastrastack.gui_measurement_batch.filedialog.askopenfilename', return_value=str(list_path)):
                    batch.load()
                assert batch.result is None and str(batch.csv_button.cget('state')) == 'disabled'
                batch.run()
                assert b.busy and batch.busy
                phase = 0
            elif phase == 0:
                assert batch.result is not None, errors
                assert [r['status'] for r in batch.result.statuses] == ['ok', 'ok'], batch.result.statuses
                assert len(batch.result.measurements) == 2
                # The batch preview shares the normal bounded/mirrored view.
                batch.draw_preview(dict(system_id='preview', preview=dict(data=np.ones((20, 30)),
                    residual=np.zeros((20, 30)), rms=0.)))
                batch.canvas.draw()
                batch.plot_gestures.view.button.invoke()
                assert batch.data_ax.xaxis_inverted()
                assert batch.residual_ax.xaxis_inverted()
                assert batch.plot_gestures.view.button.cget('text') == 'Mirror: on'
                assert set(batch.result.measurements['measurement_method']) == {'psf', 'wide_aperture'}
                output = folder/'combined'
                with patch('pastrastack.gui_measurement_batch.filedialog.asksaveasfilename', return_value=str(output)):
                    batch.export()
                assert len(Table.read(output/'binary_measurements.csv', format='ascii.csv')) == 2
                app.theme_switch.invoke(); root.update(); app.theme_switch.invoke(); root.update()
                batch.tree.selection_set('0'); batch.edit()
                assert Path(b.current_path).resolve() == paths[0].resolve() and b.measurement_type.get() == 'Close binary', errors
                assert b.captured_calibration is not None and b.calibration()[0].has_celestial
                batch.add_current(); assert len(batch.jobs) == 2
                batch.run(); b.cancel(); phase = 1
            else:
                assert batch.result is not None
                assert any(r['status'] in ('not_run', 'cancelled') for r in batch.result.statuses)
                assert not errors, errors
                done.append(True); root.destroy(); return
            root.after(100, step)
        root.after(100, step)
        root.after(60000, lambda: fail(RuntimeError, RuntimeError('Timeout'), None))
        root.mainloop()
        assert done and not errors, errors
    print('GUI classification, mixed-method queue, input CSV roundtrip, combined exports, editing, themes and cancellation: passed')


if __name__ == '__main__': main()
