"""Run the multi-reference button, review, export and cancellation in real Tk."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import tkinter as tk
from unittest.mock import patch

import numpy as np
from astropy.io import fits

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory
from smoke_reference_comparison import wait


def main():
    with TemporaryDirectory(prefix='pastrastack-multi-') as name:
        folder = Path(name).resolve()
        refs = folder/'refs'
        refs.mkdir()
        y, x = np.indices((81,81))
        def star(cx, cy, width=8):
            return np.exp(-((x-cx)**2+(y-cy)**2)/width)
        header = fits.Header({'FILTER':'H','PIXSCALE':.013,'PSFX':40.,'PSFY':40.})
        source = folder/'target.fits'
        fits.writeto(source, 40+2000*star(35,38)+600*star(43,41), header)
        for i,width in enumerate((8.,9.,10.)):
            fits.writeto(refs/f'reference-{i}.fits',20+3000*star(40,40,width),header)
        header['FILTER'] = 'J'
        fits.writeto(refs/'wrong-filter.fits',star(40,40),header)
        root = tk.Tk()
        errors = []
        root.report_callback_exception = lambda t,e,tb: errors.append(str(e))
        with patch('pastrastack.gui.DialogHistory',lambda:DialogHistory(folder/'preferences.json')):
            app = PastraStackApp(root)
        try:
            root.update()
            w = app.binary
            assert w.multi_button.instate(['disabled'])
            w.load(source)
            w.advanced_button.invoke()
            with patch('pastrastack.gui_binary.messagebox.showinfo') as missing:
                w.multi_button.invoke()
                missing.assert_called_once()
            w.points = {'A':(35.,38.), 'B':(43.,41.)}
            before = dict(w.points)
            with patch('pastrastack.gui_binary.filedialog.askdirectory',return_value=str(refs)):
                w.multi_button.invoke()
            m = w.multi_window
            assert w.busy and m.running
            wait(root, lambda: not m.running)
            assert not errors, errors
            assert '3 included' in m.status['text'], (m.status['text'],m.summary['text'])
            assert 'Median' in m.summary['text']
            assert len(m.tree.get_children()) == 4
            m.tree.selection_set('3')
            root.update()
            assert m.toggle_button.instate(['disabled'])
            assert 'filter' in m.description.get('1.0','end').lower()
            m.tree.selection_set('0')
            root.update()
            m.toggle_button.invoke()
            assert 'midpoint' in m.warning['text']
            output = folder/'report.csv'
            with patch('pastrastack.gui_multi_reference.filedialog.asksaveasfilename', return_value=str(output)):
                m.export.invoke()
            with output.open() as f:
                rows = list(csv.DictReader(f))
            assert len(rows)==5 and rows[0]['reference_count']=='2'
            assert [r['status'] for r in rows[1:]].count('excluded')==1
            m.close()
            assert not w.busy and not w.automatic.get() and w.points==before and not w.psf_path
            w.multi_button.invoke()
            assert w.multi_window is m and not m.running
            m.toggle_button.invoke()
            assert '3 included' in m.status['text']
            m.again.invoke()
            m.stop_button.invoke()
            wait(root, lambda: not m.running)
            assert not w.busy and not m.rows and m.export.instate(['disabled'])
            m.again.invoke()
            m.close()
            wait(root, lambda: w.multi_window is None)
            assert not w.busy
            with patch('pastrastack.gui_binary.filedialog.askdirectory',return_value=str(refs)):
                w.multi_button.invoke()
            wait(root, lambda: not w.busy)
            w.multi_window.close()
            w.clear()
            assert w.multi_window is None
            assert not errors, errors
            print('Multi-reference photometry smoke passed.')
        finally:
            app.close()


if __name__ == '__main__':
    main()
