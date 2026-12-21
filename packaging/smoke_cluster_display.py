"""Exercise cluster transfer, saved-scale reopening and display-only controls."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import tkinter as tk
import numpy as np
from astropy.io import fits
from astropy.table import Table
from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory
from pastrastack import scale_calibration as scales


def main():
    with TemporaryDirectory() as folder:
        folder = Path(folder).resolve()
        header = fits.Header({'DATE-OBS':'2026-12-08T23:00:00', 'TELESCOP':'Test scope',
            'INSTRUME':'Test camera', 'DETECTOR':'CCD', 'FILTER':'I', 'OUTSCALE':1., 'XBINNING':1, 'YBINNING':1})
        y, x = np.indices((100, 110))
        image = 20 + 100*np.exp(-((x-35.3)**2+(y-40.2)**2)/8)
        target, cluster = folder/'target.fits', folder/'cluster.fits'
        fits.writeto(target, image, header)
        header['OUTSCALE'] = .5
        fits.writeto(cluster, image, header)
        root = tk.Tk()
        errors = []
        root.report_callback_exception = lambda *args: errors.append(str(args))
        with patch('pastrastack.gui.DialogHistory', return_value=DialogHistory(folder/'history.json')):
            app = PastraStackApp(root)
        a = app.astrometry
        a.cluster.select(target)
        app.workspaces.tab(app.astrometry_workspace, state='normal')
        app.workspaces.select(app.astrometry_workspace)
        root.update()
        original = a.data.copy()
        a.gamma.set(2.)
        a.invert.set(True)
        a.update_display()
        assert a.artists[0].get_cmap().name == 'gray_r'
        np.testing.assert_array_equal(a.data, original)
        a.show_histogram()
        root.update()
        histogram = a._histogram
        line_x = histogram.lines['black'].get_xdata()[0]
        screen = histogram.ax.transData.transform((line_x, 1))
        histogram.press(SimpleNamespace(inaxes=histogram.ax, button=1, x=screen[0], xdata=line_x))
        histogram.motion(SimpleNamespace(inaxes=histogram.ax, xdata=float(np.percentile(histogram.values, 70))))
        histogram.release(None)
        assert float(a.black.get()) > 60
        np.testing.assert_array_equal(a.data, original)
        a.reset_display()
        assert a.gamma.get() == 1 and not a.invert.get()
        histogram.window.destroy()
        with patch('pastrastack.gui_scale_calibration.filedialog.askopenfilename', return_value=str(cluster)):
            a.cluster.open_cluster()
        assert a.cluster.target == str(target)
        matches = Table(dict(image_index=[1,2,3], source_id=[6000000000000000001,2,3],
            gaia_ra=[20.,20.01,20.02], gaia_dec=[30.,30.01,30.02], residual_arcsec=[.01,.01,.02]))
        a.points = [dict(x=x, y=y, sigma_px=.02) for x,y in [(10,20),(70,20),(40,80)]]
        a.solution = SimpleNamespace(matches=matches, scale_arcsec=.05, scale_std=.001)
        reusable = folder/'night.pastracal.json'
        with patch('pastrastack.gui_scale_calibration.filedialog.asksaveasfilename', return_value=str(reusable)):
            a.cluster.save()
        assert reusable.is_file()
        # A ruler on the target should gain its sky units without redrawing
        # the endpoints or fitting a PSF when the cluster scale is applied.
        b = app.binary
        b.add_result({'images':[{'path':str(target),'title':'Target'}], 'jobs':{}})
        ruler = b.ruler
        ruler.image = b.artists[0]
        ruler.active_canvas = ruler.image.figure.canvas
        ruler.points = [(10., 10.), (13., 14.)]
        ruler.snapped = [False, False]
        ruler.refresh()
        assert 'angular scale unavailable' in b.measure_report.get()
        a.cluster.transfer()
        assert a.current_path == str(target)
        assert a.cluster.applied[str(target)][1]['calibration_scale'] == .1
        assert '0.500 arcsec' in b.measure_report.get()
        assert not a.save_button.instate(['disabled'])
        saved = folder/'target_scaled.fits'
        with patch('pastrastack.gui_astrometry.filedialog.asksaveasfilename', return_value=str(saved)):
            a.save()
        assert fits.getheader(saved)['ASTMODE'] == 'SCALE'
        assert scales.discover(folder, fits.getheader(target)) == [reusable]
        _, refs, errors_live = b.calibration()
        assert errors_live['scale_only'] and len(refs) == 3
        b.add_result({'images':[{'path':str(saved),'title':'Scaled'}], 'jobs':{}})
        b.selected.set(next(k for k,v in b.labels.items() if v == str(saved)))
        b.show_selected()
        _, refs, errors_saved = b.calibration()
        assert errors_saved == errors_live
        np.testing.assert_array_equal(fits.getdata(saved), image)
        # A second target must not inherit the first target's return path.
        a.cluster.select(saved)
        with patch('pastrastack.gui_scale_calibration.filedialog.askopenfilename', return_value=str(cluster)):
            a.cluster.open_cluster()
        assert a.cluster.target == str(saved)
        root.update()
        assert not errors, errors
        root.destroy()
        print('Cluster transfer, persistence, binning/drizzle scale, gamma, inversion and histogram: passed')


if __name__ == '__main__':
    main()
