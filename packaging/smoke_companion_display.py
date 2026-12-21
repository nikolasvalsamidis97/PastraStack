"""Exercise inline faint detail, real marker events and display isolation."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import time
import tkinter as tk
import traceback

import numpy as np
from astropy.io import fits
from matplotlib.backend_bases import MouseEvent, KeyEvent
from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def pump(root, seconds=.15):
    end = time.monotonic()+seconds
    while time.monotonic()<end:
        root.update(); time.sleep(.01)


def mouse(c, ax, name, xy, button=1):
    c = ax.figure
    c.canvas.draw()
    e = MouseEvent(name,c.canvas,*ax.transData.transform(xy),button=button)
    c.canvas.callbacks.process(name,e)


def main():
    with TemporaryDirectory(prefix='pastrastack-companion-display-') as name:
        folder = Path(name)
        y,x = np.indices((180,200))
        data = 50+2000*np.exp(-((x-90)**2+(y-85)**2)/35)+30*np.exp(-((x-108)**2+(y-91)**2)/8)
        data[:8] = np.nan
        source = folder/'target.fits'
        fits.writeto(source,data)
        root = tk.Tk()
        errors = []
        def error(t,e,tb):
            traceback.print_exception(t,e,tb); errors.append(str(e))
        root.report_callback_exception = error
        with patch('pastrastack.gui.DialogHistory',lambda:DialogHistory(folder/'history.json')):
            app = PastraStackApp(root)
        try:
            w = app.binary
            w.load(source)
            app.workspaces.select(app.binary_workspace)
            w.points = {'A':(90.,85.)}; w.role.set('B'); w.auto_center.set(False)
            w.draw(); pump(root)
            original = w.data.copy()
            options = w.options().copy()
            c = w.faint
            assert c.checkbox.cget('text') == 'Faint detail' and not c.controls.winfo_manager()
            normal = w.artists[0].get_clim()
            c.checkbox.invoke()
            pump(root)
            assert c.controls.winfo_manager() == 'grid' and not w.artists[0].get_visible()
            assert c.layers[0].get_cmap().name == 'RdBu_r'
            initial = c.limit
            c.auto.invoke()
            assert 0 < c.limit < initial and 'Auto' in c.notice.get(), c.notice.get()
            c.auto.invoke()
            assert 'Already' in c.notice.get()
            ax = w.selection_ax
            mouse(w,ax,'button_press_event',(108.,91.))
            pump(root)
            np.testing.assert_allclose(w.points['B'],(108,91),atol=1e-10)
            before = dict(w.points)
            ax = w.selection_ax
            sentinel = object()
            w.result = sentinel
            c.strength.set(1.8)
            c.style_changed()
            c.sigma.set(7.)
            c.filter_changed()
            c.auto.invoke()
            pump(root, .35)
            assert c.filtered_sigma == 7. and 'Auto' in c.notice.get()
            assert w.result is sentinel and w.points==before and w.options()==options
            mouse(w,ax,'button_press_event',before['B'])
            assert w.result is sentinel
            mouse(w,ax,'motion_notify_event',(110.,93.))
            mouse(w,ax,'button_release_event',(110.,93.))
            np.testing.assert_allclose(w.points['B'],(110,93),atol=1e-10)
            assert w.result is None and w.points['A']==before['A']
            ax.set_xlim(70,130)
            ax.set_ylim(60,120)
            canvas = ax.figure.canvas
            canvas._pastra_gestures.view.toggle_mirror()
            pump(root)
            canvas.callbacks.process('key_press_event',KeyEvent('key_press_event',canvas,key='right'))
            np.testing.assert_allclose(w.points['B'],(109.8,93),atol=1e-10)
            c.auto.invoke()
            expected = np.percentile(abs(c.layers[0].get_array()[60:121,70:131].compressed()),99)
            np.testing.assert_allclose(c.limit, expected)
            w.draw()
            ax = w.selection_ax
            np.testing.assert_allclose(c.limit, expected)
            ax.set_xlim(350,300)
            c.auto.invoke()
            assert c.notice.get() == 'No valid pixels'
            ax.set_xlim(130,70)
            np.testing.assert_array_equal(w.data,original)
            assert w.options()==options and not errors,errors
            c.checkbox.invoke()
            assert not c.controls.winfo_manager() and w.artists[0].get_visible()
            assert len(ax.images)==1 and w.artists[0].get_clim()==normal
            np.testing.assert_allclose(ax.get_xlim(),(130,70))
            np.testing.assert_allclose(ax.get_ylim(),(60,120))
            c.checkbox.invoke()
            fits.writeto(folder/'other.fits',np.ones((850,950)))
            w.load(folder/'other.fits')
            c.sigma.set(10.)
            c.filter_changed()
            c.auto.invoke()
            pump(root,1.)
            assert c.layers[0].get_array().shape == (850,950) and c.filtered_sigma == 10.
            c.filter_changed()
            w.load(source)
            pump(root)
            assert c.arrays[0] is w.data and c.layers[0].get_array().shape==data.shape
            w.reset_all_display()
            assert not c.enabled.get() and not c.layers and not errors,errors
            print('Inline faint detail, first-click auto levels, markers, zoom, source replacement and reset passed.')
        finally:
            app.close()


if __name__=='__main__': main()
