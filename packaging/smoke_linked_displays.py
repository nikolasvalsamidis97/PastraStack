"""Use real viewer events to test stacking, drizzled coordinates and north-up selections."""
from pathlib import Path
from tempfile import TemporaryDirectory
import tkinter as tk
import traceback
from unittest.mock import patch

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from pastrastack.astrometry import _wcs
from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory
from smoke_companion_display import mouse, pump


def main():
    with TemporaryDirectory() as folder:
        folder = Path(folder)
        root = tk.Tk()
        errors = []
        def error(*args):
            errors.append(traceback.format_exception(*args))
        root.report_callback_exception = error
        with patch('pastrastack.gui.DialogHistory', lambda: DialogHistory(folder/'history.json')):
            app = PastraStackApp(root)
        try:
            root.geometry('1180x720')
            pump(root)
            y,x = np.indices((180,200))
            star = (116.,96.)
            image = 14.+500*np.exp(-((x-66)**2+(y-79)**2)/14)+20*np.exp(-((x-116)**2+(y-96)**2)/8)
            image[:8] = np.nan
            preview = folder/'preview.npy'
            np.save(preview,image)
            info = dict(path=str(preview), preview_selected='Test star', preview_jobs={}, index=0,
                        count=2, stars=[[66.,79.],list(star)])
            app.render_preview(info)
            pump(root)
            s = app.faint
            s.checkbox.invoke()
            pump(root)
            app.pick_anchors.set(True)
            app.select_mode()
            app.canvas._pastra_gestures.view.toggle_mirror()
            ax = app.figure.axes[0]
            mouse(app,ax,'button_press_event',star)
            assert app.selections['Test star']['anchors']==[list(star)], errors
            mouse(app,ax,'button_press_event',star)
            assert not app.selections['Test star']['anchors']
            app.pick_anchors.set(False)
            app.render_preview(dict(info,index=1))
            pump(root)
            assert s.arrays[0] is app.arrays[0]
            np.testing.assert_array_equal(s.arrays[0].filled(np.nan),image)

            wcs = _wcs(np.array([.31,.17,0.,0.]),np.array([99.5,89.5]),-1,
                       SkyCoord(202.,47.,unit='deg'))
            header = wcs.to_header()
            header.update(OUTSCALE=.5,ORIGINX=17.,ORIGINY=31.)
            images = []
            for i,group in enumerate([5,100]):
                path = folder/f'stack_{group}.fits'
                fits.writeto(path, image+i, header)
                images.append(dict(path=str(path), title=f'Top {group}%',frames=group))
            result = dict(images=images,method='drizzle',jobs={},accepted=100,total=100,
                          quality='test',bad_pixels=0,anchors=[[50.,70.5]])
            with patch.object(app,'render_diagnostics'):
                app.render(result)
            pump(root)
            assert len(s.layers)==2 and all(not im.get_visible() for im in app.artists)
            ax = app.figure.axes[1]
            ax.set_xlim(90.,60.)
            ax.set_ylim(62.,92.)
            pump(root)
            s.auto.invoke()
            sample = s.layers[1].get_array()[62:123,86:147]
            np.testing.assert_allclose(s.limit, np.percentile(abs(sample.compressed()),99))
            reference = (75.,79.)
            mouse(app,ax,'button_press_event',reference)
            np.testing.assert_allclose(app.psf_views.centre,reference)
            assert app.selections['Test star']['anchors']==[]
            app.workspaces.select(app.astrometry_workspace)
            pump(root)
            a = app.astrometry
            c = a.faint
            c.checkbox.invoke()
            a.north_button.invoke()
            a.canvas._pastra_gestures.view.toggle_mirror()
            pump(root)
            ax = a.figure.axes[0]
            assert a.north_up.get() and ax.xaxis_inverted(),errors
            view = a._view_transform.transform(star)
            ax.set_xlim(view[0]+22, view[0]-22)
            ax.set_ylim(view[1]-22, view[1]+22)
            c.auto.invoke()
            pump(root)
            np.testing.assert_allclose(c.layers[0].get_transform().transform(star),ax.transData.transform(view))
            mouse(a,ax,'motion_notify_event',view,button=None)
            np.testing.assert_allclose(a._cursor_xy,star)
            mouse(a,ax,'button_press_event',view)
            assert len(a.points)==1,errors
            np.testing.assert_allclose([a.points[0]['x'],a.points[0]['y']],star,atol=.02)
            a.remove_button.invoke()
            mouse(a,ax,'button_press_event',view)
            assert not a.points
            a.selector.current(1)
            a.show_selected()
            pump(root)
            assert c.arrays[0] is a.data
            np.testing.assert_array_equal(a.data,image+1)
            for _ in range(2):
                app.theme_switch.invoke()
                pump(root)
            assert c.layers[0].get_cmap().name == 'RdBu_r'
            assert s.layers[1].get_cmap().name == 'RdBu_r'
            assert not errors,errors
            print('Stack anchors, group switching, drizzle, rotated and mirrored astrometry, selections, coordinates and themes passed.')
        finally:
            app.close()


if __name__ == '__main__':
    main()
