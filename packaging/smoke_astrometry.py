"""Desktop Gaia workflow with a deterministic catalogue; no network or user files."""
from pathlib import Path
import tempfile
import tkinter as tk
from tkinter import messagebox
from types import SimpleNamespace
import traceback
from unittest.mock import patch

import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.table import Table

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory
from pastrastack.astrometry import _wcs
from pastrastack.gaia import COLUMNS


def main():
    with tempfile.TemporaryDirectory(prefix='pastrastack_astrometry_') as folder:
        folder=Path(folder)
        yy,xx=np.indices((240,320))
        xy=np.array([[45.3,40.2],[115.7,30.5],[251.2,45.8],[75.4,125.6],
                     [155.3,111.7],[270.6,155.4],[45.7,200.3],[190.2,199.8]])
        image=np.full(xx.shape,100.)
        for i,(x,y) in enumerate(xy): image+=(2000-i*100)*np.exp(-((xx-x)**2+(yy-y)**2)/8)
        w=_wcs(np.array([.31,.17,0.,0.]),np.array([159.5,119.5]),-1,SkyCoord(202*u.deg,47*u.deg))
        sky=w.pixel_to_world(xy[:,0],xy[:,1])
        catalogue=Table()
        for key in COLUMNS.split(','): catalogue[key]=np.zeros(len(xy))
        catalogue['source_id']=np.arange(len(xy),dtype=np.int64)+6000000000000000000
        catalogue['ra'],catalogue['dec']=sky.ra.deg,sky.dec.deg
        catalogue['ref_epoch']=np.full(len(xy),2016.)
        catalogue['ruwe']=np.ones(len(xy))
        for key in catalogue.colnames:
            if key.endswith('_error'):catalogue[key]=np.full(len(xy),.1)
        datafolder=folder/'result/data';datafolder.mkdir(parents=True)
        source=datafolder/'stack_0_100.fits'
        fits.writeto(source,image,fits.Header({'RA':202.,'DEC':47.,'DATE-OBS':'2026-03-20'}))
        import pastrastack.gui as gui
        gui.DialogHistory=lambda:DialogHistory(folder/'history.json')
        root=tk.Tk();app=PastraStackApp(root)
        a=app.astrometry
        errors=[];completed=[]
        def fail(exc_type,value,tb):
            traceback.print_exception(exc_type,value,tb);errors.append(str(value));root.destroy()
        root.report_callback_exception=fail
        messagebox.showerror=lambda *args,**kw:errors.append(str(args))
        a.add_result({'images':[{'path':str(source),'title':'Top 100%'}], 'jobs':{'result':str(datafolder.parent)}})
        app.workspaces.tab(app.astrometry_workspace,state='normal')
        app.workspaces.select(app.astrometry_workspace)
        assert a.field.get()=='202.0, 47.0'
        state=0
        def query(*args,**kw):
            if state==3:
                kw['cancel'].wait(5)
            return catalogue
        def step():
            nonlocal state
            if a.busy:
                root.after(100,step);return
            if state==0:
                a.find_stars();state=1
            elif state==1:
                assert len(a.points)==8
                a.match();assert a.selector.instate(['disabled']);state=2
            elif state==2:
                assert a.solution is not None,errors
                assert len(a.solution.matches)==8
                assert len(a.matches.get_children())==8
                assert a.save_button.instate(['!disabled'])
                app.theme_switch.invoke();root.update()
                app.theme_switch.invoke();root.update()
                assert a.figure.axes[0].images[0].get_cmap().name=='gray'
                saved=folder/'calibrated.fits'
                with patch('pastrastack.gui_astrometry.filedialog.asksaveasfilename',return_value=str(saved)):
                    a.save()
                assert saved.is_file()
                np.testing.assert_array_equal(fits.getdata(saved),image)
                assert fits.getheader(saved)['ASTNMAT']==8
                # Changing the catalogue epoch invalidates the displayed solution.
                a.date.set('2026-03-21');assert a.solution is None
                assert a.save_button.instate(['disabled'])
                state=3;a.match();root.after(200,a.cancel)
            elif state==3:
                assert a.solution is None and a.status.get()=='Cancelled.'
                assert not errors,errors
                completed.append(True);root.destroy();return
            root.after(100,step)
        with patch('pastrastack.gaia.query_gaia',side_effect=query):
            root.after(100,step)
            root.after(60000,lambda:fail(RuntimeError,RuntimeError('Timeout'),None))
            root.mainloop()
        assert completed and not errors,errors
    print('GUI Gaia selection, matching, theme switching, FITS export, invalidation and cancellation: passed')


if __name__=='__main__':main()
