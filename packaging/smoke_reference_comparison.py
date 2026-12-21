"""Exercise simultaneous comparison, cached apply, stale guards and cancellation."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
import tkinter as tk
from unittest.mock import patch

import numpy as np
from astropy.io import fits

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory
from pastrastack.gui_reference_comparison import ReferenceComparisonWindow
from pastrastack.binary_psf import fit_binary


def wait(root,predicate,timeout=40):
    deadline=monotonic()+timeout
    def check():
        if predicate() or monotonic() >= deadline:
            root.quit()
        else:
            root.after(20, check)
    root.after(0, check)
    root.mainloop()
    root.update()
    assert predicate(), 'Timed out'


def compare(root, chooser):
    root.update()
    assert chooser.tabs.select() == str(chooser.list_tab)
    assert not chooser.running and not chooser.workspace.busy
    chooser.tabs.select(chooser.compare_tab)
    root.update()
    wait(root, lambda: not chooser.running)


def main():
    with TemporaryDirectory(prefix='pastrastack-reference-comparison-') as name:
        folder=Path(name).resolve(); refs=folder/'refs'; refs.mkdir()
        y,x=np.indices((81,81))
        def star(cx,cy,width=8): return np.exp(-((x-cx)**2+(y-cy)**2)/width)
        image=40+2000*star(35,38)+600*star(43,41)
        header=fits.Header({'FILTER':'H','PIXSCALE':.013,'PSFX':40.,'PSFY':40.})
        source=folder/'target.fits'; fits.writeto(source,image,header)
        for i,width in enumerate((8.,9.,10.)):
            fits.writeto(refs/f'reference-{i}.fits',20+3000*star(40,40,width),header)
        bad=header.copy(); bad['FILTER']='J'
        fits.writeto(refs/'wrong-filter.fits',star(40,40),bad)
        root=tk.Tk()
        errors=[]
        root.report_callback_exception=lambda t,e,tb:errors.append(str(e))
        with patch('pastrastack.gui.DialogHistory',lambda:DialogHistory(folder/'preferences.json')):
            app=PastraStackApp(root)
        try:
            root.update()
            w=app.binary
            w.load(source)
            w.advanced_button.invoke()
            w.points={'A':(35.,38.),'B':(43.,41.),'PSF reference':(40.,40.)}
            w.psf_path=str(refs/'reference-0.fits')
            w.psf_data,w.psf_header=w.read_image(w.psf_path)
            w.result=fit_binary(image,[(35,38),(43,41)],(40,40),psf_image=w.psf_data,
                radius=16,fit_radius=16,highpass_fwhm=10,fit_psf_width=True)
            w.draw()
            before=dict(w.points)
            with patch('pastrastack.gui_reference_comparison.compare_reference') as fit, \
                    patch('pastrastack.gui_reference_comparison.fixed_options') as plan:
                w.reference_button.invoke()
                c=w.comparison
                root.update()
                assert len(c.tabs.tabs())==2 and len(c.files.get_children())==4
                assert not c.rows and not c.cards and not w.busy
                assert c.files.selection()==('0',)
                fit.assert_not_called()
                plan.assert_not_called()
            compare(root,c)
            assert not errors,errors
            assert len(c.cards)==4 and len(c.canvases)==3
            previous = c.rows[0]
            c.tabs.select(c.list_tab)
            compare(root,c)
            assert c.rows[0] is previous
            assert sum(r.fit is None for r in c.rows)==1
            limits=[r._residual_artist.get_clim() for r in c.rows if r.fit is not None]
            assert all(v==limits[0] for v in limits)
            for cols in (4,2,3):
                c.columns.set(cols); c.layout(); root.update()
                assert int(c.cards[-1].grid_info()['row'])==3//cols
            c.toggle_mirror(); root.update()
            assert all(ax.xaxis_inverted() for f in c.figures for ax in f.axes)
            c.toggle_mirror(); root.update()
            if '--preview' in sys.argv:
                c.window.lift()
                c.window.after(60000,c.window.quit)
                c.window.mainloop()
            row=next(r for r in c.rows if r.fit is not None and not r.current)
            c.use(row); root.update()
            assert w.result is row.fit and w.psf_path==row.path
            assert w.points['A']==before['A'] and w.points['B']==before['B']
            assert w.options()['automatic'] is False
            assert w.options()['highpass_fwhm']==row.fit.highpass_fwhm
            assert w.preview['origin']==row.fit.origin
            assert w.preview['unfiltered_model'] is row.fit.unfiltered_model
            w.plot_tabs.select(w.plot_pages['model3d'])
            w.plot_changed()
            assert w.model_filtered.get() and not w.model_filter_button.instate(['disabled'])
            w.model_filter_button.invoke()
            assert 'Unfiltered' in w.model3d_ax.get_title() and w.result is row.fit
            np.testing.assert_allclose(w.model3d_ax.collections[0].get_clim(),
                                       [np.nanmin(row.fit.unfiltered_model), np.nanmax(row.fit.unfiltered_model)])
            w.model_filter_button.invoke()
            w.plot_tabs.select(w.plot_pages['data'])
            w.plot_changed()
            with patch('pastrastack.gui_reference_comparison.messagebox.showerror') as error:
                w.points['A']=(34.,38.)
                c.use(row)
                error.assert_called_once()
            w.points['A']=before['A']
            for _ in range(2): app.theme_switch.invoke(); root.update()
            assert not errors,errors
            c.close(); root.update()
            assert w.comparison is None
            c=w.comparison=ReferenceComparisonWindow(w,refs)
            root.update()
            c.tabs.select(c.compare_tab)
            c.tab_changed()
            assert c.running
            c.close()
            wait(root,lambda:w.comparison is None)
            assert not w.busy and not errors,errors
            # First-use entry opens the chooser, not a native file dialog, even
            # with no folder, reference, component markers or previous fit.
            w.auto_button.invoke()
            w.invalidate(); w.points.clear()
            w.psf_data=w.psf_header=w.psf_path=None
            app.history.locations.pop('psf',None)
            with patch('pastrastack.gui_binary.filedialog.askopenfilename') as dialog:
                w.reference_button.invoke()
                c=w.comparison
                wait(root,lambda:not c.running)
                assert not c.rows and not c.paths and 'Choose a folder' in c.list_status.get()
                dialog.assert_not_called()
            with patch('pastrastack.gui_reference_comparison.filedialog.askdirectory',return_value=str(refs)):
                c.choose_folder()
            assert c is w.comparison and len(c.paths)==4 and not c.rows
            compare(root,c)
            previews=[r for r in c.rows if not r.error]
            assert len(previews)==3 and all(r.fit is None for r in previews)
            assert all(str(r._use.cget('state'))=='normal' for r in previews)
            c.use(previews[0]); root.update()
            assert w.comparison is None and w.result is None and 'PSF reference' in w.points
            assert w.automatic.get() and not w.busy
            assert 'A' not in w.points and 'B' not in w.points
            # Mark A/B, but do not perform an initial fit or preselect a PSF.
            w.points={'A':(35.,38.),'B':(43.,41.)}
            w.psf_data=w.psf_header=w.psf_path=None
            w.reference_button.invoke()
            c=w.comparison
            root.update()
            with patch('pastrastack.gui_reference_comparison.compare_reference') as fitter:
                with patch('pastrastack.gui_binary.messagebox.showerror') as error:
                    c.files.selection_set('3')
                    root.update()
                    c.open_button.invoke()
                    error.assert_called_once()
                    assert w.comparison is c and w.psf_path is None
                c.files.selection_set('1')
                root.update()
                c.open_button.invoke()
                root.update()
                assert w.comparison is None and w.psf_path==str(refs/'reference-1.fits')
                assert w.reference_picker.panel.winfo_manager() and w.role.get()=='PSF reference'
                assert w.automatic.get() and not w.busy and w.result is None
                assert w.points=={'A':before['A'],'B':before['B']}
                fitter.assert_not_called()
            w.psf_data=w.psf_header=w.psf_path=None
            # A weak asymmetric wing changes B/A even though each fit converges.
            fits.writeto(refs/'reference-2.fits',20+3000*(star(40,40,10)+.05*star(48,43)),
                         header, overwrite=True)
            w.reference_button.invoke()
            c=w.comparison
            compare(root,c)
            assert sum(r.fit is not None for r in c.rows)==3
            assert c.spread.disagrees and 'References disagree' in c.summary.get()
            assert len({r.fit.highpass_fwhm for r in c.rows if r.fit is not None})==1
            assert len({r.fit.origin for r in c.rows if r.fit is not None})==1
            row=next(r for r in c.rows if r.fit is not None)
            row._use.invoke()
            assert w.comparison is None and w.busy and w.result is None
            wait(root,lambda:not w.busy)
            assert w.automatic.get() and w.options()['automatic'] and not w.advanced.winfo_manager()
            assert w.result is not row.fit and 'fit_quality' in w.result.metadata
            assert w.result.metadata['attempted_trials'] >= 2
            assert w.points['A']==before['A'] and w.points['B']==before['B']
            assert w.psf_path==row.path and w.points['PSF reference']==row.point
            assert w.quality.get() and w.preview is not None
            assert 'B/A spread' in w.quality.get() and w.result.metadata['fit_quality']=='Uncertain'
            assert w.single_reference_fit.metadata['fit_quality']=='Good'
            w.fit()
            wait(root,lambda:not w.busy)
            assert w.quality.get().count('B/A spread') == 1
            rings = [p for p in w.selection_ax.patches if p.get_gid() == 'target-radius']
            assert len(rings)==2 and all(r.radius==w.result.metadata['fit_radius_pixel'] for r in rings)
            # Repeat with a completed automatic measurement as the grid baseline.
            w.reference_button.invoke()
            c=w.comparison
            compare(root,c)
            assert w.result.metadata['fit_quality']=='Uncertain' and w.quality.get().count('B/A spread')==1
            other=next(r for r in c.rows if r.fit is not None and not r.current)
            other._use.invoke()
            wait(root,lambda:not w.busy)
            assert w.psf_path==other.path and w.automatic.get()
            assert 'fit_quality' in w.result.metadata and w.result is not other.fit
            assert 'B/A spread' in w.quality.get()
            # A different folder must not silently include the previous reference.
            second = folder/'second'
            second.mkdir()
            fits.writeto(second/'single.fits',20+3000*star(40,40),header)
            w.reference_button.invoke()
            c=w.comparison
            with patch('pastrastack.gui_reference_comparison.filedialog.askdirectory',return_value=str(second)):
                c.choose_folder()
            assert len(c.paths)==1 and not c.running
            compare(root,c)
            assert len(c.rows)==1 and c.rows[0].path==str(second/'single.fits')
            with patch('pastrastack.gui_reference_comparison.filedialog.askdirectory',return_value=str(refs)):
                c.choose_folder()
            wait(root,lambda:not c.running)
            assert len(c.rows)==4 and c is w.comparison
            c.close()
            w.advanced_button.invoke()
            assert w.reference_spread is None
            w.reference_button.invoke()
            c=w.comparison
            compare(root,c)
            chosen=next(r for r in c.rows if r.fit is not None)
            chosen._use.invoke()
            assert 'B/A spread' in w.quality.get() and 'trial_details' not in w.result.metadata
            assert w.result.metadata['fit_quality']=='Uncertain'
            c.close()
            w.auto_button.invoke()
            assert w.result is None and not w.quality.get() and w.reference_spread is None
            assert not errors,errors
            print('PSF chooser passed for automatic refits, advanced cached fits, previews, markers, stale guards, themes, mirroring and cancellation.',flush=True)
        finally:
            app.close()


if __name__=='__main__': main()
