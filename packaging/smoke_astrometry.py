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
        root.after(400,lambda:app.workspaces.select(app.astrometry_workspace))
        assert a.field.get()=='202.0, 47.0'
        state=0
        def query(*args,**kw):
            if state==3:
                kw['cancel'].wait(5)
            return catalogue[:2] if state in (4, 5) else catalogue
        def step():
            nonlocal state
            if a.busy or not a.layout.body.winfo_ismapped():
                root.after(100,step);return
            if state==0:
                assert a.layout.current is None
                a.search_button.invoke()
                root.update()
                assert a.controls_scroller.winfo_width()>=300
                assert list(a.navigation_buttons) == ['Save image']
                assert list(a.navigation_buttons) == list(app.navigation_buttons)
                a.cursor_moved(SimpleNamespace(inaxes=a.figure.axes[0],xdata=50.,ydata=60.))
                assert 'unavailable' in a.coordinates.get() and '50.00' in a.coordinates.get()
                assert a.north_button.instate(['disabled'])
                a.find_stars();state=1
            elif state==1:
                assert len(a.points)==8
                original_points = list(a.points)
                ax = a.figure.axes[0]
                a.navigate('pan')
                a.remove_button.invoke()
                assert a.removing_stars and not a.pick.get() and not a.toolbar.mode
                assert a.remove_button.cget('style') == 'Panel.Active.TButton'
                # Empty space cannot accidentally add a new candidate.
                a.select_star(SimpleNamespace(inaxes=ax,button=1,xdata=0.,ydata=0.))
                assert len(a.points)==8
                for _ in range(2):
                    point = a.points[0]
                    # Click near the circle edge in screen units, not data pixels.
                    screen = ax.transData.transform([point['x'],point['y']])
                    click = ax.transData.inverted().transform(screen+[5*a.figure.dpi/72,0])
                    a.select_star(SimpleNamespace(inaxes=ax,button=1,xdata=click[0],ydata=click[1]))
                assert len(a.points)==6 and a.removing_stars
                a.navigate('zoom')
                assert not a.removing_stars and a.toolbar.mode
                a.remove_button.invoke(); assert a.removing_stars and not a.toolbar.mode
                a.pick.set(True); a.select_mode(); assert not a.removing_stars
                a.points = original_points; a.draw_stars()
                a.match();assert a.selector.instate(['disabled']) and a.remove_button.instate(['disabled']);state=2
            elif state==2:
                assert a.solution is not None,errors
                if any(a.matches.set(item,'identifier')=='Looking up…' for item in a.matches.get_children()):
                    root.after(100,step); return
                assert a.matches['columns'][1]=='identifier'
                assert a.matches.set('1','identifier')=='V* Test star'
                assert a.matches.set('2','identifier')=='—'
                original_solution=a.solution
                assert a.layout.current is None
                a.search_button.invoke()
                root.update()
                width=a.controls_scroller.winfo_width()
                for _ in range(3):
                    app.workspaces.select(0); root.update()
                    app.workspaces.select(app.astrometry_workspace); root.update()
                    assert a.controls_scroller.itemcget(a._controls_window,'state')=='normal'
                    assert a.find_button.winfo_ismapped() and a.display_controls.winfo_ismapped()
                    assert a.controls_scroller.winfo_width()==width and a.solution is original_solution
                # Responses for earlier solutions must not overwrite this table.
                a.apply_identifiers(object(),{str(a.solution.matches[0]['source_id']):'Wrong name'})
                assert a.matches.set('1','identifier')=='V* Test star'
                canvas=a.canvas.get_tk_widget()
                assert a.selector.winfo_rooty()+a.selector.winfo_height() <= canvas.winfo_rooty()
                assert a.match_button.winfo_rooty() < canvas.winfo_rooty()
                a.search_button.invoke()
                root.update()
                assert a.layout.current is None and not a.controls_scroller.winfo_ismapped()
                # The statistics/report below the viewer retain their height on
                # small CI desktops. Check that the plot fills its own card.
                assert canvas.winfo_height() > a.viewer.winfo_height()*.6
                assert canvas.winfo_height() >= 180
                assert a.matches.winfo_rooty() > canvas.winfo_rooty()+canvas.winfo_height()
                assert a.controls_scroller.bindtags()[0] != app.sidebar_scroller.bindtags()[0]
                assert len(a.solution.matches)==8
                assert len(a.matches.get_children())==8
                assert a.save_button.instate(['!disabled'])
                assert a.copy_coords_button.instate(['disabled'])
                assert not hasattr(a,'copy_stats_button')
                assert a.copy_coords_button.cget('text')=='Copy ICRS'
                for column,button in enumerate((a.find_button,a.remove_button,a.clear_button)):
                    assert int(button.grid_info()['row'])==0
                    assert int(button.grid_info()['column'])==column+1
                a.refresh_copy_buttons()
                assert len(a._cell_copy_buttons)==24
                with patch.object(root,'clipboard_clear') as clear, patch.object(root,'clipboard_append') as copied:
                    first=str(int(a.solution.matches[0]['image_index']))
                    a._cell_copy_buttons[(first,'id')].invoke()
                    assert copied.call_args.args[0]==str(a.solution.matches[0]['source_id'])
                    assert clear.call_count==1
                    for column in ('ra','dec'):
                        for item in a.matches.get_children():
                            a._cell_copy_buttons[(item,column)].invoke()
                            assert copied.call_args.args[0]==a.matches.set(item,column)
                    assert clear.call_count==17
                    a.copy_coordinates()
                    assert copied.call_count==17  # No centre-coordinate fallback.
                # Row IDs refer to image-star numbers, not row ordering.
                row = a.solution.matches[-1]
                ax = a.figure.axes[0]
                ax.set_xlim(0,30); ax.set_ylim(0,25)
                old_view = (ax.get_xlim(), ax.get_ylim())
                a.matches.selection_set(str(int(row['image_index'])))
                a.matches.event_generate('<<TreeviewSelect>>'); root.update()
                assert a._selected_match == int(row['image_index'])
                assert a.copy_coords_button.instate(['!disabled'])
                with patch.object(root,'clipboard_clear'), patch.object(root,'clipboard_append') as copied:
                    a.copy_coords_button.invoke()
                    pasted=SkyCoord(copied.call_args.args[0],unit=(u.hourangle,u.deg))
                    assert pasted.separation(SkyCoord(row['gaia_ra']*u.deg,row['gaia_dec']*u.deg)).arcsec < .002
                a.pick.set(False)
                original_solution=a.solution
                a.select_star(SimpleNamespace(inaxes=ax,button=1,xdata=row['x'],ydata=row['y']))
                root.update()
                assert a._selected_match==int(row['image_index'])
                assert a.copy_coords_button.instate(['!disabled']) and a.solution is original_solution
                with patch.object(root,'clipboard_clear'), patch.object(root,'clipboard_append') as copied:
                    a.copy_coords_button.invoke()
                    text=copied.call_args.args[0]
                    assert len(text.split())==6 and text.split()[3].startswith('+')
                    pasted=SkyCoord(text,unit=(u.hourangle,u.deg),frame='icrs')
                    expected=SkyCoord(row['gaia_ra']*u.deg,row['gaia_dec']*u.deg)
                    assert pasted.separation(expected).arcsec < .002
                    # Aladin's space-separated syntax must preserve southern declinations.
                    saved_ra, saved_dec = row['gaia_ra'], row['gaia_dec']
                    try:
                        row['gaia_ra'], row['gaia_dec'] = 274.8441666666667, -25.402416666666667
                        a.copy_coords_button.invoke()
                        assert copied.call_args.args[0]=='18 19 22.6000 -25 24 08.700'
                    finally:
                        row['gaia_ra'], row['gaia_dec'] = saved_ra, saved_dec
                ring = next(artist for artist in a.overlays if hasattr(artist, 'get_markersize') and artist.get_markersize()==23)
                np.testing.assert_allclose([ring.get_xdata()[0],ring.get_ydata()[0]], [row['x'],row['y']])
                assert min(ax.get_xlim()) <= row['x'] <= max(ax.get_xlim())
                assert min(ax.get_ylim()) <= row['y'] <= max(ax.get_ylim())
                np.testing.assert_allclose([np.ptp(ax.get_xlim()), np.ptp(ax.get_ylim())], [30,25])
                a.toolbar.back()
                np.testing.assert_allclose([ax.get_xlim(),ax.get_ylim()],old_view)
                # Cursor uses output pixels and the fitted WCS, including parity.
                a.cursor_moved(SimpleNamespace(inaxes=ax,xdata=155.3,ydata=111.7))
                predicted = a.solution.wcs.pixel_to_world(155.3,111.7).icrs
                assert predicted.ra.to_string(unit=u.hourangle,sep=':',precision=3,pad=True) in a.coordinates.get()
                assert predicted.dec.to_string(unit=u.deg,sep=':',precision=2,pad=True,alwayssign=True) in a.coordinates.get()
                a.cursor_left(); assert 'move the pointer' in a.coordinates.get()
                # Intensity controls never invalidate science or move overlays.
                solution = a.solution
                for stretch in ('Linear','Log','Asinh','Sqrt'):
                    a.stretch.set(stretch); a.update_display()
                a.brightness.set(.2); a.contrast.set(2); a.update_display()
                a.slide_percentile('black',10); a.apply_levels()
                assert a.black_slider.get()==10
                assert a.solution is solution and a._selected_match == int(row['image_index'])
                np.testing.assert_array_equal(a.data,image)
                a.reset_display()
                assert a.black.get()=='5' and a.stretch.get()=='Asinh'
                a.navigate('pan'); assert a.toolbar.mode and not a.pick.get()
                a.pick.set(True); a.select_mode(); assert not a.toolbar.mode
                app.theme_switch.invoke();root.update()
                app.theme_switch.invoke();root.update()
                assert a.figure.axes[0].images[0].get_cmap().name=='gray'
                saved=folder/'calibrated.fits'
                with patch('pastrastack.gui_astrometry.filedialog.asksaveasfilename',return_value=str(saved)):
                    a.save()
                assert saved.is_file()
                np.testing.assert_array_equal(fits.getdata(saved),image)
                assert fits.getheader(saved)['ASTNMAT']==8
                # North-up is display-only, including markers, inverse clicks,
                # cursor readout, row selection and Home in the rotated view.
                a.north_button.invoke(); root.update()
                assert a.north_up.get() and a.solution is solution
                mirror = a.canvas._pastra_gestures.view
                mirror.button.invoke(); root.update()
                assert a.figure.axes[0].xaxis_inverted() and a.solution is solution
                assert 'east right' in a.figure.axes[0].get_xlabel()
                mirror.button.invoke(); root.update()
                assert not a.figure.axes[0].xaxis_inverted()
                assert 'east left' in a.figure.axes[0].get_xlabel()
                assert a.north_button.cget('style') == 'Panel.Active.TButton'
                view = a._view_transform.transform([row['x'], row['y']])
                ring = next(artist for artist in a.overlays if hasattr(artist, 'get_markersize') and artist.get_markersize()==23)
                np.testing.assert_allclose([ring.get_xdata()[0],ring.get_ydata()[0]], view)
                np.testing.assert_allclose(a.artists[0].get_transform().transform([row['x'],row['y']]), ax.transData.transform(view))
                a.select_star(SimpleNamespace(inaxes=ax,button=1,xdata=view[0],ydata=view[1]))
                assert a._selected_match == int(row['image_index']) and a.solution is solution
                a.cursor_moved(SimpleNamespace(inaxes=ax,xdata=view[0],ydata=view[1]))
                np.testing.assert_allclose(a._cursor_xy, [row['x'],row['y']])
                a.faint.checkbox.invoke()
                a.faint.auto.invoke()
                a.canvas.draw()
                np.testing.assert_allclose(a.faint.layers[0].get_transform().transform([row['x'], row['y']]),
                                           ax.transData.transform(view))
                a.select_star(SimpleNamespace(inaxes=ax,button=1,xdata=view[0],ydata=view[1]))
                assert a._selected_match == int(row['image_index']) and a.solution is solution
                a.faint.checkbox.invoke()
                assert a.artists[0].get_visible() and len(ax.images) == 1
                ax.set_xlim(0,20); ax.set_ylim(0,20)
                a.highlight_match()
                assert min(ax.get_xlim()) <= view[0] <= max(ax.get_xlim())
                assert min(ax.get_ylim()) <= view[1] <= max(ax.get_ylim())
                a.toolbar.home()
                np.testing.assert_allclose([*ax.get_xlim(),*ax.get_ylim()], a._view_bounds)
                np.testing.assert_array_equal(a.data,image)
                # Saving while rotated still writes the original pixels/WCS.
                with patch('pastrastack.gui_astrometry.filedialog.asksaveasfilename',return_value=str(folder/'north.fits')):
                    a.save()
                np.testing.assert_array_equal(fits.getdata(folder/'north.fits'), image)
                a.north_button.invoke()
                assert not a.north_up.get()
                assert a.north_button.cget('style') == 'Panel.TButton'
                np.testing.assert_allclose(a._view_transform.get_matrix(), np.eye(3))
                # Removal must translate the displayed point back to stack pixels.
                a.north_button.invoke()
                # Removing a reference invalidates its old calibration/table.
                a.toolbar.home()
                point = a.points[0]
                a.remove_button.invoke()
                view = a._view_transform.transform([point['x'],point['y']])
                a.select_star(SimpleNamespace(inaxes=ax,button=1,xdata=view[0],ydata=view[1]))
                assert len(a.points)==7 and a.solution is None
                assert not a.north_up.get() and a.north_button.instate(['disabled'])
                assert a.copy_coords_button.instate(['disabled']) and not a._cell_copy_buttons
                assert not a.matches.get_children() and a.save_button.instate(['disabled'])
                a.date.set('2026-03-21');assert a.solution is None
                assert a.save_button.instate(['disabled'])
                state=3;a.match();root.after(200,a.cancel)
            elif state==3:
                assert a.solution is None and a.status.get()=='Cancelled.'
                assert a._selected_match is None
                assert 'unavailable' in a.coordinates.get()
                # A saved calibrated FITS supports ICRS readout without a new fit.
                saved=folder/'calibrated.fits'
                a.images[str(saved)]='Calibrated'; a.labels['Calibrated']=str(saved)
                a.selected.set('Calibrated'); a.show_selected()
                a.cursor_moved(SimpleNamespace(inaxes=a.figure.axes[0],xdata=45.3,ydata=40.2))
                assert 'ICRS  RA' in a.coordinates.get() and 'unavailable' not in a.coordinates.get()
                assert a.north_button.instate(['!disabled'])
                a.north_button.invoke(); assert a.north_up.get()
                from pastrastack.astrometry import centroid
                a.points=[centroid(image,point) for point in xy[:2]]
                a.draw_stars()
                state=4; a.match()
            elif state==4:
                assert a.solution is not None,errors
                assert len(a.solution.matches)==2
                assert 'no independent residual check' in a.report.get()
                assert np.isnan(a.solution.reduced_chi2)
                assert a.save_button.instate(['!disabled'])
                target=folder/'two_stars.fits'
                with patch('pastrastack.gui_astrometry.filedialog.asksaveasfilename',return_value=str(target)):
                    a.save()
                assert fits.getheader(target)['ASTNMAT']==2
                assert fits.getheader(target)['ASTCHI2'] is None
                # Match through the actual button path without any orientation.
                a._orientation_hint = None
                a._header_wcs = None
                a.scale_hint.set(str(np.hypot(.31, .17)))
                a.points[0]['flux'], a.points[1]['flux'] = 100., 10.
                catalogue['phot_g_mean_mag'][:2] = [10., 12.5]
                a.invalidate(); a.draw_stars()
                assert 'provisional' in a.status.get()
                state=5; a.match()
            elif state==5:
                assert a.solution is not None, errors
                assert a.solution.provisional
                assert 'PROVISIONAL' in a.report.get() and 'ambiguous' in a.report.get()
                assert 'mirror parity is ambiguous' in a.status.get()
                assert not a.north_up.get() and a.north_button.instate(['disabled'])
                a.cursor_moved(SimpleNamespace(inaxes=a.figure.axes[0],xdata=50.,ydata=60.))
                assert 'unavailable' in a.coordinates.get()
                wcs, scale = a.measure_calibration({'path': a.current_path, 'header': a.header})
                assert wcs is None and scale > 0
                app.binary.current_path = a.current_path
                binary_wcs, refs, errors_for_binary = app.binary.calibration()
                assert not binary_wcs.has_celestial and errors_for_binary['scale_only']
                target = folder/'provisional.fits'
                with patch('pastrastack.gui_astrometry.filedialog.asksaveasfilename',return_value=str(target)):
                    a.save()
                assert fits.getheader(target)['ASTPROV']
                a.images[str(target)]='Provisional'; a.labels['Provisional']=str(target)
                a.selected.set('Provisional'); a.show_selected()
                assert a._orientation_hint is None and a._header_wcs is None
                assert a.north_button.instate(['disabled'])
                assert float(a.scale_hint.get()) > 0
                assert not errors,errors
                completed.append(True);root.destroy();return
            root.after(100,step)
        with patch('pastrastack.gaia.query_gaia',side_effect=query), \
             patch('pastrastack.simbad_names.lookup_names',return_value={'6000000000000000000':'V* Test star'}):
            root.after(100,step)
            root.after(60000,lambda:fail(RuntimeError,RuntimeError('Timeout'),None))
            root.mainloop()
        assert completed and not errors,errors
    print('GUI Gaia matching, row highlights, cursor ICRS, shared display/navigation controls, FITS export and cancellation: passed')


if __name__=='__main__':main()
