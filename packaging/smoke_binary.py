"""Exercise the Tk PSF workflow, live 3D rendering, themes and two CSV exports."""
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


def main():
    with tempfile.TemporaryDirectory(prefix='pastrastack_binary_') as folder:
        folder = Path(folder)
        yy, xx = np.indices((210, 230))
        xy = np.array([[63.35, 72.62], [69.72, 76.14]])
        ref = (156.23, 149.65)
        image = np.full(xx.shape, 80.)
        for (x, y), amp in zip([*xy, ref], [2400, 800, 4000]):
            image += amp*np.exp(-((xx-x)**2/5+(yy-y)**2/8))
        image += np.random.default_rng(42).normal(0, .1, image.shape)
        w = _wcs(np.array([.03, .04, 0, 0]), np.array([100, 100]), -1,
                 SkyCoord(20*u.deg, 30*u.deg))
        header = w.to_header()
        header['ASTSERR'] = .00001; header['ASTNERR'] = .005; header['ASTSCALE'] = .05
        header['ASTCAT'] = 'Gaia DR3'
        header['FILTER1'] = 'SDSS z'
        matches = Table(dict(image_index=[1], source_id=[6000000000000000001],
                             x=[156.23], y=[149.65], sigma_px=[.05], gaia_ra=[20.],
                             gaia_dec=[30.], residual_arcsec=[.03]))
        source = folder/'stack.fits'
        fits.HDUList([fits.PrimaryHDU(image, header), fits.BinTableHDU(matches, name='ASTROMETRY')]).writeto(source)
        import pastrastack.gui as gui
        gui.DialogHistory = lambda: DialogHistory(folder/'history.json')
        root = tk.Tk(); app = PastraStackApp(root)
        b = app.binary
        errors, completed = [], []
        def fail(exc_type, value, tb):
            traceback.print_exception(exc_type, value, tb)
            errors.append(str(value)); root.destroy()
        root.report_callback_exception = fail
        messagebox.showerror = lambda *args, **kw: errors.append(str(args))
        b.add_result({'images': [{'path': str(source), 'title': '100%'}], 'jobs': {}})
        assert folder.name in b.selected.get()
        app.workspaces.tab(app.binary_workspace, state='normal')
        app.workspaces.select(app.binary_workspace)
        assert list(b.navigation_buttons) == list(app.navigation_buttons) == list(app.astrometry.navigation_buttons)
        b.navigate('pan')
        assert b.toolbar.mode and not b.pick.get()
        b.pick.set(True); b.select_mode()
        assert not b.toolbar.mode
        assert b.automatic.get() and b.options()['automatic']
        b.advanced_button.invoke()
        assert not b.automatic.get()
        b.radius.set('16')
        assert b.fit_width.get() and b.options()['fit_psf_width']
        for role, point in [('A', xy[0]+.3), ('B', xy[1]+.3), ('PSF reference', ref)]:
            b.role.set(role)
            b.role_changed()
            b.select_star(SimpleNamespace(button=1, inaxes=b.selection_ax,
                                          xdata=point[0], ydata=point[1]))
        assert b.active_marker == 'PSF reference'
        def guides(name):
            return [p for p in b.selection_ax.patches if p.get_gid() == name]
        def check_radii(radius):
            rings = guides('target-radius')
            points = [b.points[k] for k in ('A','B','C') if k in b.points]
            assert len(rings) == len(points)
            for ring, point in zip(rings, points):
                np.testing.assert_allclose(ring.center, point)
                assert ring.radius == radius and not ring.get_fill()
            assert f'{radius:g} px' in b.fit_radii_button.cget('text')
            box, = guides('target-cutout')
            return box.get_bbox().bounds
        check_radii(20)
        b.measurement_type.set('Fake triple')
        b.type_changed()
        assert b.role.get() == 'C'
        b.select_star(SimpleNamespace(button=1, inaxes=b.selection_ax, xdata=57., ydata=69.))
        assert b.measurement_type.get() == 'Fake triple' and 'C' in b.points
        check_radii(20)
        b.measurement_type.set('Close binary')
        b.type_changed()
        assert 'C' not in b.points
        np.testing.assert_allclose(b.points['PSF reference'], ref, atol=.02)
        old = np.array(b.points['A'])
        b.pick_existing_marker(SimpleNamespace(xdata=old[0], ydata=old[1]))
        assert b.active_marker == 'A'
        b.nudge_marker(SimpleNamespace(key='right'))
        np.testing.assert_allclose(b.points['A'], old+[.2,0])
        b.nudge_marker(SimpleNamespace(key='left'))
        np.testing.assert_allclose(b.points['A'], old)
        view = b.plot_canvases['selection']._pastra_gestures.view
        view.button.invoke(); root.update()
        assert view.button.cget('text') == 'Mirror: on'
        assert view.button.cget('style') == 'Panel.Active.TButton'
        assert b.selection_ax.xaxis_inverted()
        b.nudge_marker(SimpleNamespace(key='left'))
        np.testing.assert_allclose(b.points['A'], old+[.2,0])
        check_radii(20)
        b.nudge_marker(SimpleNamespace(key='right'))
        np.testing.assert_allclose(b.points['A'], old)
        view.button.invoke(); root.update()
        assert not b.selection_ax.xaxis_inverted()
        b.active_marker = 'PSF reference'; b.draw_markers()
        assert len(b.plot_tabs.tabs()) == 5
        assert b.plot_tabs.index(b.plot_pages['model3d']) == b.plot_tabs.index(b.plot_pages['model'])+1
        assert str(b.plot_pages['selection']) not in b.plot_tabs.tabs()
        assert all(len(figure.axes) == 1 for figure in b.plot_figures.values())
        assert len(b.selection_ax.lines) == 4, (len(b.selection_ax.lines), b.points, b.active_marker)  # A, B and reference share one image.
        b.selection_ax.set_xlim(40, 90); b.selection_ax.set_ylim(50, 100)
        b.role.set('A'); b.role_changed()
        np.testing.assert_allclose(b.selection_ax.get_xlim(), [40, 90])
        # The external reference stays in a collapsible inset; target stays put.
        external = folder/'reference.fits'
        y2, x2 = np.indices((100, 110))
        reference_image = 80+4000*np.exp(-((x2-42.3)**2/5+(y2-51.2)**2/8))
        reference_header = header.copy()
        reference_header['ASTSCALE'] = .025
        fits.writeto(external, reference_image, reference_header)
        with patch('pastrastack.gui_binary.filedialog.askopenfilename', return_value=str(external)):
            b.open_psf_file()
        root.update()
        assert np.isclose(b.options()['psf_scale_ratio'], .5)
        b.scale_ratio.set('0.4')
        b.fit_radius.set('')
        assert not guides('target-radius') and not guides('target-cutout')
        b.fit_radius.set('14')
        bounds = check_radii(14)
        b.search.set('4.5')
        np.testing.assert_allclose(check_radii(14), np.asarray(bounds)+[-1,-1,2,2])
        b.search.set('4')
        b.fit_radius.set('512')
        np.testing.assert_allclose(check_radii(512), [-.5,-.5,image.shape[1],image.shape[0]])
        b.fit_radius.set('14')
        assert b.options()['psf_scale_ratio'] == .4 and b.options()['fit_radius'] == 14
        picker = b.reference_picker
        assert picker.panel.winfo_ismapped() and not picker.collapsed
        assert all(c.winfo_ismapped() for c in picker._corners)
        assert picker._corners[0].winfo_x() == 0
        assert picker._corners[-1].winfo_x() + 16 == picker.panel.winfo_width()
        assert len(b.selection_ax.lines) == 2
        np.testing.assert_array_equal(b.selection_ax.images[0].get_array(), image)
        np.testing.assert_array_equal(picker.ax.images[0].get_array(), reference_image)
        np.testing.assert_allclose(b.selection_ax.get_xlim(), [40, 90])
        # Clicking target while external reference is active cannot set wrong coordinates.
        b.select_star(SimpleNamespace(button=1, inaxes=b.selection_ax, xdata=42.3, ydata=51.2))
        assert 'PSF reference' not in b.points
        click = SimpleNamespace(button=1, inaxes=picker.ax, xdata=42.3, ydata=51.2)
        picker.navigate('pan'); picker.pick(click)
        assert 'PSF reference' not in b.points
        picker.select_mode(); picker.pick(click)
        np.testing.assert_allclose(b.points['PSF reference'], [42.3, 51.2], atol=.02)
        assert len(picker.ax.lines) == 2 and len(b.selection_ax.lines) == 2
        reference_before = np.array(b.points['PSF reference'])
        b.nudge_marker(SimpleNamespace(key='up'), external=True)
        np.testing.assert_allclose(b.points['PSF reference'], reference_before+[0,.2])
        b.nudge_marker(SimpleNamespace(key='down'), external=True)
        reference_xy = b.points['PSF reference']
        # An external reference role must not block selecting target markers.
        b.role.set('PSF reference')
        old_a = b.points['A']
        b.select_star(SimpleNamespace(button=1, inaxes=b.selection_ax,
                                     xdata=old_a[0], ydata=old_a[1]))
        assert b.active_marker == 'A'
        assert b.points['A'] == old_a
        b.active_marker = 'PSF reference'
        b.role.set('PSF reference')
        b.draw_markers()
        picker.ax.set_xlim(30, 55); picker.ax.set_ylim(40, 65)
        picker.toggle_button.invoke(); root.update()
        assert picker.collapsed and not picker.body.winfo_ismapped()
        assert not picker.panel.winfo_ismapped() and b.restore_reference.winfo_ismapped()
        assert b.points['PSF reference'] == reference_xy
        b.restore_reference.invoke(); root.update()
        assert picker.body.winfo_ismapped()
        np.testing.assert_allclose(picker.ax.get_xlim(), [30, 55])
        assert picker.panel.winfo_x()+picker.panel.winfo_width() <= b.selection_pane.winfo_width()
        # A bad replacement must leave the entire measurement setup intact.
        wrong = folder/'reference_SDSSi__000.fits'
        fits.writeto(wrong, reference_image)
        before = b.points.copy()
        assert 'SDSSz' in b.reference_button.cget('text')
        with patch('pastrastack.gui_binary.filedialog.askopenfilename', return_value=str(wrong)):
            b.open_psf_file()
        error = errors.pop()
        assert 'SDSSz' in error and 'SDSSi' in error
        assert b.psf_path == str(external.resolve()) and b.points == before
        # Reloading and cancellation retain the current reference selection.
        with patch('pastrastack.gui_binary.filedialog.askopenfilename', return_value=''):
            b.open_psf_file()
        assert b.points['PSF reference'] == reference_xy
        components = {key: b.points[key] for key in ('A', 'B')}
        b.change_reference_button.invoke(); root.update()
        assert b.role.get() == 'PSF reference' and not picker.collapsed
        assert all(b.points[key] == value for key, value in components.items())
        # Native canvas callbacks exercise drag wiring, including mirrored views.
        from matplotlib.backend_bases import MouseEvent
        def drag_marker(canvas, ax, point, offset):
            for name, position in [('button_press_event', point),
                                   ('motion_notify_event', np.array(point)+offset),
                                   ('button_release_event', np.array(point)+offset)]:
                canvas.callbacks.process(name, MouseEvent(name, canvas, *ax.transData.transform(position), button=1))
        target_canvas = b.plot_canvases['selection']
        target_canvas._pastra_gestures.view.button.invoke(); root.update()
        drag_marker(target_canvas, b.selection_ax, components['A'], [1.2, -.8])
        np.testing.assert_allclose(b.points['A'], np.array(components['A'])+[1.2, -.8], atol=1e-8)
        assert b._marker_drag is None and b.points['B'] == components['B']
        drag_marker(target_canvas, b.selection_ax, b.points['A'], [-1.2, .8])
        target_canvas._pastra_gestures.view.button.invoke(); root.update()
        picker.canvas._pastra_gestures.view.button.invoke(); root.update()
        drag_marker(picker.canvas, picker.ax, reference_xy, [1.5, 1.])
        np.testing.assert_allclose(b.points['PSF reference'], np.array(reference_xy)+[1.5, 1.], atol=1e-8)
        drag_marker(picker.canvas, picker.ax, b.points['PSF reference'], [-1.5, -1.])
        picker.canvas._pastra_gestures.view.button.invoke(); root.update()
        # A new reference file and star keep target markers and the target view.
        another = folder/'another_reference.fits'
        fits.writeto(another, reference_image, reference_header)
        for path in (another, external):
            target_view = (b.selection_ax.get_xlim(), b.selection_ax.get_ylim())
            with patch('pastrastack.gui_binary.filedialog.askopenfilename', return_value=str(path)):
                picker.change_file_button.invoke()
            assert 'PSF reference' not in b.points
            np.testing.assert_allclose([b.points['A'], b.points['B']], list(components.values()), atol=1e-8)
            np.testing.assert_allclose([b.selection_ax.get_xlim(), b.selection_ax.get_ylim()], target_view)
            picker.pick(SimpleNamespace(button=1, inaxes=picker.ax, xdata=42.3, ydata=51.2))
        reference_xy = b.points['PSF reference']
        b.set_busy(True); picker.pick(SimpleNamespace(button=1, inaxes=picker.ax, xdata=5, ydata=5))
        assert b.points['PSF reference'] == reference_xy
        b.set_busy(False)
        app.theme_switch.invoke(); root.update()
        app.theme_switch.invoke(); root.update()
        b.role.set('A'); b.role_changed()
        assert len(b.selection_ax.lines) == 2
        np.testing.assert_allclose(b.selection_ax.get_xlim(), [40, 90])
        np.testing.assert_array_equal(b.selection_ax.images[0].get_array(), image)
        b.same_psf()
        root.update()
        assert not picker.panel.winfo_ismapped()
        assert b.options()['psf_scale_ratio'] is None and b.ratio_entry.cget('state') == 'disabled'
        b.select_star(SimpleNamespace(button=1, inaxes=b.selection_ax, xdata=ref[0], ydata=ref[1]))
        assert len(b.selection_ax.lines) == 4 and b.psf_data is None
        b.toolbar.home()
        np.testing.assert_allclose(b.selection_ax.get_xlim(), [-.5, image.shape[1]-.5])
        b.auto_button.invoke()
        assert b.options()['automatic']
        assert not guides('target-radius') and not guides('target-cutout')
        b.fit()
        assert b.busy and b.selector.instate(['disabled'])
        def finish():
            if b.busy:
                root.after(100, finish); return
            assert b.result is not None, errors
            fit = b.result
            bounds = check_radii(fit.metadata['fit_radius_pixel'])
            np.testing.assert_allclose(bounds, [fit.origin[0]-.5, fit.origin[1]-.5,
                                                fit.data.shape[1], fit.data.shape[0]])
            b.fit_radii_button.invoke()
            assert not guides('target-radius') and not guides('target-cutout')
            assert b.result is fit and len(b.selection_ax.patches) == 1
            b.fit_radii_button.invoke()
            np.testing.assert_allclose(check_radii(fit.metadata['fit_radius_pixel']),bounds)
            assert b.result is fit
            np.testing.assert_allclose(b.result.positions, xy, atol=.01)
            assert len(b.measurements.get_children()) == 1
            # Missing WCS must not hide measurements that are in pixel/flux units.
            with patch.object(b, 'calibration', return_value=(None, None, {})):
                b.show_measurements()
            row = b.measurements.item(b.measurements.get_children()[0], 'values')
            assert row[0] == 'A–B' and 'calibration' in row[2]
            assert 'pixels' in b.measurements.heading('sep', 'text')
            assert float(row[3].split()[0]) > 0
            b.show_measurements()
            assert b.measurements.heading('sep', 'text') == 'Separation (arcsec)'
            assert b.preview is not None and b._surface_dirty and not b.surface_ax.collections
            root.update_idletasks()
            assert b.details_button.winfo_ismapped(), (b.quality.get(), b.details_button.grid_info())
            b.details_button.invoke()
            root.update()
            details = b.details_window
            assert details.winfo_ismapped()
            b.details_button.invoke()
            assert details is b.details_window
            with patch.object(b, 'calibration', return_value=(None, None,
                    dict(provisional=True, calibration_scale=.05))):
                b.show_measurements()
                b.show_quality(fit)
                assert 'provisional' in b.measurements.heading('sep', 'text')
                assert 'Requires north' in b.measurements.item(b.measurements.get_children()[0], 'values')[2]
            b.show_measurements()
            assert 'provisional' not in b.measurements.heading('sep', 'text')
            # Preview stays visible beside equally sized, tabbed results.
            for key, page in b.plot_pages.items():
                if key == 'selection': continue
                b.plot_tabs.select(page); b.plot_changed(); root.update()
                assert b.figure is b.plot_figures[key]
                assert b.canvas is b.plot_canvases[key] and b.toolbar is b.plot_toolbars[key]
                assert b.plot_canvases['selection'].get_tk_widget().winfo_ismapped()
                assert b.canvas.get_tk_widget().winfo_ismapped()
                assert abs(b.selection_pane.winfo_width()-b.results_pane.winfo_width()) <= 1
                assert len(b.figure.axes) == 1
                assert b.figure.axes[0].get_subplotspec().get_gridspec().get_geometry() == (1, 1)
            assert b.surface_ax.collections and not b._surface_dirty
            b.draw_residual(b.preview)
            assert not b._surface_dirty
            np.testing.assert_allclose(b.surface_ax.collections[0].get_clim(),
                                       b.residual_ax.images[0].get_clim())
            geometry = root.geometry()
            b.plot_tabs.select(b.plot_pages['model3d'])
            root.update()
            assert b.model3d_ax.collections and b.model3d_ax is not b.surface_ax
            assert b.model_filter_button.winfo_ismapped()
            assert b.model_filtered.get() == bool(fit.highpass_fwhm)
            assert b.model_filter_button.instate(['!disabled' if fit.highpass_fwhm else 'disabled'])
            assert [text.get_text() for text in b.model3d_ax.texts] == ['A', 'B']
            assert b.model3d_ax.collections[0].get_cmap().name == 'viridis'
            zz = b.preview['model']
            np.testing.assert_allclose(b.model3d_ax.collections[0].get_clim(), [np.nanmin(zz), np.nanmax(zz)])
            b.model3d_ax.view_init(elev=49, azim=123)
            b.draw_residual(b.preview)
            np.testing.assert_allclose([b.model3d_ax.elev, b.model3d_ax.azim], [49,123])
            if fit.highpass_fwhm:
                before = b.model3d_ax.get_xlim()
                b.model_filter_button.invoke()
                assert 'Unfiltered' in b.model3d_ax.get_title()
                np.testing.assert_allclose(b.model3d_ax.get_xlim(), before)
                np.testing.assert_allclose([b.model3d_ax.elev, b.model3d_ax.azim], [49,123])
                raw = fit.unfiltered_model
                np.testing.assert_allclose(b.model3d_ax.collections[0].get_clim(), [np.nanmin(raw), np.nanmax(raw)])
                b.model_filter_button.invoke()
                assert 'Filtered' in b.model3d_ax.get_title()
                assert b.result is fit
                np.testing.assert_array_equal(b.preview['model'], zz)
            with patch.object(b.plot_toolbars['model3d'], 'save_figure') as save_active:
                b.navigation_buttons['Save image'].invoke()
                save_active.assert_called_once()
            b.plot_figures['model3d'].savefig(folder/'model-surface.png', dpi=100)
            root.geometry('1180x760'); root.update()
            assert abs(b.selection_pane.winfo_width()-b.results_pane.winfo_width()) <= 1
            for key in ('selection', b.result_plot_key()):
                height = b.plot_canvases[key].get_tk_widget().winfo_height()
                dimensions = (key, height, b.plot_area.winfo_height(), str(root.tk.call('tk', 'scaling')))
                print('Small-window plot dimensions (pane, canvas, area, Tk scaling):', dimensions, flush=True)
                assert height >= 180 and height > b.plot_area.winfo_height()*.6, ('Plot collapsed behind controls', dimensions)
            root.geometry(geometry); root.update()
            b.plot_tabs.select(b.plot_pages['data']); b.plot_changed()
            target_view = b.selection_ax.get_xlim()
            b.data_ax.set_xlim(10, 25); b.data_ax.set_ylim(12, 27)
            b.toolbar.push_current()
            b.draw_residual(b.preview)
            np.testing.assert_allclose(b.data_ax.get_xlim(), [10, 25])
            assert b.plot_tabs.select() == str(b.plot_pages['data'])
            b.toolbar.home()
            np.testing.assert_allclose(b.data_ax.get_xlim(), [-.5, b.preview['data'].shape[1]-.5])
            np.testing.assert_allclose(b.selection_ax.get_xlim(), target_view)
            with patch.object(b.plot_toolbars['data'], 'save_figure') as save_active:
                b.navigation_buttons['Save image'].invoke()
                save_active.assert_called_once()
            b.pick.set(True); b.select_mode()
            assert b.figure is b.plot_figures['selection']
            assert b.plot_tabs.select() == str(b.plot_pages['data'])
            b.navigation_pane.set('results'); b.navigation_pane_changed()
            assert b.toolbar is b.plot_toolbars['data']
            b.plot_pressed('selection', SimpleNamespace(button=3, inaxes=b.selection_ax, xdata=0, ydata=0))
            assert b.navigation_pane.get() == 'selection' and b.toolbar is b.plot_toolbars['selection']
            result = b.result
            assert result.metadata['fit_psf_width']
            assert abs(result.psf_width_scale-1.) < .005
            assert 'PSF width' in b.report.get()
            assert b.capture_job()['fit_psf_width']
            positions = result.positions.copy()
            residual = b.preview['residual'].copy()
            for stretch in ('Linear', 'Log', 'Asinh', 'Sqrt'):
                b.stretch.set(stretch); b.update_display()
            b.brightness.set(.2); b.contrast.set(2); b.update_display()
            b.slide_percentile('black', 10); b.apply_levels()
            b.palette.set('viridis'); b.update_display()
            assert b.data_ax.images[0].norm is b.model_ax.images[0].norm
            assert all(a.get_cmap().name == 'viridis' for a in b.artists)
            # A new live preview keeps the chosen controls and fit/model limits.
            b.draw_residual(b.preview)
            assert b.stretch.get() == 'Sqrt' and b.black_slider.get() == 10
            assert b.data_ax.images[0].norm is b.model_ax.images[0].norm
            assert b.result is result
            np.testing.assert_array_equal(result.positions, positions)
            np.testing.assert_array_equal(b.data, image)
            np.testing.assert_array_equal(b.preview['residual'], residual)
            assert b.residual_ax.images[0].get_clim()[0] == -b.residual_ax.images[0].get_clim()[1]
            b.palette.set('gray'); b.reset_display()
            assert b.black.get() == '5' and b.brightness.get() == 0
            app.theme_switch.invoke(); root.update()
            app.theme_switch.invoke(); root.update()
            assert b.residual_ax.images[0].get_cmap().name == 'RdBu_r'
            assert b.surface_ax.collections[0].get_cmap().name == 'RdBu_r'
            from matplotlib.colors import to_rgba
            assert to_rgba(b.selection_ax.lines[0].get_markeredgecolor()) == to_rgba('#00a6c8')
            log = folder/'log.csv'
            b.system_id.set('Zeta')
            with patch('pastrastack.gui_binary.filedialog.asksaveasfilename', return_value=str(log)):
                b.csv_button.invoke()
            b.system_id.set('alpha')
            with patch('pastrastack.gui_binary.filedialog.askopenfilename', return_value=str(log)), \
                    patch.object(b, 'calibration', return_value=(None, None, {})):
                b.append_button.invoke()
            log_pairs = Table.read(log, format='ascii.csv')
            assert list(log_pairs['system_id']) == ['alpha', 'Zeta']
            assert list(log_pairs['calibration_mode']) == ['pixel_only', 'celestial_wcs']
            assert log_pairs['observation_folder'][0] == folder.name
            saved = folder/'measurements'
            with patch('pastrastack.gui_binary.filedialog.asksaveasfilename', return_value=str(saved)):
                b.export()
            assert (saved/'binary_measurements.csv').is_file(), errors
            pairs = Table.read(saved/'binary_measurements.csv', format='ascii.csv')
            assert pairs['psf_width_scale'][0] == result.psf_width_scale
            refs = Table.read(saved/'reference_stars.csv', format='ascii.csv')
            assert list(refs['role']) == ['astrometric_reference', 'empirical_psf']
            assert '6000000000000000001' in (saved/'reference_stars.csv').read_text()
            b.figure.savefig(folder/'binary-workbench.png', dpi=140)
            assert b.result.metadata['fit_quality'] == 'Good' and 'Good' in b.quality.get()
            assert pairs['fit_quality'][0] == 'Good'
            b.advanced_button.invoke()
            assert not details.winfo_exists() and not b.details_button.grid_info()
            assert not b.model3d_ax.collections
            assert int(b.radius.get()) == result.radius and not b.quality.get()
            b.fit_width.set(False); assert b.result is None
            assert not b.options()['fit_psf_width']
            b.smoothing.set('0')
            assert all(btn.instate(['disabled']) for btn in b.export_buttons)
            b.plot_tabs.select(b.plot_pages['model3d'])
            b.fit()
            root.after(100, unfiltered_done)
        def unfiltered_done():
            if b.busy:
                root.after(100, unfiltered_done)
                return
            assert b.result is not None and b.result.highpass_fwhm == 0, errors
            assert not b.model_filtered.get() and b.model_filter_button.instate(['disabled'])
            assert 'Unfiltered' in b.model3d_ax.get_title()
            np.testing.assert_array_equal(b.result.unfiltered_model, b.result.model)
            b.fit(); b.cancel()
            root.after(150, cancelled)
        def cancelled():
            if b.busy:
                root.after(100, cancelled); return
            assert b.result is None and b.status.get() == 'Cancelled.'
            assert not errors, errors
            completed.append(True); root.destroy()
        root.after(100, finish)
        root.after(60000, lambda: fail(RuntimeError, RuntimeError('Timeout'), None))
        root.mainloop()
        assert completed and not errors, errors
    print('GUI PSF selection, fit, live 3D residuals, themes, calibrated CSV export, invalidation and cancellation: passed')


if __name__ == '__main__': main()
