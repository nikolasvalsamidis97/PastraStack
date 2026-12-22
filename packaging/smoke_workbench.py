"""Run with a graphical desktop: preview, stack, diagnostics, and watched queue.

Uses temporary synthetic data and preferences. Run from an installed/editable
checkout with the plot extra. The ordinary pytest suite remains headless.
"""

from pathlib import Path
import tempfile
import tkinter as tk
from tkinter import messagebox
import traceback

import numpy as np
from astropy.io import fits

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def main():
    with tempfile.TemporaryDirectory(prefix='pastrastack_gui_check_') as temporary:
        folder = Path(temporary).resolve()
        yy, xx = np.indices((80,80))
        cube = np.stack([100+2000*np.exp(-((xx-40-d)**2+(yy-40)**2)/5) for d in np.linspace(-2,2,12)])
        fits.writeto(folder/'science.fits', cube)
        batch = folder/'batch'
        batch.mkdir()
        for name in ('first', 'second'):
            fits.writeto(batch/f'{name}.fits', cube)
        incoming = folder/'incoming'
        incoming.mkdir()
        root = tk.Tk()
        # Patch before constructing the app, so browsing cannot alter user history.
        import pastrastack.gui as gui
        gui.DialogHistory = lambda: DialogHistory(folder/'history.json')
        app = PastraStackApp(root)
        assert app.storage.get() == 'Compact'
        assert app.workspaces.tab(app.align_workspace, 'text') == 'Align and stack'
        assert app.workspaces.tab(app.astrometry_workspace, 'text') == 'Astrometric calibration'
        assert app.workspaces.tab(app.astrometry_workspace, 'state') == 'normal'
        errors, done = [], []
        def fail(exc_type, value, tb):
            errors.append(str(value))
            traceback.print_exception(exc_type, value, tb)
            if app.watching:
                app.stop_watch()
            if app.busy:
                app.cancel()
            root.destroy()
        root.report_callback_exception = fail
        def error(*args, **kwargs):
            raise RuntimeError(str(args))
        messagebox.showerror = error
        app.set_source(str(folder/'science.fits'))
        state = 0
        def step():
            nonlocal state
            if app.busy:
                root.after(100, step)
                return
            if state == 0:
                assert app.preview_info['count'] == 12
                assert app.workspaces.tab(app.astrometry_workspace, 'state') == 'normal'
                assert app.stack_all.get()
                assert not app.observation_list.winfo_manager()
                assert app.selected_observations() is None
                assert Path(app.output.get()).parent == folder
                assert Path(app.output.get()).name == 'PastraStack_results'
                assert app.observation_selector.winfo_manager() == 'grid'
                assert int(app.groups_entry.grid_info()['row']) > int(app.observation_selector.grid_info()['row'])
                assert list(app.navigation_buttons) == ['Save image']
                assert app.plot_settings.master is app.layout.settings_canvas
                assert app.layout.current == 'setup' and app.layout.settings_canvas.winfo_ismapped()
                assert app.display_controls.master is app.plot_settings
                assert app.image_toolbar_frame.master is app.plot_settings
                assert app.new_settings_panel.winfo_manager() == 'grid'
                assert app.layout.settings_canvas.winfo_manager() == 'grid'
                assert app.observation_selector.instate(['readonly'])
                assert app.observation_selection.get() == app.preview_selected.get()
                if not app.browser.tree.exists(str(folder/'science.fits')):
                    root.after(100, step)
                    return
                automatic = app.output.get()
                assert app.browser.result_name_entry.winfo_manager() == 'pack'
                app.browser.result_name.set('My_stacks')
                assert app.browser.save_here.get()
                assert Path(app.output.get()) == folder/'My_stacks'
                app.browser.result_name.set('../invalid')
                try:
                    app.browser.validate_output()
                except ValueError:
                    pass
                else:
                    raise AssertionError('Invalid automatic result name accepted')
                app.browser.result_name.set('PastraStack_results')
                assert app.output.get() == automatic
                # Exercise choosing a working folder and cancelling without opening a native dialog.
                from unittest.mock import patch
                with patch('pastrastack.gui_browser.filedialog.askdirectory', return_value=str(incoming)) as chooser:
                    app.browser.choose_folder_button.invoke()
                assert chooser.call_args.kwargs['initialdir'] == str(folder)
                assert app.browser.directory == incoming
                assert app.browser.working_folder.get() == 'Working folder: incoming'
                assert app.source == str(folder/'science.fits')
                with patch('pastrastack.gui_browser.filedialog.askdirectory', return_value=''):
                    app.browser.choose_working_folder()
                assert app.browser.directory == incoming
                app.browser.navigate(folder)
                custom = folder/'custom_output'
                custom.mkdir()
                assert app.browser.save_here.get()
                assert not app.browser.output_selector.winfo_manager()
                app.browser.save_here.set(False)
                app.browser.toggle_save_here()
                assert app.browser.output_selector.winfo_manager() == 'pack'
                app.browser.output_selector.navigate(custom)
                app.browser.output_selector.name.set('my_stack')
                assert Path(app.output.get()) == custom/'my_stack'
                assert app.browser.directory == folder  # Output browsing is independent.
                app.browser.output_selector.name.set('../invalid')
                try:
                    app.browser.validate_output()
                except ValueError:
                    pass
                else:
                    raise AssertionError('Invalid result name accepted')
                app.browser.output_selector.name.set('my_stack')
                app.browser.save_here.set(True)
                app.browser.toggle_save_here()
                assert not app.browser.output_selector.winfo_manager()
                assert Path(app.output.get()) == folder/'my_stack'
                assert app.browser.result_name_entry.winfo_manager() == 'pack'
                app.browser.save_here.set(False)
                app.browser.toggle_save_here()
                assert Path(app.output.get()) == custom/'my_stack'
                app.alignment.set('No alignment')
                app.alignment_changed()
                assert not app.pick_anchors.get()
                assert 'No alignment' in app.anchor_hint.get()
                assert app.stack_job()['options']['alignment'] == 'none'
                app.alignment.set('Single star · translation')
                app.alignment_changed()
                # Let the output-selector/layout changes map the controls
                # before asking a visibility-sensitive tooltip to appear.
                root.update_idletasks()
                tooltip = app.output_scale_label.help_tip
                tooltip.show()
                root.update_idletasks()
                assert tooltip.window is not None, ('Tooltip visibility', tooltip.widget.winfo_viewable(), root.geometry())
                assert '0.5 gives twice' in tooltip.text
                tooltip.hide()
                assert tooltip.window is None
                original_pixels = app.arrays[0].copy()
                original_limits = app.figure.axes[0].get_xlim()
                original_field = app.browser.result_name_entry.cget('background')
                root.update_idletasks()
                style = app.theme.style
                normal_theme = style.theme_use()
                names = ['.', 'TButton', 'Primary.TButton', 'TCheckbutton', 'TNotebook.Tab',
                         'TCombobox', 'Treeview', 'Horizontal.TScale', 'Vertical.TScrollbar']
                def configuration(name):
                    # Tk can return equivalent padding as either 2 or [2] after drawing.
                    return {key: ' '.join(map(str, value)) if isinstance(value, (list, tuple)) else str(value)
                            for key, value in (style.configure(name) or {}).items()}
                normal_styles = {name: (configuration(name), style.map(name), style.layout(name))
                                 for name in names if name != '.'}
                normal_defaults = style.configure('.')
                normal_button_size = (app.browser.choose_folder_button.winfo_reqwidth(),
                                      app.browser.choose_folder_button.winfo_reqheight())
                app.theme_switch.invoke()
                root.update()
                assert style.theme_use() != normal_theme
                assert app.observation_mode.get()
                assert app.history.locations['appearance'] == 'observation'
                assert app.browser.result_name_entry.cget('background') == '#200606'
                assert app.artists[0].get_cmap().name == 'pastrastack_observation'
                tooltip.show()
                assert tooltip.window.winfo_children()[0].cget('background') == '#200606'
                tooltip.hide()
                app.theme_switch.invoke()
                root.update()
                assert style.theme_use() == normal_theme
                assert style.configure('.') == normal_defaults
                restored = {name: (configuration(name), style.map(name), style.layout(name))
                            for name in normal_styles}
                assert restored == normal_styles, {name: (normal_styles[name], restored[name])
                                                    for name in normal_styles if normal_styles[name] != restored[name]}
                assert (app.browser.choose_folder_button.winfo_reqwidth(),
                        app.browser.choose_folder_button.winfo_reqheight()) == normal_button_size
                assert app.browser.result_name_entry.cget('background') == original_field
                assert app.artists[0].get_cmap().name == app.palette.get()
                np.testing.assert_array_equal(app.arrays[0], original_pixels)
                assert app.figure.axes[0].get_xlim() == original_limits
                for _ in range(3):
                    app.theme_switch.invoke()
                    root.update()
                    app.theme_switch.invoke()
                    root.update()
                    assert style.theme_use() == normal_theme
                    assert style.configure('.') == normal_defaults
                app.theme_switch.invoke()  # New plots and worker results must remain red.
                app.method.set('Mean')
                app.groups.set('5, auto, 100')
                app.output.set(str(folder/'result'))
                app.start_stack()
                state = 1
            elif state == 1:
                assert app.jobs and len(app.quality_figure.axes) == 4
                assert app.layout.current is None and not app.preview_bar.winfo_ismapped()
                assert app.settings_scroller.itemcget(app.settings_content, 'window') == str(app.sidebar_contents)
                assert app.saved_settings_panel.winfo_manager() == 'grid'
                assert not app.new_settings_panel.winfo_manager()
                assert app.layout.settings_canvas.winfo_manager() == 'grid'
                assert 'Outlier rejection: Off' in app.saved_details.get()
                assert 'Auto · ' in app.saved_details.get()
                assert 'Auto' in app.figure.axes[1].get_title()
                app.groups.set('5, 30, 100')
                app.show_settings_panel(False)
                assert app.new_settings_panel.winfo_manager() == 'grid'
                assert not app.saved_settings_panel.winfo_manager()
                assert app.layout.settings_canvas.winfo_manager() == 'grid'
                app.show_settings_panel(True)
                assert app.workspaces.tab(app.astrometry_workspace, 'state') == 'normal'
                app.workspaces.select(app.astrometry_workspace)
                root.update()
                np.testing.assert_array_equal(app.astrometry.data, fits.getdata(app.astrometry.current_path))
                assert app.astrometry.figure.axes[0].images[0].get_cmap().name == 'pastrastack_observation'
                original_calibration_path = app.astrometry.current_path
                assert len(app.astrometry.images) == 3
                assert len(app.comparison_figure.axes) == 2
                assert app.artists[0].get_cmap().name == 'pastrastack_observation'
                assert all(image.get_cmap().name == 'pastrastack_observation'
                           for axis in app.comparison_figure.axes for image in axis.images)
                app.theme_switch.invoke()
                assert app.astrometry.figure.axes[0].images[0].get_cmap().name == 'gray'
                assert app.astrometry.current_path == original_calibration_path
                app.workspaces.select(app.align_workspace)
                assert app.artists[0].get_cmap().name == app.palette.get()
                assert all(image.get_cmap().name == 'gray'
                           for axis in app.comparison_figure.axes for image in axis.images)
                app.tabs.select(2)
                app.set_source(str(batch))
                state = 10
            elif state == 10:
                assert len(app.observation_choices) == 2
                assert tuple(app.observation_selector['values']) == tuple(app.preview_jobs)
                app.observation_selection.set(list(app.preview_jobs)[1])
                app.observation_selector.event_generate('<<ComboboxSelected>>')
                assert app.busy
                assert app.observation_selector.instate(['disabled'])
                state = 101
            elif state == 101:
                assert app.preview_selected.get() == list(app.preview_jobs)[1]
                assert app.preview_info['index'] == 0
                assert app.workspaces.tab(app.astrometry_workspace, 'state') == 'normal'
                assert app.astrometry.data is not None  # New raw input keeps the saved stack available.
                app.stack_all_button.invoke()
                assert app.observation_list.winfo_manager() == 'grid'
                for button in app.observation_buttons:
                    button.invoke()
                try:
                    app.stack_job()
                except ValueError as exc:
                    assert 'at least one observation' in str(exc)
                else:
                    raise AssertionError('Empty observation selection accepted')
                app.observation_buttons[1].invoke()
                assert app.selected_observations() == [list(app.preview_jobs)[1]]
                # Preview navigation and theme switches must preserve the subset.
                app.theme_switch.invoke()
                root.update()
                app.theme_switch.invoke()
                app.move_preview(1)
                state = 11
            elif state == 11:
                assert app.preview_info['index'] == 1
                assert app.selected_observations() == [list(app.preview_jobs)[1]]
                app.stack_all_button.invoke()
                assert app.selected_observations() is None
                app.stack_all_button.invoke()
                assert len(app.selected_observations()) == 1
                app.browser.save_here.set(True)
                app.browser.toggle_save_here()
                app.start_stack()
                assert all(button.instate(['disabled']) for button in app.observation_buttons)
                state = 12
            elif state == 12:
                assert set(app.jobs) == set(app.selected_observations())
                assert tuple(app.observation_selector['values']) == tuple(f'batch / {name}' for name in app.jobs)
                # Choosing saved observations must not compute absent groups.
                from unittest.mock import patch
                with patch.object(app, 'start_job') as open_job:
                    app.observation_selector.event_generate('<<ComboboxSelected>>')
                assert open_job.call_args.args[0]['create_groups'] is False
                assert open_job.call_args.args[0]['keep_batch'] is True
                assert len(app.astrometry.images) == 6
                app.astrometry.selected.set(list(app.astrometry.labels)[-1])
                app.astrometry.show_selected()
                assert str(batch) in app.astrometry.current_path
                assert len(list(batch.glob('*/batch.json'))) == 1
                app.stack_all_button.invoke()
                app.browser.save_here.set(False)
                app.browser.toggle_save_here()
                app.set_source(str(incoming))
                state = 2
            elif state == 2:
                assert not app.browser.save_here.get()  # Explicit output edits persist across input changes.
                app.browser.save_here.set(True)
                app.browser.toggle_save_here()
                assert app.output.get() == app.browser.default_output
                assert 'Empty observing folder' in app.summary.get()
                assert Path(app.output.get()) == incoming/'result'
                app.output.set(str(folder/'watched_results'))
                app.toggle_watch()
                assert app.watching
                state = 3
            elif state == 3:
                if app.watch_status.get().startswith('0 queued'):
                    # Atomic completion handoff, after baseline inventory finishes.
                    fits.writeto(incoming/'new.tmp', cube)
                    (incoming/'new.tmp').rename(incoming/'new.fits')
                    state = 4
            elif state == 4:
                saved = list((folder/'watched_results').glob('*/data/processing.json'))
                if saved and app.jobs and next(iter(app.jobs)).startswith('new_'):
                    assert len(saved) == 1
                    assert (saved[0].parent/'unaligned.fits').is_file()
                    assert 'new.fits' in app.current_path.get()
                    app.stop_watch()
                    assert not app.watching and not app.watch_queue
                    done.append(True)
                    root.destroy()
                    return
            root.after(100, step)
        root.after(100, step)
        root.after(120000, lambda: error('GUI smoke test timed out'))
        root.mainloop()
        assert done and not errors, errors or 'GUI test did not finish'
    print('GUI preview, stack, diagnostics, empty-folder selection and watched-cube processing: passed')


if __name__ == '__main__':
    main()
