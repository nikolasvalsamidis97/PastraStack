"""Interactive binary/triple measurements, independent of stack processing."""
from pathlib import Path
import queue
import threading
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np

from .gui_tooltips import help_tip
from .gui_shell import Card
from .gui_plot_controls import PlotControlsMixin, plot_model_surface, plot_residual_surface
from .gui_worker import observation_folder, stack_display_label


# Tk 8.6's macOS chooser can abort the process when a compound extension
# ("fits.gz") cannot be converted to a native file type. Use the final gzip
# extension instead; Astropy still validates the selected file as FITS.
_FITS_FILETYPES = [('FITS', ('*.fits', '*.fit', '*.fts', '*.gz'))]


class BinaryWorkspace(PlotControlsMixin):
    def __init__(self, parent, app):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from .gui_plot_toolbar import PlotToolbar
        from .gui import entry
        self.app = app
        self.root, self.theme = app.root, app.theme
        self.arrays, self.artists = [], []
        self._fit_artists = []
        self._selection_views = {}
        self._selection_source = None
        self.images = {}
        self.current_path = None
        self.data = self.header = self.psf_header = self.psf_data = self.psf_path = None
        self.reference_picker = None
        self.comparison = None
        self.multi_window = None
        self.reference_spread = self.single_reference_fit = None
        self.points = {}
        self.active_marker = None
        self._marker_drag = None
        self._marker_artists = []
        self.result = None
        self.captured_calibration = None
        self.busy = False
        self.cancel_event = threading.Event()
        self.events = queue.Queue()
        self.preview = None
        self.widgets = []
        from .gui_shell import WorkspaceLayout
        self.layout = WorkspaceLayout(app,parent)
        self.layout.min_plot_width = 650
        header = self.layout.actions
        sidebar,self.system_button = self.layout.drawer('system','System',388)
        sidebar.columnconfigure(0,weight=1)
        sidebar.rowconfigure(0,weight=1)
        self.controls_scroller=tk.Canvas(sidebar,highlightthickness=0,yscrollincrement=20)
        self.controls_scroller.grid(row=0,column=0,sticky='nsew')
        scrollbar=ttk.Scrollbar(sidebar,orient='vertical',command=self.controls_scroller.yview)
        scrollbar.grid(row=0,column=1,sticky='ns')
        self.controls_scroller.configure(yscrollcommand=scrollbar.set)
        left=ttk.Frame(self.controls_scroller)
        left.columnconfigure(0,weight=1)
        window=self.controls_scroller.create_window((0,0),window=left,anchor='nw')
        left.bind('<Configure>',lambda _:self.controls_scroller.configure(scrollregion=self.controls_scroller.bbox('all')))
        self.controls_scroller.bind('<Configure>',lambda event:self.controls_scroller.itemconfigure(window,width=event.width))
        # Remap embedded controls when returning from another workspace on macOS.
        def restore(_=None):
            def remap():
                if self.controls_scroller.winfo_ismapped():
                    self.controls_scroller.itemconfigure(window,state='hidden')
                    self.root.after_idle(lambda:self.controls_scroller.itemconfigure(window,state='normal'))
            self.root.after_idle(remap)
        self.controls_scroller.bind('<Map>',restore)
        viewer=self.layout.plot
        controls = Card(left, padding=16)
        controls.grid(row=0, column=0, sticky='ew'); controls.columnconfigure((0,1), weight=1)
        ttk.Label(controls, text='System settings',style='Section.TLabel').grid(row=0,column=0,columnspan=2,sticky='w',pady=(0,8))
        self.selected = tk.StringVar()
        self.selector = ttk.Combobox(header, textvariable=self.selected, state='readonly',width=22)
        help_tip(self.selector, lambda: f'{self.selected.get()}\n{self.current_path}' if self.current_path else 'Choose a stacked image.')
        self.selector.grid(row=0,column=0,sticky='ew')
        self.selector.bind('<<ComboboxSelected>>', self.show_selected)
        open_button = help_tip(ttk.Button(header,text='Files…',command=self.open_image),
                               'Open a stacked FITS image for PSF fitting.')
        open_button.grid(row=0,column=1,padx=(5,0))
        self.system_button.grid_configure(column=2)
        reference_button = help_tip(ttk.Button(header, text='Choose PSF…', command=self.open_psf),
            'Open a reference file from the list or switch to Comparison to compare the folder side by side.')
        reference_button.grid(row=0,column=3,padx=(5,0))
        self.reference_button = reference_button
        self.target_filter = ''
        same_button = ttk.Button(controls, text='PSF from this image', command=self.same_psf)
        same_button.grid(row=2,column=0,columnspan=2,sticky='ew')
        classification = ttk.Frame(controls)
        classification.grid(row=4,column=0,columnspan=2,sticky='ew',pady=8)
        classification.columnconfigure(1,weight=1)
        from .measurement_batch import TYPES
        self.measurement_type = tk.StringVar(value='Close binary')
        ttk.Label(classification,text='System type').grid(row=0,column=0,sticky='w',padx=(0,8))
        self.type_selector = help_tip(ttk.Combobox(classification, textvariable=self.measurement_type,
            values=list(TYPES), state='readonly', width=16),
            'Classify manually: overlapping binary/triple PSFs use a template; wide binaries use centroiding and aperture photometry. Fake triple models a binary with a mirrored peak caused by alternating alignment.')
        self.type_selector.grid(row=0,column=1,sticky='ew',pady=4)
        self.type_selector.bind('<<ComboboxSelected>>', self.type_changed)
        self.system_id = tk.StringVar(value='system_1')
        ttk.Label(classification,text='System ID').grid(row=1,column=0,sticky='w')
        id_entry = entry(classification, textvariable=self.system_id, width=18)
        id_entry.grid(row=1,column=1,sticky='ew',pady=4)
        self.fake_hint = ttk.Label(classification, wraplength=290,
            text='Mark the middle peak as A, then the two outer peaks as B and C in either order. The result is one candidate binary.')
        self.fake_hint.grid(row=5, column=0, columnspan=2, sticky='w', pady=4)
        self.aperture = tk.StringVar(value='10'); self.sky_inner = tk.StringVar(value='15'); self.sky_outer = tk.StringVar(value='25')
        self.aperture_widgets = []
        self.aperture_labels = []
        for index,(label, variable) in enumerate([('Aperture', self.aperture), ('Sky inner', self.sky_inner), ('Sky outer', self.sky_outer)],2):
            tip = 'Wide binaries only: equal circular apertures and local sky annuli, in output pixels. Annuli must not overlap. Flux errors use measured sky noise; source photon noise is not known.'
            caption = help_tip(ttk.Label(classification,text=label),tip)
            caption.grid(row=index,column=0,sticky='w')
            self.aperture_labels.append(caption)
            widget = help_tip(entry(classification, textvariable=variable, width=5), tip)
            widget.grid(row=index,column=1,sticky='ew',pady=4); self.aperture_widgets.append(widget)
            variable.trace_add('write', self.aperture_changed)
        fields = ttk.Frame(controls); fields.grid(row=5,column=0,columnspan=2,sticky='ew',pady=8)
        fields.columnconfigure(1,weight=1)
        self.role = tk.StringVar(value='A')
        self.pick = tk.BooleanVar(value=True)
        self.auto_center = tk.BooleanVar(value=True)
        self.plot_area = ttk.Frame(viewer)
        self.plot_area.grid(row=0,column=0,sticky='nsew')
        self.plot_area.rowconfigure(0,weight=1)
        self.plot_area.columnconfigure((0,1),weight=1,uniform='plot_panes')
        self.selection_pane = ttk.Frame(self.plot_area)
        self.selection_pane.grid(row=0,column=0,sticky='nsew',padx=(0,4))
        heading = ttk.Frame(self.selection_pane)
        heading.pack(fill='x')
        self.expand_target=self.layout.maximize_button(heading,'target',self.selection_pane)
        self.expand_target.pack(side='right')
        markers=ttk.Frame(self.layout.settings)
        markers.grid(row=4,column=0,sticky='ew',pady=(4,0))
        markers.columnconfigure(1,weight=1)
        self.pick_button = help_tip(ttk.Checkbutton(heading, text='Select stars', variable=self.pick,
                                                   command=self.select_mode),
            'Enable clicking to select the chosen component or PSF reference. This exits Pan or Zoom mode.')
        self.pick_button.pack(side='left')
        self.role_selector = help_tip(ttk.Combobox(heading, textvariable=self.role,
            values=('A', 'B', 'C', 'PSF reference'), state='readonly', width=5),
            'Choose A, B, optional C, or PSF reference, then click the star. References from another file are selected in the smaller reference viewer. Labels retain click order; brightness ratio is second / first.')
        self.role_selector.pack(side='left',padx=3,fill='x',expand=True)
        self.role_selector.bind('<<ComboboxSelected>>', self.role_changed)
        self.radius = tk.StringVar(value='20')
        self.fit_radius = tk.StringVar(value='20')
        self.scale_ratio = tk.StringVar(value='Auto')
        self.smoothing = tk.StringVar(value='10')
        self.search = tk.StringVar(value='4')
        self.fit_width = tk.BooleanVar(value=True)
        self.automatic = tk.BooleanVar(value=True)
        self.mode_panel = ttk.Frame(fields)
        self.mode_panel.grid(row=1, column=0, columnspan=2, sticky='ew', pady=(8, 2))
        self.auto_button = help_tip(ttk.Radiobutton(self.mode_panel, text='Automatic',
            variable=self.automatic, value=True, command=self.mode_changed),
            'Choose radii, search distance and filtering from the selected stars. Check the fit against a simpler model.')
        self.auto_button.pack(side='left')
        self.advanced_button = help_tip(ttk.Radiobutton(self.mode_panel, text='Advanced settings',
            variable=self.automatic, value=False, command=self.mode_changed),
            'Set PSF fitting parameters manually. After an automatic fit, start from its chosen settings.')
        self.advanced_button.pack(side='left', padx=(12, 0))
        self.widgets.extend([self.auto_button, self.advanced_button])
        self.advanced = ttk.Frame(fields)
        self.advanced.grid(row=2, column=0, columnspan=2, sticky='ew')
        self.advanced.columnconfigure(1, weight=1)
        self.parameter_rows = []
        self.psf_widgets = [reference_button, same_button]
        for index,(label, variable, tip) in enumerate([
            ('Reference radius', self.radius, 'Half-width of the PSF cutout in reference pixels (5–512). Include wings and exclude neighbouring stars.'),
            ('Target fit radius', self.fit_radius, 'Margin around the components in output pixels (5–512), plus search padding. Only valid pixels inside the image are fitted.'),
            ('PSF / target scale', self.scale_ratio, 'Auto uses calibrated pixel sizes when available. Otherwise enter reference arcsec/pixel divided by target arcsec/pixel. Enter 0.5 for a reference with twice the sampling. This only resamples the PSF.'),
            ('High-pass FWHM', self.smoothing, 'Subtract a Gaussian-smoothed image from both data and model, following the supplied fitting method. FWHM in pixels; 0 disables filtering and fits a constant background. Flux ratios assume a shared PSF.'),
            ('Search radius', self.search, 'Maximum movement per axis in output pixels. A total distance over 90% of this radius triggers a marker warning.')],1):
            caption = help_tip(ttk.Label(self.advanced,text=label),tip)
            caption.grid(row=index,column=0,sticky='w',padx=(0,8))
            widget = help_tip(entry(self.advanced, textvariable=variable, width=5), tip)
            self.parameter_rows.append((caption, widget))
            widget.grid(row=index,column=1,sticky='ew',pady=4); self.widgets.append(widget)
            if variable is not self.search: self.psf_widgets.append(widget)
            if variable is self.scale_ratio:
                self.ratio_entry = widget
            if variable in (self.fit_radius, self.search):
                variable.trace_add('write', self.target_geometry_changed)
            else:
                variable.trace_add('write', self.invalidate)
        self.radius.trace_add('write', self.refresh_radius)
        clear_button = ttk.Button(fields, text='Clear selections', command=self.clear)
        self.width_button = width_button = help_tip(ttk.Checkbutton(self.advanced, text='Fit shared PSF width', variable=self.fit_width),
            'Fit one width multiplier shared by all components (0.7–1.5× the reference). Brightness and positions remain independent. Untick to compare with the original fixed-width fit. This cannot correct a wrong filter, pixel scale or strongly different PSF shape.')
        width_button.grid(row=6,column=0,columnspan=2,sticky='w',pady=(6,0))
        self.widgets.append(width_button); self.psf_widgets.append(width_button)
        self.fit_width.trace_add('write', self.invalidate)
        centering = help_tip(ttk.Checkbutton(markers, text='Automatic centering', variable=self.auto_center),
            'Refine clicks locally when a reliable centre is found. Turn off to place markers exactly where you click, including faint companions. Arrow keys always move by 0.2 output pixel without recentering.')
        centering.grid(row=1,column=0,columnspan=2,sticky='w')
        self.widgets.append(centering)
        self.change_reference_button = help_tip(ttk.Button(fields, text='Change reference',
            command=self.change_reference),
            'Choose another PSF star without clearing A, B or C. In the reference viewer, Change file opens another FITS.')
        self.change_reference_button.grid(row=4,column=0,sticky='ew',padx=(0,3),pady=(6,0))
        self.psf_widgets.append(self.change_reference_button)
        self.widgets.append(self.change_reference_button)
        clear_button.grid(row=4,column=1,sticky='ew',padx=(3,0),pady=(6,0))
        actions = ttk.Frame(controls); actions.grid(row=6,column=0,columnspan=2,sticky='ew')
        actions.columnconfigure((0,1),weight=1)
        self.fit_button = ttk.Button(header, text='Measure system', style='Primary.TButton',command=self.fit, state='disabled')
        self.fit_button.grid(row=0,column=5,padx=(5,0))
        self.cancel_button = ttk.Button(header, text='Cancel fit', command=self.cancel, state='disabled')
        self.cancel_button.grid(row=0,column=5,padx=(5,0))
        self.cancel_button.grid_remove()
        self.multi_button = help_tip(ttk.Button(header, text='Multi-reference…',
            command=self.open_multi_reference, state='disabled'),
            'Mark the components and choose a folder. Run independent automatic PSF fits and review the median brightness ratio.')
        self.multi_button.grid(row=0,column=4,padx=(5,0))
        self.csv_button = help_tip(ttk.Button(actions, text='Export to CSV', command=self.export_csv, state='disabled'),
            'Save the current measurements in one file. Uncalibrated sky values are left blank.')
        self.csv_button.grid(row=2,column=0,sticky='ew',padx=(0,3),pady=6)
        self.append_button = help_tip(ttk.Button(actions, text='Add to existing CSV',
            command=lambda: self.export_csv(append=True), state='disabled'),
            'Add all pairs to a measurement CSV and sort by System ID. Repeated measurements are kept.')
        self.append_button.grid(row=2,column=1,sticky='ew',padx=(3,0),pady=6)
        self.export_button = help_tip(ttk.Button(actions, text='Export two CSVs', command=self.export, state='disabled'),
            'Create a folder with reference_stars.csv and binary_measurements.csv. Requires calibration for this stack.')
        self.export_button.grid(row=3,column=0,sticky='ew',padx=(0,3))
        self.export_buttons = (self.csv_button, self.append_button, self.export_button)
        batch_button = ttk.Button(actions, text='Batch measurements…', command=self.open_batch)
        batch_button.grid(row=3,column=1,sticky='ew',padx=(3,0))
        self.report = tk.StringVar()
        ttk.Label(actions,textvariable=self.report,wraplength=300).grid(row=4,column=0,columnspan=2,sticky='w',pady=(8,0))
        self.widgets += [self.selector, self.role_selector, self.pick_button, open_button, reference_button,
                         same_button, clear_button, self.fit_button, self.type_selector, id_entry,
                         *self.aperture_widgets, batch_button]
        self.batch = None
        self.show_fit_radii = tk.BooleanVar(value=True)
        self.fit_radii_button = help_tip(ttk.Checkbutton(
            markers, text='Fit radii · auto', variable=self.show_fit_radii, command=self.draw_markers),
            'Dashed circles show the target radius around each marker. The amber box shows '
            'the shared fit area, including search padding. Automatic chooses the radius '
            'during fitting. Hiding these guides leaves the measurement unchanged.')
        self.fit_radii_button.grid(row=2,column=0,columnspan=2,sticky='w',pady=3)
        self.results_pane = ttk.Frame(self.plot_area)
        self.results_pane.grid(row=0,column=1,sticky='nsew',padx=(4,0))
        result_bar=ttk.Frame(self.results_pane)
        result_bar.pack(fill='x')
        self.expand_result=self.layout.maximize_button(result_bar,'results',self.results_pane)
        self.expand_result.pack(side='right')
        self.result_selector=ttk.Combobox(result_bar,state='readonly',width=11,
            values=('Fit data','PSF model','3D PSF','Residual','3D residual'))
        self.result_selector.current(0)
        self.result_selector.pack(side='left')
        self.result_selector.bind('<<ComboboxSelected>>',lambda _:self.plot_tabs.select(self.result_selector.current()))
        self.plot_tabs = ttk.Notebook(self.results_pane, style='Workspace.TNotebook')
        self.plot_tabs.pack(fill='both',expand=True)
        self.plot_pages, self.plot_figures, self.plot_canvases = {}, {}, {}
        for key, title in [('selection', 'Select stars'), ('data', 'Fit data'), ('model', 'PSF model'),
                           ('model3d', '3D PSF'), ('residual', 'Residual'), ('surface', '3D residual')]:
            page = self.selection_pane if key == 'selection' else ttk.Frame(self.plot_tabs)
            if key != 'selection':
                self.plot_tabs.add(page, text=title)
            figure = Figure(figsize=(6, 7), dpi=100, layout='constrained')
            canvas = FigureCanvasTkAgg(figure, master=page)
            canvas.get_tk_widget().pack(fill='both', expand=True)
            self.plot_pages[key], self.plot_figures[key], self.plot_canvases[key] = page, figure, canvas
        self.figure, self.canvas = self.plot_figures['selection'], self.plot_canvases['selection']
        from .gui_psf_reference import ReferencePicker
        self.reference_picker = ReferencePicker(self.selection_pane, self)
        self.restore_reference = help_tip(ttk.Button(heading,text='PSF',padding=(5,4),
            command=self.reference_picker.toggle),'Restore the reference PSF viewer.')
        self.build_plot_controls(selection=self.pick,
            display_tip='Adjust target, reference, fit data and model visualization. Data and model share intensity limits; '
                        'the reference has its own percentile limits. Residuals keep a signed colour scale centred on zero. '
                        'Display changes do not alter fitting or saved measurements.')
        self.plot_toolbars = {'selection': self.toolbar}
        for key, canvas in self.plot_canvases.items():
            if key != 'selection':
                self.plot_toolbars[key] = PlotToolbar(canvas, self.image_toolbar_frame, pack_toolbar=False)
        self.navigation_pane = tk.StringVar(value='selection')
        navigation_targets=ttk.Frame(controls)
        navigation_targets.grid(row=7,column=0,columnspan=2,sticky='ew',pady=(4,0))
        ttk.Label(navigation_targets,text='Save image:').pack(side='left',padx=(0,6))
        for text, value in [('Preview', 'selection'), ('Results', 'results')]:
            help_tip(ttk.Radiobutton(navigation_targets, text=text, value=value,
                                    variable=self.navigation_pane, command=self.navigation_pane_changed),
                     'Choose which pane Save image exports. Clicking a plot also selects its pane.').pack(side='left', padx=4)
        from .gui_plot_gestures import install_plot_gestures
        self._prefer_filtered = True
        self.model_filtered = tk.BooleanVar(value=True)
        for key, canvas in self.plot_canvases.items():
            gestures = install_plot_gestures(canvas)
            if key == 'model3d':
                self.model_filter_button = help_tip(ttk.Checkbutton(
                    gestures.view.button.master, text='Filtered', variable=self.model_filtered,
                    command=self.toggle_model_filter, state='disabled'),
                    'Show the high-pass filtered PSF model. Uncheck to see the same fitted stars before '
                    'filtering. This changes only the 3D plot. Disabled when the fit used no filter.')
                self.model_filter_button.pack(side='left', padx=4)
            canvas.mpl_connect('button_press_event', lambda event, key=key: self.plot_pressed(key, event))
        self.plot_canvases['selection'].mpl_connect('key_press_event', self.nudge_marker)
        self.plot_canvases['selection'].mpl_connect('motion_notify_event', self.move_marker)
        self.plot_canvases['selection'].mpl_connect('button_release_event', self.release_marker)
        self.plot_canvases['selection'].mpl_connect('figure_leave_event', self.cancel_marker_drag)
        help_tip(self.plot_canvases['selection'].get_tk_widget(),
                 'Click to place a marker; Automatic centering optionally refines it. Drag an existing marker for exact positioning, or select it and use arrow keys for 0.2-pixel steps. Right-drag to pan; scroll to zoom.')
        self._last_result_tab = self.plot_tabs.select()
        self.plot_tabs.bind('<<NotebookTabChanged>>', self.plot_changed)
        self.layout.after_focus=self.focus_plot
        self.plot_tabs.bind('<ButtonRelease-1>', lambda event: self.plot_changed())
        self.statistics_panel = ttk.Frame(parent,padding=(4,1))
        self.statistics_panel.grid(row=1,column=0,sticky='ew')
        self.statistics_panel.grid_remove()
        self.statistics_panel.columnconfigure(0, weight=1)
        self.quality = tk.StringVar()
        self.quality_label = help_tip(ttk.Label(self.statistics_panel, textvariable=self.quality,
            width=1,anchor='w'),
            self.quality.get)
        self.quality_label.grid(row=0, column=0, sticky='ew', padx=6)
        self.quality_label.grid_remove()
        self.details_window = None
        self.details_button = ttk.Button(self.statistics_panel, text='Fit details…', command=self.show_details)
        self.details_button.grid(row=0, column=1, padx=6, pady=(0, 5), sticky='e')
        self.details_button.grid_remove()
        self.table_button=ttk.Button(self.statistics_panel,text='Table',padding=(7,3),command=self.toggle_table)
        self.table_button.grid(row=0,column=2)
        self.quick_result=ttk.Label(self.statistics_panel)
        self.quick_result.grid(row=0,column=1,padx=6)
        self.details_button.grid_configure(column=3,pady=0)
        self.details_button.grid_remove()
        self.measurements = ttk.Treeview(self.statistics_panel, columns=('pair', 'sep', 'pa', 'ratio'), show='headings', height=1)
        for key, title in [('pair', 'Pair'), ('sep', 'Separation (arcsec)'), ('pa', 'Position angle (deg E of N)'), ('ratio', 'Brightness ratio (second / first)')]:
            self.measurements.heading(key, text=title)
            self.measurements.column(key, width=200, anchor='center')
        self.measurements.grid(row=1, column=0, columnspan=4, sticky='ew')
        self.measurements.grid_remove()
        self.status = tk.StringVar(value='Open a stacked FITS with Files or select an observation.')
        for key in ('data','model','model3d','residual','surface'):
            placeholder=self.plot_figures[key].add_subplot()
            placeholder.set_axis_off()
            placeholder.text(.5,.5,'Measure a system to view the fit',ha='center',transform=placeholder.transAxes)
        ax=self.figure.add_subplot()
        ax.set_axis_off()
        ax.text(.5,.5,'Open a stacked FITS with Files',ha='center',transform=ax.transAxes)
        status=help_tip(ttk.Label(parent,textvariable=self.status,width=1,padding=(6,3),style='Small.TLabel'),self.status.get)
        status.grid(row=2,column=0,sticky='ew')
        self.layout.summary.extend((self.statistics_panel,status))
        self.app.bind_sidebar_wheel(self.layout.settings_canvas)
        self.app.root.after(150, self.poll)
        self.app.bind_sidebar_wheel(self.controls_scroller)
        self.update_modes()

    def result_plot_key(self):
        selected = self.plot_tabs.select()
        return next((key for key, page in self.plot_pages.items() if str(page) == selected), 'data')

    def focus_plot(self, name):
        for index,key in enumerate(('target','results')):
            enabled = not name or key == name
            self.plot_area.columnconfigure(index,weight=int(enabled),uniform='plot_panes' if enabled else '')
        if name:
            self.activate_plot('selection' if name=='target' else self.result_plot_key())
        elif self.result is not None:
            self.statistics_panel.grid()
        else:
            self.statistics_panel.grid_remove()

    def toggle_table(self):
        if self.measurements.winfo_manager():
            self.measurements.grid_remove()
            self.table_button.configure(text='Table')
        else:
            self.measurements.grid()
            self.table_button.configure(text='Hide table')

    def activate_plot(self, key):
        if self.preview is not None and key in ('model3d', 'surface'):
            if key == 'model3d' and self._model_dirty:
                self.draw_model_surface()
            elif key == 'surface' and self._surface_dirty:
                self.draw_residual_surface()
        if key != 'selection' and self.plot_figures[key].stale:
            self.plot_canvases[key].draw_idle()
        self.figure, self.canvas = self.plot_figures[key], self.plot_canvases[key]
        self.toolbar = self.plot_toolbars[key]
        self.navigation_pane.set('selection' if key == 'selection' else 'results')
        self.refresh_navigation()

    def plot_changed(self, event=None):
        selected = self.plot_tabs.select()
        if selected:
            self.result_selector.current(self.plot_tabs.index(selected))
        if event is None or selected != self._last_result_tab:
            self.activate_plot(self.result_plot_key())
        self._last_result_tab = selected

    def navigation_pane_changed(self):
        self.activate_plot('selection' if self.navigation_pane.get() == 'selection' else self.result_plot_key())

    def plot_pressed(self, key, event):
        self.activate_plot(key)
        if key == 'selection':
            self.select_star(event)

    def select_mode(self):
        if self.pick.get():
            self.activate_plot('selection')
        super().select_mode()

    def mode_changed(self):
        if self.result is not None and self.automatic.get() == ('trial_details' in self.result.metadata):
            return
        fit = self.result
        if not self.automatic.get() and fit and 'trial_details' in fit.metadata:
            # Populate the manual controls with a reproducible starting point.
            self.radius.set(str(fit.radius))
            self.fit_radius.set(str(fit.metadata['fit_radius_pixel']))
            self.scale_ratio.set(str(fit.metadata['psf_scale_ratio']))
            self.search.set(str(fit.metadata['search_radius_pixel']))
            self.smoothing.set(str(fit.highpass_fwhm))
            self.fit_width.set(True)
        self.invalidate()
        self.update_modes()
        self.refresh_radius()
        self.status.set('Automatic fitting will check the selected components.' if self.automatic.get()
                        else 'Advanced settings · Edit the parameters and measure again.')

    def reference_radius(self):
        if self.automatic.get():
            return self.result.radius if self.result else np.nan
        return float(self.radius.get())

    def update_modes(self):
        wide = self.measurement_type.get() == 'Wide binary'
        def visible(widget, show):
            if show:
                widget.grid()
            else:
                widget.grid_remove()

        for widget in self.aperture_widgets + self.aperture_labels:
            visible(widget, wide)
        visible(self.fake_hint, self.measurement_type.get() == 'Fake triple')
        visible(self.mode_panel, not wide)
        visible(self.advanced, wide or not self.automatic.get())
        visible(self.multi_button, not wide)
        self.multi_button.configure(state='normal' if self.data is not None and not self.busy and not wide else 'disabled')
        if wide:
            self.fit_radii_button.grid_remove()
        elif not self.fit_radii_button.winfo_manager():
            self.fit_radii_button.grid()
        for row in self.parameter_rows[:-1]:
            for widget in row:
                visible(widget, not wide)
        visible(self.width_button, not wide)
        for widget in self.aperture_widgets: widget.configure(state='normal' if wide and not self.busy else 'disabled')
        for widget in self.psf_widgets: widget.configure(state='normal' if not wide and not self.busy else 'disabled')
        self.ratio_entry.configure(state='disabled' if wide or self.busy or self.psf_data is None else 'normal')
        self.role_selector.configure(values=('A', 'B') if wide else ('A', 'B', 'C', 'PSF reference'))
        if wide and self.role.get() not in ('A', 'B'): self.role.set('A')

    def type_changed(self, _=None):
        if self.measurement_type.get() in ('Close binary', 'Wide binary'):
            self.points.pop('C', None)
            if self.role.get() == 'C':
                self.role.set('A')
            if self.active_marker == 'C':
                self.active_marker = None
        self.invalidate(); self.update_modes()
        self.advance_marker()
        if self.data is not None: self.draw()

    def aperture_changed(self, *_):
        self.invalidate()
        if self.data is not None and self.measurement_type.get() == 'Wide binary': self.draw()

    def add_result(self, result):
        for info in result['images']:
            path = str(Path(info['path']).resolve())
            self.images[path] = stack_display_label(path, info['title'])
        for folder in result['jobs'].values():
            for path in sorted((Path(folder)/'data').glob('stack_*.fits')):
                self.images.setdefault(str(path.resolve()), stack_display_label(path))
        self.update_selector()
        if self.current_path is None and self.images:
            self.selected.set(next(iter(self.labels)))
            self.show_selected()

    def update_selector(self):
        self.labels = {f'{i}. {label}': path for i, (path, label) in enumerate(self.images.items(), 1)}
        self.selector.configure(values=list(self.labels))
        if self.current_path in self.images:
            self.selected.set(next(k for k, v in self.labels.items() if v == self.current_path))

    def show_selected(self, _=None):
        if not self.busy:
            path = self.labels.get(self.selected.get())
            if path: self.load(path)

    @staticmethod
    def read_image(path):
        from astropy.io import fits
        data, header = fits.getdata(path, header=True, memmap=False)
        if data.ndim != 2 or not np.isfinite(data).any():
            raise ValueError('Choose a two-dimensional stacked FITS image.')
        return data, header

    def set_target_filter(self, band):
        self.target_filter = band
        label = f'Choose {band} PSF…' if band and len(band) <= 7 else 'Choose PSF…'
        self.reference_button.configure(text=label)

    def load(self, path):
        from .measurement_batch import psf_filter
        try:
            data, header = self.read_image(path)
            band = psf_filter(path, header)
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot load image', str(exc), parent=self.app.root); return
        self.current_path = str(Path(path).resolve())
        self.captured_calibration = None
        source = Path(path)
        base = f'{source.parent.parent.name}_{source.stem}' if source.parent.name == 'data' else source.stem
        name, suffix = base, 2
        while self.batch is not None and any(j['system_id'] == name and j['source_file'] != self.current_path for j in self.batch.jobs):
            name, suffix = f'{base}_{suffix}', suffix+1
        self.system_id.set(name)
        self.data, self.header = data, header
        self.set_target_filter(band)
        self._selection_views = {}
        self._selection_source = None
        self.psf_data = self.psf_path = self.psf_header = None
        self.scale_ratio.set('Auto')
        self.update_modes()
        self.clear()
        self.fit_button.configure(state='normal')

    def open_image(self):
        path = filedialog.askopenfilename(parent=self.app.root, title='Open stacked FITS',
            initialdir=self.app.history.start('result'), filetypes=_FITS_FILETYPES)
        if path:
            self.app.history.remember('result', Path(path).parent)
            self.images.setdefault(str(Path(path).resolve()), stack_display_label(path))
            self.update_selector()
            self.selected.set(next(k for k, v in self.labels.items() if v == str(Path(path).resolve())))
            self.load(path)
            self.layout.show(None)

    def open_psf(self):
        """Open the file list without starting a comparison."""
        if self.busy or self.data is None: return
        folder = (self.app.history.start('psf') if 'psf' in self.app.history.locations else
                  str(Path(self.psf_path).parent) if self.psf_path else None)
        self.show_reference_chooser(folder)

    def open_multi_reference(self):
        if self.busy or self.data is None or self.measurement_type.get() == 'Wide binary':
            return
        if self.multi_window is not None:
            self.multi_window.show()
            return
        roles = [k for k in self.required_markers() if k != 'PSF reference']
        if any(k not in self.points for k in roles):
            messagebox.showinfo('Multi-reference photometry',
                'Mark '+', '.join(roles)+' on the target first. No PSF marker is required.', parent=self.root)
            return
        from .gui_multi_reference import MultiReferenceWindow
        folder = filedialog.askdirectory(parent=self.root, title='Choose a folder of PSF reference images',
                                         initialdir=self.app.history.start('psf'))
        if folder:
            self.multi_window = MultiReferenceWindow(self, roles)
            self.multi_window.start(folder)

    def show_reference_chooser(self, folder):
        if self.busy or self.data is None: return
        try:
            from .gui_reference_comparison import ReferenceComparisonWindow
            if self.comparison is not None: self.comparison.close()
            self.comparison = ReferenceComparisonWindow(self,folder)
        except (OSError,ValueError,KeyError) as exc:
            messagebox.showerror('Cannot choose a reference',str(exc),parent=self.root)

    def open_psf_file(self, path=None, *, parent=None):
        """Load a single PSF for manual star selection, with no comparison."""
        if self.busy or self.data is None or self.measurement_type.get() == 'Wide binary':
            return False
        from .measurement_batch import check_psf_filters, psf_filter
        parent = parent or self.app.root
        if path is None:
            title = f'Choose a {self.target_filter} PSF reference' if self.target_filter else 'Choose empirical PSF reference'
            path = filedialog.askopenfilename(parent=parent, title=title,
                initialdir=self.app.history.start('psf'), filetypes=_FITS_FILETYPES)
        if not path: return False
        if str(Path(path).resolve()) == self.current_path:
            self.same_psf()
            return True
        try:
            data, header = self.read_image(path)
            check_psf_filters(self.target_filter, psf_filter(path, header))
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot load PSF', str(exc), parent=parent)
            return False
        self.psf_data, self.psf_path, self.psf_header = data, str(Path(path).resolve()), header
        self.scale_ratio.set('Auto')
        self.update_modes()
        self.points.pop('PSF reference', None)
        self.layout.show(None)
        self.role.set('PSF reference'); self.invalidate(); self.draw()
        self.app.history.remember('psf', Path(path).parent)
        self.pick.set(True); self.select_mode()
        self.reference_picker.show(self.psf_path, self.psf_data, expand=True)
        self.status.set('Click the reference star in the upper-right PSF viewer. Minimize it to uncover the target.')
        return True

    def change_reference(self):
        """Enter reference picking without clearing components or a valid fit."""
        if self.busy or self.data is None or self.measurement_type.get() == 'Wide binary':
            return
        self._marker_drag = None
        self.role.set('PSF reference')
        self.layout.show(None)
        self.active_marker = 'PSF reference' if 'PSF reference' in self.points else None
        self.role_changed()
        location = 'reference viewer' if self.psf_data is not None else 'target image'
        self.status.set(f'Click another PSF star in the {location}, or drag its marker. '
                        'A, B and C are kept. Choose PSF / Change file to use another image.')

    def refresh_radius(self, *_):
        self.draw_markers()
        if self.psf_data is not None and 'PSF reference' in self.points:
            self.reference_picker.mark()

    def target_geometry_changed(self, *_):
        self.invalidate()
        self.draw_markers()

    def same_psf(self):
        if self.busy or self.data is None: return
        self.psf_data = self.psf_path = self.psf_header = None
        self.scale_ratio.set('Auto')
        self.update_modes()
        self.points.pop('PSF reference', None)
        self.role.set('PSF reference'); self.invalidate(); self.draw()
        self.pick.set(True); self.select_mode()

    def role_changed(self, _=None):
        if self.busy:
            return
        self.pick.set(True); self.select_mode()
        if self.data is not None:
            self.draw()
            if self.role.get() == 'PSF reference' and self.psf_data is not None:
                self.reference_picker.show(self.psf_path, self.psf_data, expand=True)

    def selection_source(self):
        return ('target', self.current_path)

    def select_external_reference(self, xy):
        if self.busy or self.psf_data is None or self.measurement_type.get() == 'Wide binary':
            return
        from .binary_psf import marker_position
        xy = marker_position(self.psf_data, xy, automatic=self.auto_center.get(), reference=True)
        self.active_marker = 'PSF reference'
        self.points['PSF reference'] = xy
        self.advance_marker()
        self.invalidate()
        self.draw()
        try:
            ratio = self.reference_ratio()
            note = (('Sampling will be estimated from the stellar profiles.' if self.automatic.get()
                     else 'Unknown sampling. Verify the PSF / target scale. Auto assumes 1 here.')
                    if ratio is None else f'PSF / target scale {ratio:.6g}.')
        except ValueError as exc:
            note = str(exc)
        self.status.set('Reference PSF selected from '+Path(self.psf_path).name+'. '+note)

    def invalidate(self, *_, keep_comparison=False):
        if getattr(self, 'multi_window', None) is not None:
            self.multi_window.discard()
        clear_auto_guides = self.automatic.get() and (self.result is not None or self.preview is not None)
        self.single_reference_fit = None
        if not keep_comparison:
            self.reference_spread = None
        self.result = None
        self.preview = None
        if clear_auto_guides:
            self.refresh_radius()
        self._fit_artists = []
        self.arrays, self.artists = self.arrays[:1], self.artists[:1]
        if hasattr(self, '_display_levels'):
            self._display_levels = self._display_levels[:1]
        for button in getattr(self, 'export_buttons', ()):
            button.configure(state='disabled')
        if hasattr(self, 'report'): self.report.set('')
        if hasattr(self, 'quality_label'):
            self.statistics_panel.grid_remove()
            self.quick_result.configure(text='')
            self.quality.set('')
            self.quality_label.grid_remove()
            self.details_button.grid_remove()
            if self.details_window is not None and self.details_window.winfo_exists():
                self.details_window.destroy()
            self.details_window = None
            self.status.set('')
        if hasattr(self, 'measurements'): self.measurements.delete(*self.measurements.get_children())
        if hasattr(self, 'surface_ax'):
            self.clear_diagnostics()
            self.apply_theme()

    def clear_diagnostics(self, message='Run Measure system to display this plot.'):
        self._model_dirty = False
        self._surface_dirty = False
        self.model_filter_button.configure(state='disabled')
        self.model_filtered.set(self._prefer_filtered)
        for key in ('data', 'model', 'model3d', 'residual', 'surface'):
            ax = getattr(self, key+'_ax')
            ax.clear(); ax.set_axis_off()
            if ax.name == '3d':
                ax.text2D(.5, .5, message, transform=ax.transAxes, ha='center', va='center')
            else:
                ax.text(.5, .5, message, transform=ax.transAxes, ha='center', va='center')
            self.plot_toolbars[key].update()

    def clear(self):
        self._marker_drag = None
        self.points = {}; self.active_marker = None; self.role.set('A'); self.invalidate()
        if self.data is not None: self.draw()
        self.pick.set(True); self.select_mode()

    def required_markers(self):
        roles = ['A', 'B']
        if self.measurement_type.get() in ('Real triple', 'Fake triple'):
            roles.append('C')
        if self.measurement_type.get() != 'Wide binary':
            roles.append('PSF reference')
        return roles

    def advance_marker(self):
        for role in self.required_markers():
            if role not in self.points:
                self.role.set(role)
                return

    def select_star(self, event):
        self._marker_drag = None
        if self.measuring():
            return
        if self.busy or self.data is None or not self.pick.get() or self.plot_toolbars['selection'].mode or event.button != 1: return
        role = self.role.get()
        if (event.inaxes is not self.selection_ax or event.xdata is None or event.ydata is None
                or self._selection_source != self.selection_source()): return
        toolbar = getattr(event.inaxes.figure.canvas, 'toolbar', None)
        if toolbar is not None and toolbar.mode: return
        xy = (event.xdata, event.ydata)
        if not (np.isfinite(xy).all() and 0 <= xy[0] < self.data.shape[1] and 0 <= xy[1] < self.data.shape[0]):
            return
        canvas = event.inaxes.figure.canvas
        if hasattr(canvas, 'get_tk_widget'): canvas.get_tk_widget().focus_set()
        if self.pick_existing_marker(event):
            self.begin_marker_drag(event)
            return
        if role == 'PSF reference' and self.psf_data is not None:
            self.reference_picker.show(self.psf_path, self.psf_data, expand=True)
            self.status.set('Choose the external reference star in the smaller PSF viewer.')
            return
        from .binary_psf import marker_position
        neighbours = [point for key, point in self.points.items() if key != role and key != 'PSF reference']
        xy = marker_position(self.data, xy, automatic=self.auto_center.get(), neighbours=neighbours,
                             reference=role == 'PSF reference')
        self.active_marker = role
        self.points[role] = xy
        if role == 'C' and self.measurement_type.get() == 'Close binary':
            self.measurement_type.set('Real triple')
            self.update_modes()
        self.advance_marker()
        self.invalidate(); self.draw()
        self.status.set('Selected: '+', '.join(self.points)+'. Choose a role to edit it; click Measure system when ready.')

    def pick_existing_marker(self, event, *, external=False):
        ax = self.reference_picker.ax if external else getattr(event, 'inaxes', self.selection_ax)
        allowed = {key: xy for key, xy in self.points.items()
                   if (key == 'PSF reference') == external or
                   (not external and key == 'PSF reference' and self.psf_data is None)}
        if not external and self.psf_data is not None:
            allowed.pop('PSF reference', None)
        if not external and self.role.get() in ('A', 'B', 'C') and self.role.get() not in self.points:
            # A new faint companion may be within the primary's hit area.
            # Keep the requested role; existing roles remain selectable via
            # their selector or by clicking once all needed markers are placed.
            return False
        point = ax.transData.transform((event.xdata, event.ydata))
        hits = [(np.linalg.norm(ax.transData.transform(xy)-point), key) for key, xy in allowed.items()]
        if not hits or min(hits)[0] > 9*ax.figure.dpi/72:
            return False
        self.active_marker = min(hits)[1]
        self.role.set(self.active_marker)
        self.draw_markers()
        if self.psf_data is not None: self.reference_picker.mark()
        self.status.set(f'{self.active_marker} selected. Drag to move it, or use arrow keys for 0.2-pixel steps.')
        return True

    def begin_marker_drag(self, event, *, external=False):
        ax = self.reference_picker.ax if external else event.inaxes
        self._marker_drag = dict(role=self.active_marker, external=external, ax=ax,
            data=self.psf_data if external else self.data,
            start=np.array([event.xdata, event.ydata]),
            position=np.array(self.points[self.active_marker]), moved=False)

    def cancel_marker_drag(self, _=None):
        self._marker_drag = None

    def move_marker(self, event, *, external=False):
        drag = self._marker_drag
        if drag is None or drag['external'] != external:
            return
        ax = drag['ax']
        toolbar = self.reference_picker.toolbar if external else self.plot_toolbars['selection']
        local_toolbar = getattr(ax.figure.canvas, 'toolbar', None)
        data = self.psf_data if external else self.data
        if self.busy or self.measuring() or not self.pick.get() or toolbar.mode or (local_toolbar is not None and local_toolbar.mode) or data is not drag['data']:
            self._marker_drag = None
            return
        if event.inaxes is not ax or event.xdata is None or event.ydata is None:
            return
        pointer = np.array([event.xdata, event.ydata])
        if not np.isfinite(pointer).all():
            return
        if not drag['moved'] and np.linalg.norm(ax.transData.transform(pointer)-ax.transData.transform(drag['start'])) < 3:
            return
        # Preserve the grab offset. Dragging never snaps to a nearby bright core.
        xy = np.clip(drag['position']+pointer-drag['start'], [0, 0], np.array(data.shape[::-1])-1)
        role = drag['role']
        if role not in self.points or np.array_equal(xy, self.points[role]):
            return
        self.points[role] = tuple(map(float, xy))
        drag['moved'] = True
        if self.result is not None or self.preview is not None:
            self.invalidate()
        self.draw_markers()
        if self.psf_data is not None:
            self.reference_picker.mark()
        self.status.set(f'{role}: x={xy[0]:.3f}, y={xy[1]:.3f} pixels. '
                        'Position adjusted; Measure system to refit.')

    def release_marker(self, event, *, external=False):
        if self._marker_drag is not None and self._marker_drag['external'] == external:
            self.move_marker(event, external=external)
            self._marker_drag = None

    def nudge_marker(self, event, *, external=False):
        if self.measuring():
            return
        delta = {'left':(-1,0), 'right':(1,0), 'up':(0,1), 'down':(0,-1)}.get(event.key)
        role = self.active_marker
        if self.busy or delta is None or role not in self.points:
            return
        if external != (role == 'PSF reference' and self.psf_data is not None):
            return
        data = self.psf_data if external else self.data
        ax = self.reference_picker.ax if external else self.selection_ax
        delta = np.asarray(delta) * [-1 if ax.xaxis_inverted() else 1,
                                     -1 if ax.yaxis_inverted() else 1]
        x, y = np.asarray(self.points[role]) + delta*.2
        if not (0 <= x < data.shape[1] and 0 <= y < data.shape[0]):
            return
        self.points[role] = (float(x), float(y))
        if self.result is not None or self.preview is not None:
            self.invalidate()
        self.draw_markers()
        if self.psf_data is not None: self.reference_picker.mark()
        self.status.set(f'{role}: x={x:.3f}, y={y:.3f} pixels. Arrow keys move 0.2 pixel.')

    def draw_fit_radii(self, ax):
        """Show per-marker radius guides and the single, pixel-aligned solver cutout."""
        from matplotlib.patches import Circle, Rectangle
        from .binary_psf import _fit_region, target_fit_margin

        centres = [self.points[k] for k in ('A', 'B', 'C') if k in self.points]
        if self.automatic.get():
            meta = getattr(self.result, 'metadata', None) or self.preview or {}
            radius = meta.get('fit_radius_pixel')
            if radius is None:
                self.fit_radii_button.configure(text='Fit radii · auto')
                return
            # Use the actual cutout even when it was clipped at an image edge.
            if self.result is not None:
                lo, shape = self.result.origin, self.result.data.shape
            else:
                lo, shape = self.preview['origin'], self.preview['data'].shape
            lo = np.asarray(lo)
            hi = lo + shape[::-1]
        else:
            try:
                radius = float(self.fit_radius.get())
                search = float(self.search.get())
                if not (radius.is_integer() and 5 <= radius <= 512 and 0 < search <= 20):
                    raise ValueError
            except ValueError:
                self.fit_radii_button.configure(text='Fit radii')
                return
            if centres:
                lo, hi = _fit_region(self.data.shape, np.asarray(centres), target_fit_margin(radius, search))
        self.fit_radii_button.configure(text=f'Fit radii · {radius:g} px')
        if not centres or not self.show_fit_radii.get():
            return
        for xy in centres:
            ax.add_patch(Circle(xy, radius, fill=False, edgecolor='#00bcd4', linewidth=1.1,
                                linestyle=(0, (4, 3)), gid='target-radius'))
        if all(k in self.points for k in self.required_markers() if k != 'PSF reference'):
            ax.add_patch(Rectangle(lo-.5, *(hi-lo), fill=False, edgecolor='#e7a94b',
                                   linewidth=1, alpha=.9, gid='target-cutout'))

    def draw_markers(self):
        from matplotlib.patches import Circle
        if not hasattr(self, 'selection_ax'):
            return
        ax = self.selection_ax
        for artist in self._marker_artists:
            if artist.axes is ax:
                artist.remove()
        before = set(ax.get_children())
        external = False
        for role, xy in self.points.items():
            if role == 'PSF reference' and self.measurement_type.get() == 'Wide binary': continue
            if external and role != 'PSF reference': continue
            if not external and role == 'PSF reference' and self.psf_data is not None: continue
            color = '#cf25bd' if role == 'PSF reference' else '#00a6c8'
            ax.plot(*xy, '+', color=color, ms=12, scalex=False, scaley=False)
            if role == self.active_marker:
                ax.plot(*xy, 'o', mfc='none', mec=color, ms=15, scalex=False, scaley=False)
            offset = (6, -12) if role == 'B' else (6, 6)
            label = ax.annotate(role, xy, xytext=offset, textcoords='offset points', color=color, fontsize=9)
            label.set_in_layout(False)
            if role == 'PSF reference':
                try:
                    radius = self.reference_radius()
                    if np.isfinite(radius):
                        ax.add_patch(Circle(xy, radius, fill=False, edgecolor=color))
                except ValueError: pass
        if self.measurement_type.get() == 'Wide binary':
            ax.set_title('Wide pair: aperture and sky annuli\nClick to select: '+self.role.get(), fontsize=11)
            for role in ('A', 'B'):
                if role not in self.points: continue
                for variable in (self.aperture, self.sky_inner, self.sky_outer):
                    try:
                        radius = float(variable.get())
                        if np.isfinite(radius) and radius > 0:
                            ax.add_patch(Circle(self.points[role], radius, fill=False, edgecolor='#00a6c8'))
                    except ValueError: pass
        else:
            self.draw_fit_radii(ax)
        self._marker_artists = [artist for artist in ax.get_children() if artist not in before]
        self.app.theme.figure(self.plot_figures['selection'])
        self.plot_canvases['selection'].draw_idle()

    def draw(self):
        self._marker_drag = None
        self.clear_measurement()
        if self._selection_source is not None and hasattr(self, 'selection_ax'):
            self._selection_views[self._selection_source] = (self.selection_ax.get_xlim(), self.selection_ax.get_ylim())
        self._selection_source = self.selection_source()
        external = self._selection_source[0] == 'psf'
        for figure in self.plot_figures.values():
            figure.clear()
        self.arrays, self.artists, self._fit_artists = [], [], []
        self.selection_ax = ax = self.plot_figures['selection'].add_subplot()
        data = self.psf_data if external else self.data
        self.arrays.append(np.ma.masked_invalid(data))
        self.artists.append(ax.imshow(self.arrays[0], origin='lower', interpolation='nearest'))
        self.register_measurement(self.artists[0], header=None if external else self.header,
                                  path=self.psf_path if external else self.current_path)
        prompt = ('Choose reference in the smaller PSF viewer' if self.psf_data is not None
                  and self.role.get() == 'PSF reference' else 'Click to select: '+self.role.get())
        if all(k in self.points for k in self.required_markers()):
            prompt = 'Ready to measure'
        ax.set_title('Select reference PSF' if prompt.startswith('Choose reference') else prompt, fontsize=10)
        ax.set_xlabel('x (output pixels)', fontsize=9); ax.set_ylabel('y (output pixels)', fontsize=9)
        ax.tick_params(labelsize=8)
        self._marker_artists = []
        self.draw_markers()
        ax.set_xlim(-.5, data.shape[1]-.5); ax.set_ylim(-.5, data.shape[0]-.5)
        self.data_ax = self.plot_figures['data'].add_subplot()
        self.model_ax = self.plot_figures['model'].add_subplot()
        self.residual_ax = self.plot_figures['residual'].add_subplot()
        for key in ('model3d', 'surface'):
            ax = self.plot_figures[key].add_subplot(projection='3d')
            ax.mouse_init(rotate_btn=1, pan_btn=[2, 3], zoom_btn=[])
            setattr(self, key+'_ax', ax)
        ax = self.selection_ax
        self.clear_diagnostics()
        toolbar = self.plot_toolbars['selection']
        toolbar.update()
        toolbar.push_current()  # Home always restores the entire displayed image.
        if self._selection_source in self._selection_views:
            xlim, ylim = self._selection_views[self._selection_source]
            ax.set_xlim(xlim); ax.set_ylim(ylim)
            toolbar.push_current()
        self.apply_levels()
        if self.preview is not None: self.draw_residual(self.preview)
        else: self.apply_theme()
        if self.psf_data is not None:
            self.reference_picker.show(self.psf_path, self.psf_data)
        else:
            self.reference_picker.hide()
        self.faint.attach(self.artists[:1], [data])

    def display_groups(self):
        groups = [(self.arrays[0], self.artists[:1])]
        if self._fit_artists:
            groups.append((np.ma.masked_invalid(self.preview['data']), self._fit_artists))
        return groups

    def toggle_model_filter(self):
        self._prefer_filtered = self.model_filtered.get()
        self.draw_model_surface(keep_view=True)
        self.activate_plot('model3d')
        self.plot_canvases['model3d'].draw_idle()

    def draw_model_surface(self, *, keep_view=False):
        from matplotlib.ticker import MaxNLocator
        ax, values = self.model3d_ax, self.preview
        view = ax.elev, ax.azim, ax.roll
        had_surface = bool(ax.collections)
        limits = (ax.get_xlim(), ax.get_ylim()) if keep_view and had_surface else None
        ax.clear()
        ax.set_axis_on()
        fit = self.result
        peaks = (fit.metadata.get('peak_positions', fit.positions) if fit is not None else
                 [self.points[k] for k in ('A','B','C') if k in self.points])
        centres = np.asarray(peaks).reshape(-1, 2) - values.get('origin', (0, 0))
        fwhm = values.get('highpass_fwhm', 0.)
        filtered = bool(fwhm and self.model_filtered.get())
        model = values['model'] if filtered or not fwhm else values['unfiltered_model']
        plot_model_surface(ax, model, centres)
        if fit is not None:
            for name, (x, y) in zip('ABC', centres):
                ix, iy = np.rint([x, y]).astype(int)
                core = model[max(0, iy-1):iy+2, max(0, ix-1):ix+2]
                if np.isfinite(core).any():
                    ax.text(x, y, np.nanmax(core), name, ha='center', va='bottom', zorder=10,
                            color='#64e7fa', fontsize=9, fontweight='bold')
        ax.view_init(*view)
        mode = f'Filtered · {fwhm:g} px' if filtered else 'Unfiltered'
        ax.set_title(f'3D PSF model · {mode}', fontsize=10)
        ax.set_xlabel('x (px)', fontsize=9, labelpad=5)
        ax.set_ylabel('y (px)', fontsize=9, labelpad=5)
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.set_major_locator(MaxNLocator(nbins=5))
        ax.tick_params(labelsize=7, pad=3)
        if not had_surface or keep_view:
            toolbar = self.plot_toolbars['model3d']
            toolbar.update()
            toolbar.push_current()
        if limits is not None:
            ax.set_xlim(limits[0])
            ax.set_ylim(limits[1])
        self._model_dirty = False
        self.theme.figure(self.plot_figures['model3d'])

    def draw_residual_surface(self):
        values = self.preview
        limit = self.residual_ax.images[0].get_clim()[1]
        ax = self.surface_ax
        elev, azim = ax.elev, ax.azim
        had_surface = bool(ax.collections)
        ax.clear(); ax.set_axis_on()
        plot_residual_surface(ax, values['residual'], limit)
        ax.set_zlim(-limit, limit)
        ax.view_init(elev=elev, azim=azim)
        ax.set_title('3D residual (drag to rotate)', fontsize=11)
        ax.set_xlabel('x', fontsize=9); ax.set_ylabel('y', fontsize=9); ax.set_zlabel('Residual', fontsize=9)
        ax.tick_params(labelsize=7)
        if not had_surface:
            self.plot_toolbars['surface'].update(); self.plot_toolbars['surface'].push_current()
        self._surface_dirty = False
        self.theme.figure(self.plot_figures['surface'])

    def draw_residual(self, values):
        first_geometry = 'fit_radius_pixel' in values and 'fit_radius_pixel' not in (self.preview or {})
        self.preview = values
        can_filter = bool(values.get('highpass_fwhm') and values.get('unfiltered_model') is not None)
        self.model_filtered.set(self._prefer_filtered if can_filter else bool(values.get('highpass_fwhm')))
        self.model_filter_button.configure(state='normal' if can_filter else 'disabled')
        # Only mesh the visible 3D tab. Hidden plots pick up the latest preview
        # on activation, even if several trial filters ran in the meantime.
        self._model_dirty = self._surface_dirty = True
        visible = self.result_plot_key()
        if first_geometry and self.result is None:
            self.draw_markers()
        self._fit_artists = []
        fwhm = values['highpass_fwhm'] if 'highpass_fwhm' in values else float(self.smoothing.get())
        label = f'Fit data (high-pass {fwhm:g} px)' if fwhm else 'Fit data (unfiltered)'
        limit = max(float(np.nanmax(abs(values['residual']))), 1e-8)
        for ax, key, title in [(self.data_ax, 'data', label), (self.model_ax, 'model', 'PSF model'),
                               (self.residual_ax, 'residual', 'Residual: data − model')]:
            if ax.images and ax.images[0].get_array().shape == values[key].shape:
                artist = ax.images[0]
                artist.set_data(values[key])
                if key == 'residual':
                    artist.set_clim(-limit, limit)
                ax.title.set_text(title)
            else:
                ax.clear()
                ax.set_axis_on()
                if key == 'residual':
                    artist = ax.imshow(values[key], origin='lower', cmap='RdBu_r', vmin=-limit, vmax=limit)
                else:
                    artist = ax.imshow(values[key], origin='lower', interpolation='nearest')
                ax.set_title(title, fontsize=11)
                ax.set_xlabel('Cutout x (pixels)', fontsize=9)
                ax.tick_params(labelsize=8)
                self.plot_toolbars[key].update()
                self.plot_toolbars[key].push_current()
                self.theme.figure(self.plot_figures[key])
            if key != 'residual':
                self._fit_artists.append(artist)
            self.register_measurement(artist, header=self.header, path=self.current_path,
                                      origin=values.get('origin', (0, 0)))
        if visible == 'model3d':
            self.draw_model_surface()
        elif visible == 'surface':
            self.draw_residual_surface()
        width = values.get('psf_width_scale', 1.)
        width_text = f" · PSF width {width:.4f}×"
        if values.get('psf_width_scale_std', 0.) > 0:
            width_text += f" ± {values['psf_width_scale_std']:.4f}"
        self.report.set(f"Evaluation {values['evaluation']} · RMS {values['rms']:.4g}"+width_text)
        if self.result and 'fit_quality' in self.result.metadata:
            fit, meta = self.result, self.result.metadata
            self.report.set(f"Reference {fit.radius} px · Target {meta['fit_radius_pixel']} px\n"
                            f"Sampling {meta['psf_scale_ratio']:.4g} · Search {meta['search_radius_pixel']:.2f} px\n"
                            f"High-pass {fit.highpass_fwhm:g} px"+width_text+f" · RMS {fit.rms:.4g}")
        self.artists = self.artists[:1]+self._fit_artists
        # Live previews only recompute the small fit cutout's percentiles; the
        # large target/reference images retain cached limits and user settings.
        levels = np.percentile(np.ma.masked_invalid(values['data']).compressed(), self._display_percentiles)
        self._display_levels = self._display_levels[:1]+[(self._fit_artists, levels)]
        self.apply_display_groups(self._display_levels[1:])
        self.plot_canvases[visible].draw_idle()

    def update_display(self, _=None):
        super().update_display(_)
        self.plot_canvases['selection'].draw_idle()
        self.plot_canvases[self.result_plot_key()].draw_idle()

    def apply_theme(self):
        for figure in self.plot_figures.values():
            self.app.theme.figure(figure)
        self.plot_canvases['selection'].draw_idle()
        self.plot_canvases[self.result_plot_key()].draw_idle()
        if self.batch is not None: self.batch.apply_theme()
        if self.reference_picker is not None: self.reference_picker.apply_theme()
        if self.comparison is not None: self.comparison.apply_theme()
        if self.multi_window is not None: self.theme.apply_widgets(self.multi_window.window)

    def set_busy(self, busy):
        self._marker_drag = None
        self.busy = busy
        for widget in self.widgets:
            widget.configure(state='disabled' if busy else ('readonly' if widget in (self.selector, self.role_selector, self.type_selector) else 'normal'))
        self.cancel_button.configure(state='normal' if busy else 'disabled')
        if busy:
            self.layout.restore()
            self.cancel_button.grid()
            self.fit_button.grid_remove()
        else:
            self.cancel_button.grid_remove()
            self.fit_button.grid()
        for button in self.export_buttons:
            button.configure(state='normal' if not busy and self.result is not None else 'disabled')
        self.update_modes()

    def reference_ratio(self):
        if self.psf_data is None or self.measurement_type.get() == 'Wide binary':
            return None
        value = 'Auto' if self.automatic.get() else self.scale_ratio.get().strip()
        if value.lower() not in ('', 'auto'):
            try:
                return float(value)
            except ValueError:
                raise ValueError('Enter Auto or a positive PSF / target pixel scale ratio.') from None
        from .measurement_batch import psf_sampling
        target, scale = self.sampling_target()
        return psf_sampling(target, self.psf_header, target_scale=scale)

    def sampling_target(self):
        """Target header/scale shared by single and folder reference fitting."""
        from astropy.io import fits
        target, scale = self.header, None
        a = self.app.astrometry
        if a.current_path == self.current_path and a.solution is not None:
            scale = a.solution.scale_arcsec
        elif self.current_path in a.cluster.applied:
            scale = a.cluster.applied[self.current_path][1]['calibration_scale']
        elif (self.captured_calibration and self.captured_calibration['source'] == self.current_path
              and self.captured_calibration.get('header')):
            target = fits.Header.fromstring(self.captured_calibration['header'], sep='\n')
        return target, scale

    def options(self):
        from .measurement_batch import DEFAULTS
        settings = DEFAULTS.copy()
        if self.measurement_type.get() == 'Wide binary':
            settings.update(search_radius=float(self.search.get()), aperture_radius=float(self.aperture.get()),
                            sky_inner=float(self.sky_inner.get()), sky_outer=float(self.sky_outer.get()))
        elif self.automatic.get():
            settings.update(automatic=True, psf_scale_ratio=self.reference_ratio(), fit_psf_width=True)
        else:
            settings.update(fit_radius=float(self.fit_radius.get()), psf_scale_ratio=self.reference_ratio(),
                            psf_radius=float(self.radius.get()), highpass_fwhm=float(self.smoothing.get()),
                            fit_psf_width=self.fit_width.get(), search_radius=float(self.search.get()))
        return settings

    def fit(self):
        if self.busy or self.data is None: return
        try:
            from .measurement_batch import system_type
            kind = system_type(self.measurement_type.get())
            required = self.required_markers()
            if not all(key in self.points for key in required):
                raise ValueError('Select '+', '.join(required)+' first.')
            options = self.options()
        except ValueError as exc:
            messagebox.showerror('Cannot fit PSFs', str(exc), parent=self.app.root); return
        components = [self.points[k] for k in ('A', 'B', 'C') if k in self.points]
        reference = self.points.get('PSF reference')
        self.layout.show(None)
        if self.psf_data is not None and not self.reference_picker.collapsed:
            self.reference_picker.toggle()
        self.invalidate(keep_comparison=True); self.draw(); self.cancel_event = threading.Event(); self.set_busy(True)
        self.status.set('Fitting common empirical PSFs… residuals update as the fit improves.')
        if options['automatic']:
            self.status.set('Measuring the reference and target profiles…')
        elif self.psf_data is not None and kind != 'wide_binary':
            ratio = options['psf_scale_ratio']
            self.status.set('Fitting with unknown sampling. Assuming equal pixel scales.' if ratio is None
                            else f'Fitting with PSF / target pixel scale ratio {ratio:.6g}.')
        def work():
            from .measurement_batch import fit_system
            try:
                result = fit_system(self.data, kind, components, reference, psf_image=self.psf_data,
                    progress=lambda value: self.events.put(('wide_progress' if kind == 'wide_binary' else 'preview', value)),
                    cancel=self.cancel_event, options=options)
                self.events.put(('done', result))
            except Exception as exc: self.events.put(('error', str(exc)))
        threading.Thread(target=work, daemon=True).start()

    def cancel(self):
        self.cancel_event.set()

    def poll(self):
        preview = None
        try:
            while True:
                kind, value = self.events.get_nowait()
                if self.cancel_event.is_set():
                    if kind in ('done', 'error'):
                        self.invalidate()
                        self.set_busy(False)
                        self.status.set('Cancelled.')
                    continue
                if kind == 'preview':
                    if 'stage' in value:
                        self.status.set(value['stage'])
                    else:
                        preview = value
                elif kind == 'wide_progress': self.report.set(f"Measured component {value['component']}/2")
                elif kind == 'error':
                    preview = None
                    self.invalidate()
                    self.set_busy(False); self.status.set(value)
                    messagebox.showerror('PSF fitting', value, parent=self.app.root)
                else:
                    self.set_fit_result(value, self.reference_spread)
                    value = self.result
                    if 'trial_details' not in value.metadata:
                        self.status.set('Fit complete. '+ ' '.join(value.warnings))
                    self.set_busy(False)
                    if preview is None and self.preview is not None:
                        # The last progress event may have arrived on an earlier poll.
                        self._model_dirty = True
                        if self.result_plot_key() == 'model3d':
                            self.draw_model_surface()
                            self.apply_theme()
                    self.show_measurements()
                    if 'trial_details' in value.metadata:
                        self.refresh_radius()
                    if value.method == 'wide_aperture':
                        self.clear_diagnostics('Aperture photometry\nNo fitted PSF residual')
                        self.apply_theme()
        except queue.Empty: pass
        if preview is not None and not self.cancel_event.is_set():
            self.draw_residual(preview)
        self.app.root.after(150, self.poll)

    def set_fit_result(self, fit, spread):
        """Always grade from the single fit, even on repeated comparisons."""
        from .reference_comparison import assess_reference
        self.single_reference_fit = fit
        self.reference_spread = spread
        self.result = assess_reference(fit, spread)
        if self.details_window is not None and self.details_window.winfo_exists():
            self.details_window.destroy()
            self.details_window = None
        if 'fit_quality' in self.result.metadata:
            self.show_quality(self.result)
        else:
            self.quality.set('')
            self.quality_label.grid_remove()

    def show_details(self):
        if self.result is None or 'trial_details' not in self.result.metadata:
            return
        if self.details_window is None or not self.details_window.winfo_exists():
            from .gui_fit_details import open_details
            self.details_window = open_details(self)
        self.details_window.deiconify()
        self.details_window.lift()

    def show_quality(self, fit):
        meta = fit.metadata
        if 'trial_details' not in meta:
            self.quality.set(f"Fit quality · {meta['fit_quality']}    |    {meta['quality_notes']}")
            self.quality_label.grid()
            return
        count = f"{meta['successful_trials']}/{meta['attempted_trials']} trials converged"
        self.quality.set(f"Fit quality · {meta['fit_quality']}    |    {count}    |    {meta['quality_notes']}")
        self.quality_label.grid()
        if meta.get('trial_details'):
            self.details_button.grid()
        details = []
        if meta.get('fake_triple'):
            details.append(f"Opposite peak distance {meta['opposite_separation_pixel']:.3f} px.")
        elif meta['successful_trials'] > 1:
            details.append(f"Separation range {meta['separation_range_pixel']:.3g} px · "
                           f"Flux ratio range {meta['flux_ratio_range_fraction']:.1%} of median")
        gain = meta.get('min_companion_improvement', np.nan)
        if np.isfinite(gain):
            details.append(f"Local squared error reduction vs simpler model {gain:.1%}")
        if meta.get('trial_details'):
            trial = next(t for t in meta['trial_details'] if t['selected'])
            details.append('Local residual RMS / signal RMS · ' + ' · '.join(
                f'{name} {value:.1%}' for name, value in zip('ABC', trial['core_residual_fractions'])))
        details.append('Errors are formal. Inspect residuals before using the measurement.')
        if any('masked target' in message for message in fit.warnings):
            details.append('Masked pixels excluded.')
        self.status.set('   '.join(details))

    def show_measurements(self):
        self.populate_measurements()
        items = self.measurements.get_children()
        if not items:
            self.statistics_panel.grid_remove()
            return
        if not self.layout.focused:
            self.statistics_panel.grid()
        pair,sep,_,ratio = self.measurements.item(items[0],'values')
        label = self.measurements.heading('sep','text')
        unit = 'px' if 'pixels' in label else 'arcsec'
        if 'provisional' in label:
            unit += ' (provisional)'
        self.quick_result.configure(text=f'{pair}   {sep} {unit}   ·   B/A {ratio}')
        if len(items)>1 and not self.measurements.winfo_manager():
            self.toggle_table()

    def populate_measurements(self):
        from .binary_psf import pair_measurements, pixel_pair_measurements
        self.measurements.delete(*self.measurements.get_children())
        self.measurements.configure(height=1)
        if self.result is None: return
        ambiguous = self.result.metadata.get('fake_triple', False)
        label = 'Binary (candidate)' if ambiguous else None
        try:
            wcs, _, errors = self.calibration()
            rows = pair_measurements(self.result, wcs, **errors)
        except (OSError, ValueError):
            rows = pixel_pair_measurements(self.result)
            self.measurements.configure(height=max(1,len(rows)))
            self.measurements.heading('sep', text='Separation (output pixels)')
            calibration_hint = ('Calibrate for angular separation. ' if ambiguous else
                                'Calibrate this stack to obtain sky separation and position angle. ')
            self.status.set('Measurement complete. ' + calibration_hint + ' '.join(self.result.warnings))
            for row in rows:
                self.measurements.insert('', 'end', values=(label or row['component_1']+'–'+row['component_2'],
                    f"{row['separation_pixel']:.4f} ± {row['separation_std_pixel']:.4f}",
                    '180° ambiguity' if ambiguous else 'Requires sky calibration',
                    f"{row['brightness_ratio']:.4f} ± {row['brightness_ratio_std']:.4f}"))
            return
        self.measurements.heading('sep', text=('Separation (arcsec, provisional)' if errors.get('provisional')
                                               else 'Separation (arcsec)'))
        self.measurements.configure(height=max(1,len(rows)))
        if errors.get('provisional'):
            self.status.set('Provisional Gaia identification: angular separation assumes the candidate '
                            'match is correct; mirror parity and north are unresolved. '
                            + ' '.join(self.result.warnings))
        for row in rows:
            self.measurements.insert('', 'end', values=(label or row['component_1']+'–'+row['component_2'],
                f"{row['separation_arcsec']:.5f} ± {row['separation_std_arcsec']:.5f}",
                (f"{row['position_angle_deg']:.3f} ± {row['position_angle_std_deg']:.3f}"
                 if np.isfinite(row['position_angle_deg']) else '180° ambiguity' if ambiguous else 'Requires north calibration'),
                f"{row['brightness_ratio']:.4f} ± {row['brightness_ratio_std']:.4f}"))

    def calibration(self):
        from astropy.io import fits
        from astropy.table import Table
        from astropy.wcs import WCS
        from .binary_psf import reference_stars
        a = self.app.astrometry
        if a.current_path == self.current_path and a.solution is not None:
            solution = a.solution
            wcs = WCS(naxis=2) if solution.provisional else solution.wcs
            refs = reference_stars(a.points, source=self.current_path, matches=solution.matches,
                                   provisional=solution.provisional)
            errors = dict(scale_std=solution.scale_std, north_std=0. if solution.provisional else solution.north_std,
                          calibration_scale=solution.scale_arcsec, scale_only=solution.provisional,
                          provisional=solution.provisional)
        elif self.current_path in a.cluster.applied:
            profile, errors = a.cluster.applied[self.current_path]
            wcs = WCS(naxis=2)
            refs = Table(rows=profile['reference_stars'])
        elif self.captured_calibration and self.captured_calibration['source'] == self.current_path:
            from .measurement_batch import calibration_for
            captured = self.captured_calibration
            wcs, refs, errors = calibration_for(self.current_path, self.header,
                snapshot=captured['header'], references=captured['refs'])
        else:
            from .measurement_batch import calibration_for
            wcs, refs, errors = calibration_for(self.current_path, self.header)
        if self.result is not None:
            from .measurement_batch import result_references
            refs = result_references(self.result, self.current_path, self.psf_path, refs)
        return wcs, refs, errors

    def open_batch(self):
        from .gui_measurement_batch import MeasurementBatchWindow
        if self.batch is None: self.batch = MeasurementBatchWindow(self)
        self.batch.window.deiconify(); self.batch.window.lift()

    def capture_job(self, *, include_result=False):
        from .measurement_batch import validate_job, file_stamp
        if self.current_path is None: raise ValueError('Open a stacked image first.')
        job = dict(system_id=self.system_id.get().strip(), source_file=self.current_path,
                   system_type=self.measurement_type.get(), pixel_origin=0,
                   psf_source_file=self.psf_path or '', **self.options())
        for i, key in enumerate(('A', 'B', 'C'), 1):
            job[f'x{i}'], job[f'y{i}'] = self.points.get(key, ('', ''))
        job['psf_x'], job['psf_y'] = self.points.get('PSF reference', ('', ''))
        validate_job(job)
        wcs, refs, errors = self.calibration()
        # Snapshot this exact image's live calibration, not another tab's grid.
        header = wcs.to_header(relax=True)
        header['NAXIS1'], header['NAXIS2'] = self.data.shape[1], self.data.shape[0]
        header['ASTSERR'], header['ASTNERR'] = errors['scale_std'], errors['north_std']
        if errors['calibration_scale'] is not None: header['ASTSCALE'] = errors['calibration_scale']
        if errors.get('scale_only'): header['ASTMODE'] = 'SCALE'
        header['ASTPROV'] = bool(errors.get('provisional'))
        job['calibration_header'] = header.tostring(sep='\n')
        job['calibration_references'] = None if refs is None else [
            {key: (row[key].item() if hasattr(row[key], 'item') else row[key]) for key in refs.colnames}
            for row in refs if row['role'] == 'astrometric_reference']
        job['source_stamp'] = file_stamp(self.current_path)
        job['psf_stamp'] = file_stamp(self.psf_path) if self.psf_path else None
        if include_result:
            from .measurement_batch import measured_tables
            tables = None if self.result is None else measured_tables(job, self.result, wcs, refs, errors)
            return job, tables
        return job

    def export_csv(self, *, append=False):
        if self.busy or self.result is None:
            return
        from .binary_psf import measurement_table, write_measurement_csv
        try:
            wcs, _, errors = self.calibration()
        except (OSError, ValueError):
            wcs, errors = None, {}
        try:
            pairs = measurement_table(self.result, wcs, source=self.current_path,
                psf_source=self.psf_path, system_id=self.system_id.get(),
                system_type=self.measurement_type.get(),
                observation_folder=observation_folder(Path(self.current_path).parent), **errors)
            dialog = dict(parent=self.app.root, initialdir=self.app.history.start('measurements'),
                          filetypes=[('CSV files', '*.csv')])
            if append:
                target = filedialog.askopenfilename(title='Add to existing CSV', **dialog)
            else:
                target = filedialog.asksaveasfilename(title='Export to CSV', defaultextension='.csv',
                    initialfile='binary_measurements.csv', **dialog)
            if not target:
                return
            write_measurement_csv(target, pairs, append=append)
            self.app.history.remember('measurements', Path(target).parent)
            action = 'Added' if append else 'Saved'
            unit = 'pair' if len(pairs) == 1 else 'pairs'
            self.status.set(f'{action} {len(pairs)} {unit} for {pairs["system_id"][0]} in {target}')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot export measurements', str(exc), parent=self.app.root)

    def export(self):
        if self.busy or self.result is None: return
        from .binary_psf import export_measurements, pair_measurements
        try:
            wcs, refs, errors = self.calibration()
            pair_measurements(self.result, wcs, **errors)
        except (OSError, ValueError) as exc:
            messagebox.showerror('Calibration required', str(exc), parent=self.app.root); return
        target = filedialog.asksaveasfilename(parent=self.app.root, title='Name a NEW measurement folder (contains two CSVs)',
            initialdir=Path(self.current_path).parent, initialfile=Path(self.current_path).stem+'_measurements')
        if not target: return
        try:
            folder = export_measurements(target, self.result, wcs, refs, source=self.current_path,
                                         psf_source=self.psf_path, system_id=self.system_id.get(),
                                         system_type=self.measurement_type.get(), **errors)
            self.status.set(f'Saved reference_stars.csv and binary_measurements.csv in {folder}')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot export measurements', str(exc), parent=self.app.root)
