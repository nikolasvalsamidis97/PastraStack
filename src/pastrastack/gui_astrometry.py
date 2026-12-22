"""Interactive Gaia calibration, independent of the alignment workspace."""

from pathlib import Path
import queue
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np

from .gui_tooltips import help_tip
from .gui_shell import Card
from .gui_plot_controls import PlotControlsMixin
from .gui_theme import set_button_active
from .gui_worker import stack_display_label


_PAIR_WITHOUT_WCS = (
    'Two-star Gaia matching needs a known pixel scale. '
    'Select at least three Gaia stars or use Cluster pixel scale for angular separations.'
)


class AstrometryWorkspace(PlotControlsMixin):
    def __init__(self, parent, app):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        self.app = app
        self.root, self.theme = app.root, app.theme
        self.arrays, self.artists = [], []
        self._selected_match = None
        self._header_wcs = None
        self._orientation_hint = None
        self._cursor_xy = None
        from matplotlib.transforms import Affine2D
        self._view_transform = Affine2D()
        self._view_bounds = None
        self.images = {}
        self.current_path = None
        self.data = None
        self.header = None
        self.points = []
        self.solution = None
        self.busy = False
        self.events = queue.Queue()
        self.cancel_event = threading.Event()
        self._identifier_cancel = threading.Event()
        self.overlays = []
        self.widgets = []
        from .gui_shell import WorkspaceLayout
        self.layout = WorkspaceLayout(app,parent)
        sidebar,self.search_button = self.layout.drawer('search','Search settings',440)
        sidebar.columnconfigure(0,weight=1); sidebar.rowconfigure(0,weight=1)
        self.controls_scroller = tk.Canvas(sidebar,highlightthickness=0,yscrollincrement=20)
        self.controls_scroller.grid(row=0,column=0,sticky='nsew')
        scrollbar = ttk.Scrollbar(sidebar,orient='vertical',command=self.controls_scroller.yview)
        scrollbar.grid(row=0,column=1,sticky='ns')
        self.controls_scroller.configure(yscrollcommand=scrollbar.set)
        left = ttk.Frame(self.controls_scroller,padding=(0,0,0,0))
        left.columnconfigure(0,weight=1)
        window = self.controls_scroller.create_window((0,0),window=left,anchor='nw')
        self._controls_window = window
        self.controls_scroller.bind('<Map>', self.remap_controls)
        left.bind('<Configure>',lambda _:self.controls_scroller.configure(scrollregion=self.controls_scroller.bbox('all')))
        self.controls_scroller.bind('<Configure>',lambda event:self.controls_scroller.itemconfigure(window,width=event.width))
        self.viewer = self.layout.plot
        self.viewer.rowconfigure(0,weight=0)
        self.viewer.rowconfigure(1,weight=1)
        header = self.layout.actions
        controls = Card(left,padding=16)
        controls._appearance_surface = True
        controls.grid(row=0, column=0, sticky='ew')
        controls.columnconfigure(0, weight=1)
        self.files_button = ttk.Button(header,text='Files…',command=self.open_image)
        self.files_button.grid(row=0,column=1,padx=(5,0))
        self.search_button.grid_configure(column=2)
        self.widgets.append(self.files_button)
        self.selected = tk.StringVar()
        self.selector = help_tip(ttk.Combobox(header, textvariable=self.selected, state='readonly',width=30),
                                 lambda: self.current_path or 'Choose a saved stack and percentage group. This selection is independent of the alignment preview.')
        self.selector.grid(row=0, column=0, sticky='ew')
        self.selector.bind('<<ComboboxSelected>>', self.show_selected)
        self.match_button = help_tip(ttk.Button(header, text='Match Gaia', command=self.match, state='disabled',style='Primary.TButton'),
                                    'Match selected stars to Gaia DR3, accounting for proper motion and annual parallax. Only the search region is sent to the catalogue service; no images are uploaded.')
        self.match_button.grid(row=0,column=4,padx=(5,0))
        fields = ttk.Frame(controls)
        fields.grid(row=2, column=0, sticky='ew', pady=(8, 0))
        fields.columnconfigure((0,1),weight=1)
        self.field = tk.StringVar()
        self.date = tk.StringVar()
        self.radius = tk.StringVar(value='30')
        self.magnitude = tk.StringVar(value='18')
        self.scale_hint = tk.StringVar()
        from .gui import entry
        self.search_options = tk.BooleanVar(value=False)
        advanced = ttk.Frame(controls)
        advanced.grid(row=3, column=0, sticky='ew', pady=(8,0))
        advanced.grid_remove()
        help_tip(ttk.Checkbutton(fields, text='Search options', variable=self.search_options,
                     command=lambda: advanced.grid() if self.search_options.get() else advanced.grid_remove()),
                 'Optional search area, catalogue depth and pixel-scale hint. Defaults come from the FITS header when available.').grid(row=2,column=0,columnspan=2,sticky='w',pady=(6,0))
        for column, (label, variable, width, tip) in enumerate([
                ('Field centre / target', self.field, 24, 'RA, Dec in degrees or hourangle/degree strings, e.g. 13:29:52.7, +47:11:43. A target name uses CDS lookup. Header coordinates are only a search hint.'),
                ('Observation date (UTC)', self.date, 18, 'Required observation epoch, YYYY-MM-DD or YYYY-MM-DDTHH:MM:SS. Used to propagate Gaia positions.'),
                ('Radius (arcmin)', self.radius, 8, 'Gaia search radius, up to 60 arcminutes. Suggested from the FITS field size when available, with pointing margin. Editable; it must cover the selected stars. A large radius in a crowded field can exceed the catalogue limit.'),
                ('Gaia G limit', self.magnitude, 8, 'Include Gaia sources brighter than this magnitude. At most 5000 sources are fetched; patterns are searched throughout the catalogue, including faint local groups.'),
                ('Approx. scale', self.scale_hint, 10, 'Optional arcsec per OUTPUT pixel. Suggested from the FITS WCS when available, including drizzle pixel width. Tried first within a factor of two, then automatically relaxed if no pattern is found. This is not a measured calibration.')]):
            target, col = (fields,column) if column < 2 else (advanced,column-2)
            help_tip(ttk.Label(target, text=label), tip).grid(row=0, column=col, sticky='w', padx=4)
            widget = help_tip(entry(target, textvariable=variable, width=width), tip)
            widget.grid(row=1, column=col, sticky='ew', padx=4)
            self.widgets.append(widget)
        actions = self.star_actions = ttk.Frame(self.viewer)
        actions.grid(row=0, column=0, sticky='ew', pady=(0, 3))
        actions.columnconfigure(0,weight=1)
        self.expand_button = self.layout.maximize_button(actions,'astro')
        self.expand_button.grid(row=0,column=5,sticky='e',padx=(4,0))
        self.pick = tk.BooleanVar(value=True)
        self.removing_stars = False
        self.pick_button = help_tip(ttk.Checkbutton(actions, text='Select stars', variable=self.pick, command=self.select_mode),
                                   'Click at least two isolated stars. With a known scale, two-star matching compares separation and relative brightness; without FITS orientation the identification is provisional and mirror parity remains ambiguous. Three or more allow a blind pattern search. Centres are fitted locally. After matching, select a green circle or a list row to highlight it and enable coordinate copying. Use Remove stars to remove candidates. Six or more stars are recommended. Right-drag to pan and scroll to zoom without changing star selections.')
        self.pick_button.grid(row=0,column=0,sticky='w',padx=(0,4),pady=3)
        self.find_button = ttk.Button(actions, text='Find Stars', command=self.find_stars)
        self.find_button.grid(row=0,column=1,padx=2)
        self.remove_button = help_tip(ttk.Button(actions, text='Remove stars', command=self.remove_mode),
            'Toggle removal mode, then click marked stars to remove them. Empty-space clicks do nothing. Select stars exits removal mode. Right-drag pans; scrolling zooms.')
        self.remove_button.grid(row=0,column=2,padx=2)
        self.clear_button = ttk.Button(actions, text='Clear stars', command=self.clear)
        self.clear_button.grid(row=0,column=3,padx=2)
        self.cancel_button = ttk.Button(header, text='Cancel', command=self.cancel, state='disabled')
        self.cancel_button.grid(row=0,column=5,padx=(5,0))
        self.cancel_button.grid_remove()
        self.widgets += [self.selector,self.match_button,self.pick_button,self.find_button,self.remove_button,self.clear_button]
        self.figure = Figure(figsize=(10, 7), dpi=100, facecolor='#f8fafc', layout='constrained')
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.viewer)
        self.canvas.get_tk_widget().grid(row=1, column=0, sticky='nsew')
        self.viewer._appearance_surface = True
        viewer_actions = ttk.Frame(self.viewer,padding=(4,4))
        viewer_actions.grid(row=2,column=0,sticky='ew')
        viewer_actions.columnconfigure(0,weight=1)
        self.copy_coords_button = help_tip(ttk.Button(viewer_actions,text='Copy ICRS',padding=(6,3),command=self.copy_coordinates,state='disabled'),
            'Select a matched star on the plot or in the list, then copy its ICRS position as HH MM SS.ssss ±DD MM SS.sss for Aladin’s search box. Positions refer to the observation epoch.')
        self.copy_coords_button.grid(row=0,column=2,sticky='e',padx=(8,0))
        self.north_up = tk.BooleanVar(value=False)
        self.north_button = help_tip(ttk.Button(viewer_actions, text='North up',
            command=self.toggle_north_up, state='disabled'),
            'Toggle north up / east left at the image centre. Requires a Gaia solution or celestial FITS WCS. '
            'Display only: saved pixels and reference coordinates stay unchanged. Click again for camera orientation.')
        self.north_button.grid(row=0,column=1,sticky='e',padx=(8,0))
        self.coordinates = tk.StringVar(value='ICRS: load a calibrated image or match Gaia.')
        self.coordinates_label = help_tip(ttk.Label(viewer_actions,width=1,textvariable=self.coordinates, anchor='w', padding=(0, 4)),
                 lambda: self.coordinates.get()+'\nCursor position in ICRS: RA in hours:minutes:seconds and declination in degrees:minutes:seconds. '
                 'Uses the fitted observation-epoch solution, or the image’s celestial FITS WCS. '
                 'x/y are zero-based output pixels.')
        self.coordinates_label.grid(row=0,column=0,sticky='ew')
        self.build_plot_controls(selection=self.pick)
        self.canvas._pastra_gestures.view.on_mirror = self.update_orientation
        self.viewer.bind('<Configure>',self.resize_actions,add='+')
        from .gui_scale_calibration import ClusterCalibration
        self.cluster = ClusterCalibration(self, left)
        self.app.bind_sidebar_wheel(self.controls_scroller)
        self.canvas.mpl_connect('button_press_event', self.select_star)
        self.canvas.mpl_connect('motion_notify_event', self.cursor_moved)
        self.canvas.mpl_connect('figure_leave_event', self.cursor_left)
        self.report = tk.StringVar()
        summary = self.summary_panel = ttk.Frame(parent, padding=(8,2))
        summary.grid(row=1,column=0,sticky='ew')
        summary.columnconfigure(0,weight=1)
        report_label = help_tip(ttk.Label(summary, textvariable=self.report, wraplength=800),
                 'Scale and north direction refer to the centre of this output image. North is measured from +y toward +x with origin at the lower left. Errors are conditional formal 1-sigma values; catalogue matching, distortion and atmospheric systematics are not independently validated.')
        report_label.grid(row=0,column=0,sticky='ew')
        report_label.bind('<Configure>',lambda event: report_label.configure(wraplength=max(100,event.width)))
        self.save_button = help_tip(ttk.Button(summary,text='Save FITS',command=self.save,state='disabled'),
            'Save the calibrated image, fitted sky coordinates, Gaia matches and uncertainties in a FITS file.')
        self.save_button.grid(row=0,column=1,padx=(8,6),sticky='e')
        self.csv_button = help_tip(ttk.Button(summary,text='Export CSV',command=self.export_csv),
            'Export selected reference-star positions and available Gaia matches.')
        self.csv_button.grid(row=0,column=2,sticky='e')
        self.widgets.append(self.csv_button)
        self._cell_copy_buttons = {}
        table = self.table_panel = ttk.Frame(parent)
        table.grid(row=2,column=0,sticky='ew',padx=8)
        table.columnconfigure(0,weight=1)
        self.matches = ttk.Treeview(table, columns=('star','identifier','id','ra','dec','residual'), show='headings', height=2, selectmode='browse')
        for column, title, width in [('star','Star',50),('identifier','Identifier',180),('id','Gaia DR3 source',270),('ra','Epoch RA (deg)',190),('dec','Epoch Dec (deg)',190),('residual','Residual (arcsec)',140)]:
            self.matches.heading(column,text=title)
            self.matches.column(column,width=width,anchor='center')
        self.matches.grid(row=0,column=0,sticky='ew')
        self.table_scroll = ttk.Scrollbar(table,orient='horizontal',command=self.matches.xview)
        self.table_scroll.grid(row=1,column=0,sticky='ew')
        self.matches.configure(xscrollcommand=self.scroll_table)
        self.results_button=ttk.Button(header,text='Results',command=lambda:self.set_results(
            not self.summary_panel.winfo_manager()))
        self.results_button.grid(row=0,column=3,padx=(5,0))
        self.set_results(False)
        # Reserve a useful image area on short laptop/remote desktops. The
        # remaining catalogue rows are still available by scrolling the list.
        parent.bind('<Configure>', lambda event: self.matches.configure(
            height=3 if event.height >= 650 else 2), add='+')
        self.matches.column('id',minwidth=250)
        self.matches.column('ra',minwidth=190)
        self.matches.column('dec',minwidth=190)
        self.matches.bind('<<TreeviewSelect>>', self.highlight_match)
        self.matches.bind('<Configure>',lambda _:self.root.after_idle(self.refresh_copy_buttons))
        self.matches.configure(yscrollcommand=lambda *_:self.root.after_idle(self.refresh_copy_buttons))
        self.status = tk.StringVar(value='Open a stacked FITS with Files or select an observation.')
        ax=self.figure.add_subplot()
        ax.set_axis_off()
        ax.text(.5,.5,'Open a stacked FITS with Files',ha='center',transform=ax.transAxes)
        # Keep long catalogue warnings from consuming the plot on laptop/CI
        # displays. The complete text remains available on hover and in errors.
        status = help_tip(ttk.Label(parent,textvariable=self.status,width=1,padding=(7,4)),
                          lambda: self.status.get())
        status.grid(row=3,column=0,sticky='ew')
        self.layout.summary.extend((summary,table,status))
        self.layout.after_focus = self.focus_changed
        for variable in (self.field,self.date,self.radius,self.magnitude,self.scale_hint):
            variable.trace_add('write',self.settings_changed)
        self.app.root.after(100, self.poll)

    def open_image(self):
        from .gui_preferences import observation_directory
        path = filedialog.askopenfilename(parent=self.root,title='Open stacked FITS for astrometry',
            initialdir=observation_directory(self.current_path,self.app.history.start('result')),
            filetypes=[('FITS images','*.fits *.fit *.fts')])
        if path and self.cluster.select(path):
            self.app.history.remember('result', Path(path).parent)
            self.layout.show(None)

    def add_result(self, result):
        """Include batch members and preserve the user's current calibration image."""
        preferred = {}
        for info in result['images']:
            path = str(Path(info['path']).resolve())
            preferred[path] = info['title']
        for folder in result['jobs'].values():
            folder = Path(folder).resolve()
            for path in sorted((folder/'data').glob('stack_*.fits')):
                self.images[str(path)] = stack_display_label(path, preferred.get(str(path)))
        for path, title in preferred.items():
            self.images[path] = stack_display_label(path, title)
        # Stable numbering disambiguates duplicate result names; full paths are in hover help.
        self.labels = {f'{index}. {label}': path for index, (path, label) in enumerate(self.images.items(), 1)}
        self.selector.configure(values=list(self.labels))
        if self.current_path not in self.images:
            self.current_path = next(iter(preferred), next(iter(self.images), None))
        if self.current_path:
            self.selected.set(next(label for label, path in self.labels.items() if path == self.current_path))
            # Do not disturb an existing image's pan/zoom when another result arrives.
            if self.data is None:
                self.show_selected()

    def show_selected(self, _=None):
        from astropy.io import fits
        if self.busy:
            return
        path = self.labels.get(self.selected.get())
        if path is None:
            return
        try:
            data, header = fits.getdata(path, header=True, memmap=False)
            if data.ndim != 2 or not np.isfinite(data).any():
                raise ValueError('Choose a two-dimensional stack containing finite pixels.')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot load calibration image', str(exc), parent=self.app.root)
            return
        self._identifier_cancel.set()
        lost_solution = self.solution is not None
        self.set_results(False)
        self.current_path, self.data, self.header = path, data, header
        self.clear_measurement()
        self.points, self.solution, self.overlays = [], None, []
        self._selected_match, self._cursor_xy = None, None
        from .gui_measure import header_calibration
        self._header_wcs, _ = header_calibration(header)
        if lost_solution:
            self.refresh_calibration_views()
        self.report.set('')
        self.matches.delete(*self.matches.get_children())
        self.save_button.configure(state='disabled')
        self.update_copy_buttons()
        # Stack products retain their source headers separately in older results.
        merged = fits.Header()
        for name in ('source_header.txt', 'observation_header.txt'):
            companion = Path(path).parent/name
            if companion.is_file():
                try:
                    merged.update(fits.Header.fromtextfile(companion))
                except (OSError,ValueError):
                    pass
        source_header = merged.copy()
        merged.update(header)
        from .astrometry import field_hint, search_hints, header_orientation_hint
        from astropy.time import Time
        self._orientation_hint = header_orientation_hint(header, source_header)
        self.field.set(field_hint(merged))
        date = merged.get('DATE-OBS', '')
        if not date and 'MJD-OBS' in merged:
            date = Time(merged['MJD-OBS'], format='mjd').utc.isot
        self.date.set(str(date))
        scale, radius = search_hints(header, data.shape, source_header)
        if self._orientation_hint is None:
            scale = self._cluster_scale() or scale
        self.scale_hint.set('' if scale is None else f'{scale:.8g}')
        self.radius.set(f'{radius:.4g}')
        self.match_button.configure(state='normal')
        self.figure.clear()
        ax = self.figure.add_subplot()
        self.arrays = [np.ma.masked_invalid(data)]
        self.artists = [ax.imshow(self.arrays[0], origin='lower', interpolation='nearest')]
        self.register_measurement(self.artists[0], header=header, path=path)

        # These are actual output pixels, not the alignment viewer's reference grid.
        ax.set_xlabel('Stack x (pixels)')
        ax.set_ylabel('Stack y (pixels)')
        self.toolbar.update()
        self.update_orientation(reset=True)
        self.reset_display()
        self.faint.attach(self.artists, [self.data])
        self.update_coordinates()
        self.status.set('Select at least two isolated stars, preferably six or more, then Match Gaia.'
                        if self._orientation_hint is not None else
                        'Select two stars with a known pixel scale for a provisional match, or at least three for a blind match.')
        self.apply_theme()

        self.cluster.selected()

    def apply_theme(self):
        self.app.theme.figure(self.figure)
        self.canvas.draw_idle()
        self.refresh_copy_buttons()

    def resize_actions(self, event):
        narrow = event.width < 505*self.root.ui_font_scale
        if getattr(self,'_narrow',None) == narrow:
            return
        self._narrow = narrow
        for i,button in enumerate((self.find_button,self.remove_button,self.clear_button)):
            button.configure(padding=(6,4),text=(('Find','Remove','Clear') if narrow else
                              ('Find stars','Remove stars','Clear stars'))[i])
        self.copy_coords_button.grid_configure(row=int(narrow))
        self.north_button.grid_configure(row=int(narrow))
        self.coordinates_label.grid_configure(columnspan=3 if narrow else 1)

    def focus_changed(self, name):
        if not name:
            self.set_results(self.results_visible)

    def scroll_table(self, first, last):
        self.table_scroll.set(first,last)
        if float(first)<=0 and float(last)>=1:
            self.table_scroll.grid_remove()
        else:
            self.table_scroll.grid()
        self.root.after_idle(self.refresh_copy_buttons)

    def set_results(self, visible):
        self.results_visible = visible
        set_button_active(self.results_button,visible)
        if self.layout.focused:
            return
        for widget in (self.summary_panel,self.table_panel):
            if visible:
                widget.grid()
            else:
                widget.grid_remove()

    def remap_controls(self, _=None):
        # On macOS, a Canvas window can be painted over when a notebook page is
        # mapped again. Remap its child after the Canvas has finished painting.
        self.root.after_idle(self._restore_controls)

    def _restore_controls(self):
        canvas = self.controls_scroller
        if not canvas.winfo_exists() or not canvas.winfo_ismapped():
            return
        canvas.itemconfigure(self._controls_window, state='hidden')
        self.root.after_idle(lambda: canvas.itemconfigure(self._controls_window, state='normal')
                             if canvas.winfo_exists() else None)

    def refresh_copy_buttons(self):
        from tkinter import font as tkfont
        rows = set(self.matches.get_children())
        selected = set(self.matches.selection())
        for key in list(self._cell_copy_buttons):
            if key[0] not in rows:
                self._cell_copy_buttons.pop(key).destroy()
        font = tkfont.Font(font=ttk.Style(self.root).lookup('Treeview','font'))
        for item in rows:
            for column, tip in (
                ('id', 'Copy Gaia source ID'),
                ('ra', 'Copy ICRS RA in decimal degrees at the observation epoch'),
                ('dec', 'Copy ICRS Dec in decimal degrees at the observation epoch'),
            ):
                key = (item, column)
                if key not in self._cell_copy_buttons:
                    button = help_tip(ttk.Button(self.matches, style='Icon.TButton',
                        command=lambda item=item, column=column:self.copy_match_value(item, column)), tip)
                    self._cell_copy_buttons[key] = button
                button = self._cell_copy_buttons[key]
                button.configure(image=self.theme.copy_icons[self.theme.mode],
                                 style='Selected.Icon.TButton' if item in selected else 'Icon.TButton',
                                 state='disabled' if self.busy else 'normal')
                bounds = self.matches.bbox(item, column)
                if not bounds:
                    button.place_forget()
                    continue
                x,y,width,height = bounds
                if y+height > self.matches.winfo_height()-8:
                    button.place_forget()
                    continue
                value = self.matches.set(item, column)
                # Keep the value centred and place its icon immediately after it.
                button.place(x=min(x+width-28,x+(width+font.measure(value))/2+5),
                             y=y+(height-24)/2,width=24,height=24)

    def copy_match_value(self, item, column):
        if self.busy or self.solution is None or not self.matches.exists(item):
            return
        labels = {'id': 'Gaia source ID', 'ra': 'ICRS RA (degrees)', 'dec': 'ICRS Dec (degrees)'}
        if column not in labels:
            return
        value = self.matches.set(item, column)
        self.root.clipboard_clear()
        self.root.clipboard_append(value)
        self.status.set(f'Copied {labels[column]}: {value}.')

    def settings_changed(self, *_):
        if self.solution is not None and not self.busy:
            self.invalidate()
            self.draw_stars()

    def invalidate(self):
        self._identifier_cancel.set()
        self.matches.delete(*self.matches.get_children())
        self.solution = None
        self._selected_match = None
        self.update_orientation()
        self.update_coordinates()
        self.save_button.configure(state='disabled')
        self.update_copy_buttons()
        self.report.set('')
        self.cluster.selected()
        self.refresh_calibration_views()

    def refresh_calibration_views(self):
        """Keep existing rulers and the PSF table in sync with live calibration."""
        self.app.refresh_measurement()
        if hasattr(self.app, 'binary'):
            self.app.binary.refresh_measurement()
            self.app.binary.show_measurements()

    def clear(self):
        if self.busy:
            return
        self.points = []
        self.invalidate()
        self.draw_stars()

    def remove_mode(self):
        if self.busy:
            return
        if self.measuring():
            self.measure_enabled.set(False)
            self.clear_measurement()
        self.removing_stars = not self.removing_stars
        self.pick.set(False)
        if str(self.toolbar.mode) == 'pan/zoom':
            self.toolbar.pan()
        elif str(self.toolbar.mode) == 'zoom rect':
            self.toolbar.zoom()
        self.refresh_navigation()

    def select_mode(self):
        if self.pick.get():
            self.removing_stars = False
        super().select_mode()

    def navigate(self, mode):
        self.removing_stars = False
        super().navigate(mode)

    def refresh_navigation(self):
        super().refresh_navigation()
        set_button_active(self.remove_button, self.removing_stars)

    def toggle_north_up(self):
        if self.busy or self.data is None:
            return
        self.north_up.set(not self.north_up.get())
        self.update_orientation(reset=True)
        self.draw_stars()

    def update_orientation(self, *, reset=False):
        """Change only the artist transform; all science/clicks use stack pixels."""
        from matplotlib.transforms import Affine2D
        wcs = self.solution.celestial_wcs if self.solution is not None else self._header_wcs
        if wcs is None:
            self.north_up.set(False)
        transform = Affine2D()
        if self.data is None or not self.figure.axes:
            return
        height, width = self.data.shape
        bounds = (-.5, width-.5, -.5, height-.5)
        if self.north_up.get():
            from .gui_orientation import north_up_transform
            try:
                transform, bounds = north_up_transform(wcs, self.data.shape)
            except (ValueError, TypeError, AttributeError) as exc:
                self.north_up.set(False)
                self.status.set(f'Cannot orient this image: {exc}')
        changed = not np.allclose(transform.get_matrix(), self._view_transform.get_matrix())
        self._view_transform, self._view_bounds = transform, bounds
        ax = self.figure.axes[0]
        self.artists[0].set_transform(transform + ax.transData)
        active = self.north_up.get()
        east = 'right' if self.canvas._pastra_gestures.view.mirrored else 'left'
        ax.set_xlabel(f'View x (pixels · east {east})' if active else 'Stack x (pixels)')
        ax.set_ylabel('View y (pixels · north up)' if active else 'Stack y (pixels)')
        set_button_active(self.north_button, active)
        self.update_copy_buttons()
        if changed or reset:
            ax.set_xlim(bounds[:2]); ax.set_ylim(bounds[2:])
            # Discard zoom history expressed in the previous orientation.
            self.toolbar.update()
            self.toolbar.push_current()
            self._cursor_xy = None
            self.update_coordinates()
        self.refresh_measurement()
        self.faint.sync_transform()
        self.canvas.draw_idle()

    def select_star(self, event):
        if self.measuring():
            return
        if (self.busy or self.data is None or self.toolbar.mode
                or event.button != 1 or event.inaxes not in self.figure.axes
                or event.xdata is None or event.ydata is None):
            return
        if not (self.pick.get() or self.removing_stars or self.solution is not None):
            return
        from .astrometry import astrometric_centroid, CalibrationError
        view_location = np.array([event.xdata,event.ydata])
        location = self._view_transform.inverted().transform(view_location)
        if self.points:
            # Hit-test the visible marker, independent of image zoom and drizzle
            # scale. Where markers overlap, remove only the closest one.
            transform = event.inaxes.transData
            positions = transform.transform(self._view_transform.transform([[p['x'], p['y']] for p in self.points]))
            distances = np.linalg.norm(positions-transform.transform(view_location), axis=1)
            i = int(np.argmin(distances))
            if distances[i] <= 8*event.inaxes.figure.dpi/72:
                if self.solution is not None and not self.removing_stars:
                    if i+1 in self.solution.matches['image_index']:
                        self.matches.selection_set(str(i+1))
                        self.matches.see(str(i+1))
                        self.highlight_match()
                    else:
                        self.matches.selection_remove(*self.matches.selection())
                        self.highlight_match()
                    return
                self.points.pop(i)
                self.invalidate()
                self.draw_stars()
                return
        if self.solution is not None:
            self.matches.selection_remove(*self.matches.selection())
            self.highlight_match()
        if self.removing_stars or not self.pick.get():
            return
        if len(self.points)>=30:
            self.status.set('Select at most 30 stars; remove a circle before adding another.')
            return
        try:
            self.points.append(astrometric_centroid(self.data,location))
        except CalibrationError as exc:
            self.status.set(str(exc))
            return
        self.invalidate()
        self.draw_stars()

    def _cluster_scale(self):
        entry = self.cluster.applied.get(self.current_path)
        if entry:
            return entry[1]['calibration_scale']
        if self.header is not None and self.header.get('ASTMODE') == 'SCALE':
            from .gui_measure import header_calibration
            return header_calibration(self.header)[1]
        return None

    def _pair_guidance(self):
        from .gui_measure import separation
        value = getattr(self, 'scale_hint', None)
        try:
            scale = float(value.get()) if value is not None and value.get().strip() else self._cluster_scale()
        except (ValueError, TypeError):
            scale = None
        if scale is None or not np.isfinite(scale) or scale <= 0:
            return '2 stars selected · ' + _PAIR_WITHOUT_WCS
        pixels, arcsec = separation([(p['x'], p['y']) for p in self.points], scale=scale)
        return (f'Marker separation {pixels:.2f} px ≈ {arcsec:.3f}″ using the known scale. '
                'Match Gaia compares separation and relative brightness. Without FITS orientation, '
                'the match is provisional and mirror parity remains ambiguous.')

    def draw_stars(self):
        for artist in self.overlays:
            artist.remove()
        self.overlays = self.plot_stars(self.figure.axes[0])
        if self.solution is None:
            if len(self.points) == 2 and self._orientation_hint is None:
                self.status.set(self._pair_guidance())
            else:
                minimum = 2 if self._orientation_hint is not None else 3
                self.status.set(f'{len(self.points)} selected · at least {minimum} Gaia stars required · 6 or more recommended.')
        self.app.theme.figure(self.figure)
        self.canvas.draw_idle()
        self.refresh_copy_buttons()

    def plot_stars(self, ax):
        overlays = []
        matched=set() if self.solution is None else set(self.solution.matches['image_index'])
        for i,p in enumerate(self.points,1):
            color='#35a66b' if i in matched else '#d89100'
            x, y = self._view_transform.transform([p['x'],p['y']])
            overlays.extend(ax.plot(x,y,'o',mfc='none',mec=color,ms=12))
            label = ax.text(x+6,y+6,str(i),color=color,fontsize=10,clip_on=True)
            label.set_in_layout(False)
            overlays.append(label)
        if self.solution is not None:
            t=self.solution.matches
            predicted = self._view_transform.transform(np.column_stack([t['predicted_x'],t['predicted_y']]))
            overlays.extend(ax.plot(predicted[:,0],predicted[:,1],'+',color='#007bbc',ms=9))
        if self.solution is not None and self._selected_match is not None:
            selected = self.solution.matches[self.solution.matches['image_index'] == self._selected_match]
            if len(selected):
                row = selected[0]
                x, y = self._view_transform.transform([row['x'], row['y']])
                overlays.extend(ax.plot(x, y, 'o', mfc='none', mec='#cf25bd',
                                             mew=2.5, ms=23, zorder=10, scalex=False, scaley=False))
                left = x > np.mean(ax.get_xlim())
                below = y > np.mean(ax.get_ylim())
                label = ax.annotate(f"Star {int(row['image_index'])} · Gaia {int(row['source_id'])}",
                    (x, y), xytext=(-12 if left else 12, -15 if below else 15),
                    ha='right' if left else 'left', va='top' if below else 'bottom',
                    textcoords='offset points', fontsize=10,
                    color='#cf25bd', zorder=11, annotation_clip=True,
                    bbox=dict(facecolor=self.theme.colors['field'], edgecolor='#cf25bd', alpha=.9, boxstyle='round,pad=0.3'))
                label.set_in_layout(False)
                overlays.append(label)
        return overlays

    def highlight_match(self, _=None):
        selected = self.matches.selection()
        self._selected_match = int(selected[0]) if selected and self.solution is not None else None
        self.update_copy_buttons()
        if self._selected_match is not None:
            rows = self.solution.matches[self.solution.matches['image_index'] == self._selected_match]
            if len(rows):
                x, y = float(rows[0]['x']), float(rows[0]['y'])
                self._reveal_position(x, y)
                self._cursor_xy = (x, y)
                self.update_coordinates()
        if self.data is not None:
            self.draw_stars()

    def _reveal_position(self, x, y):
        """Keep the zoom level; pan only when the selected star is off-screen."""
        ax = self.figure.axes[0]
        x, y = self._view_transform.transform([x, y])
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        if min(xlim) <= x <= max(xlim) and min(ylim) <= y <= max(ylim):
            return
        def limits(old, value, size):
            width = abs(old[1]-old[0])
            center = np.clip(value, -.5+width/2, size-.5-width/2) if width < size else (size-1)/2
            bounds = (center-width/2, center+width/2)
            return bounds[::-1] if old[0] > old[1] else bounds
        self.toolbar.push_current()
        bounds = self._view_bounds
        ax.set_xlim(limits(xlim, x, bounds[1]-bounds[0]))
        ax.set_ylim(limits(ylim, y, bounds[3]-bounds[2]))
        self.toolbar.push_current()

    def cursor_moved(self, event):
        if self.data is None or event.inaxes not in self.figure.axes or event.xdata is None or event.ydata is None:
            self.cursor_left()
            return
        x, y = self._view_transform.inverted().transform([event.xdata, event.ydata])
        h, w = self.data.shape
        self._cursor_xy = (x, y) if -.5 <= x < w-.5 and -.5 <= y < h-.5 else None
        self.update_coordinates()

    def cursor_left(self, _=None):
        self._cursor_xy = None
        self.update_coordinates()

    def update_coordinates(self):
        wcs = self.solution.celestial_wcs if self.solution is not None else self._header_wcs
        if self._cursor_xy is None:
            self.coordinates.set('ICRS: move the pointer over the image.' if wcs is not None else
                                 'ICRS unavailable — match Gaia to calibrate this image.')
            return
        x, y = self._cursor_xy
        pixels = f'x {x:.2f}, y {y:.2f} px'
        if wcs is None:
            self.coordinates.set('ICRS unavailable — match Gaia first.  |  '+pixels)
            return
        try:
            from astropy import units as u
            sky = wcs.pixel_to_world(x, y).icrs
            if not np.isfinite([sky.ra.deg, sky.dec.deg]).all(): raise ValueError('Outside WCS')
            ra = sky.ra.to_string(unit=u.hourangle, sep=':', precision=3, pad=True)
            dec = sky.dec.to_string(unit=u.deg, sep=':', precision=2, pad=True, alwayssign=True)
            self.coordinates.set(f'ICRS  RA {ra}  Dec {dec}  |  {pixels}')
        except (ValueError, TypeError, AttributeError):
            self.coordinates.set('ICRS unavailable at this position.  |  '+pixels)

    def set_busy(self, busy):
        self.busy=busy
        for widget in self.widgets:
            widget.configure(state='disabled' if busy else ('readonly' if widget is self.selector else 'normal'))
        self.cancel_button.configure(state='normal' if busy else 'disabled')
        if busy:
            self.cancel_button.grid()
            self.layout.restore()
        else:
            self.cancel_button.grid_remove()
        self.save_button.configure(state='normal' if not busy and (self.solution is not None or self.current_path in self.cluster.applied) else 'disabled')
        self.update_copy_buttons()

    def update_copy_buttons(self):
        self.north_button.configure(state='normal' if not self.busy and self.data is not None
                                    and ((self.solution is not None and not self.solution.provisional) or
                                         (self.solution is None and self._header_wcs is not None)) else 'disabled')
        enabled = self.solution is not None and not self.busy and self._selected_match is not None
        self.copy_coords_button.configure(state='normal' if enabled else 'disabled')
        self.refresh_copy_buttons()

    def copy_coordinates(self):
        if self.busy or self.solution is None or self._selected_match is None:
            return
        rows = self.solution.matches
        rows = rows[rows['image_index'] == self._selected_match]
        if not len(rows):
            return
        from astropy.coordinates import SkyCoord
        from astropy import units as u
        sky = SkyCoord(float(rows[0]['gaia_ra'])*u.deg, float(rows[0]['gaia_dec'])*u.deg, frame='icrs')
        ra = sky.ra.to_string(unit=u.hourangle, sep=' ', precision=4, pad=True)
        dec = sky.dec.to_string(unit=u.deg, sep=' ', precision=3, pad=True, alwayssign=True)
        self.root.clipboard_clear()
        self.root.clipboard_append(f'{ra} {dec}')
        self.status.set(f'Star {self._selected_match}: copied ICRS position for Aladin (observation epoch).')

    def _run(self, action):
        self.cancel_event=threading.Event()
        self.set_busy(True)
        def work():
            try:
                result=action()
                self.events.put(('done', result))
            except Exception as exc:
                self.events.put(('error', str(exc)))
        threading.Thread(target=work,daemon=True).start()

    def find_stars(self):
        if self.busy or self.data is None:
            return
        data=self.data
        self.invalidate()
        self.status.set('Finding and measuring candidate stars…')
        def action():
            from .astrometry import find_astrometry_stars
            return ('stars', find_astrometry_stars(data, self.cancel_event))
        self._run(action)

    def match(self):
        if self.busy or self.data is None:
            return
        from astropy.time import Time
        from .astrometry import CalibrationError
        try:
            if len(self.points)<2:
                raise CalibrationError('Select at least two well-separated stars first.')
            if not self.date.get().strip():
                raise CalibrationError('The header has no observation date. Enter the UTC date first.')
            date=Time(self.date.get().strip()).utc.isot
            field=self.field.get()
            radius,magnitude=float(self.radius.get()),float(self.magnitude.get())
            scale=float(self.scale_hint.get()) if self.scale_hint.get().strip() else None
            if len(self.points)==2 and self._orientation_hint is None and (scale is None or not np.isfinite(scale) or scale <= 0):
                raise CalibrationError(self._pair_guidance())
        except (ValueError,TypeError) as exc:
            messagebox.showerror('Cannot match Gaia', str(exc), parent=self.app.root)
            return
        points=np.array([[p['x'],p['y']] for p in self.points])
        sigma=np.array([p['sigma_px'] for p in self.points])
        fluxes=np.array([p.get('flux',np.nan) for p in self.points])
        shape=self.data.shape
        orientation_hint=self._orientation_hint
        self.invalidate()
        self.status.set('Resolving field centre…')
        def action():
            from .gaia import resolve_field, match_gaia
            result = match_gaia(points, resolve_field(field), date, shape, radius, magnitude,
                                sigma_px=sigma, scale_hint=scale, cancel=self.cancel_event,
                                fluxes=fluxes, orientation_hint=orientation_hint,
                                progress=lambda text: self.events.put(('progress', text)))
            return ('solution',result)
        self._run(action)

    def cancel(self):
        self.cancel_event.set()
        if self.busy:
            self.status.set('Cancelling… a pending catalogue request may take up to 25 seconds to return.')

    def poll(self):
        try:
            while True:
                kind,value=self.events.get_nowait()
                if kind=='identifiers':
                    self.apply_identifiers(*value)
                    continue
                if kind=='progress':
                    if not self.cancel_event.is_set(): self.status.set(value)
                else:
                    self.set_busy(False)
                    if self.cancel_event.is_set():
                        self.status.set('Cancelled.')
                        continue
                    if kind=='error':
                        self.status.set(value)
                        messagebox.showerror('Astrometric calibration',value,parent=self.app.root)
                    elif value[0]=='stars':
                        self.points=value[1]
                        self.draw_stars()
                    else:
                        self.solution=value[1]
                        self.update_orientation()
                        self._selected_match = None
                        self.update_coordinates()
                        r=self.solution
                        self.layout.show(None)
                        self.set_results(True)
                        self.matches.delete(*self.matches.get_children())
                        for row in r.matches:
                            self.matches.insert('', 'end', iid=str(int(row['image_index'])), values=(int(row['image_index']),'Looking up…',str(row['source_id']),
                                f"{row['gaia_ra']:.8f}",f"{row['gaia_dec']:.8f}",f"{row['residual_arcsec']:.4f}"))
                        self.lookup_identifiers(r)
                        center=r.wcs.pixel_to_world((self.data.shape[1]-1)/2,(self.data.shape[0]-1)/2)
                        if r.provisional:
                            self.report.set(f'PROVISIONAL · 2 Gaia candidates · mirror parity ambiguous\n'
                                            f'Scale: {r.scale_arcsec:.6f} ± {r.scale_std:.6f} arcsec/pixel (conditional)\n'
                                            'North and full sky mapping require another reference. No independent residual check.')
                        else:
                            self.report.set(f'Scale: {r.scale_arcsec:.6f} ± {r.scale_std:.6f} arcsec/pixel   |   '
                                            f'North: {r.north_deg:.4f}° ± {r.north_std:.4f}°   |   '
                                            f'{len(r.matches)} matches · '+
                                            ('two-star fit (no independent residual check)\n' if len(r.matches)==2 else f'RMS {r.rms_arcsec:.4f} arcsec\n')+
                                            f'Centre RA {center.ra.deg:.8f}°, Dec {center.dec.deg:.8f}°')
                        self.status.set(' '.join(r.warnings))
                        self.draw_stars()
                        self.save_button.configure(state='normal')
                        self.update_copy_buttons()
                        self.refresh_calibration_views()
        except queue.Empty:
            pass
        self.app.root.after(100,self.poll)

    def lookup_identifiers(self, solution):
        self._identifier_cancel.set()
        cancel = self._identifier_cancel = threading.Event()
        ids = [str(row['source_id']) for row in solution.matches]
        def work():
            from .simbad_names import lookup_names
            try:
                names = lookup_names(ids, cancel=cancel)
                failed = False
            except (OSError, ValueError):
                names, failed = {}, True
            if not cancel.is_set():
                self.events.put(('identifiers', (solution, names, failed)))
        threading.Thread(target=work, daemon=True).start()

    def apply_identifiers(self, solution, names, failed=False):
        # A late response must never label a newly loaded image or solution.
        if solution is not self.solution:
            return
        for row in solution.matches:
            item = str(int(row['image_index']))
            if self.matches.exists(item):
                name = names.get(str(row['source_id']), '')
                self.matches.set(item, 'identifier', name or ('Unavailable' if failed else '—'))
        if failed:
            self.status.set(self.status.get() + ' SIMBAD names unavailable; the Gaia calibration is unchanged.')

    def save(self):
        if self.busy or (self.solution is None and self.current_path not in self.cluster.applied):
            return
        from .astrometry import save_solution
        source=Path(self.current_path)
        target=filedialog.asksaveasfilename(parent=self.app.root,title='Save calibrated FITS',
                                           initialdir=source.parent,initialfile=source.stem+'_astrometry.fits',
                                           defaultextension='.fits',filetypes=[('FITS image','*.fits')])
        if not target:
            return
        try:
            saved=(save_solution(source,self.solution,target) if self.solution is not None else self.cluster.save_fits(target))
            self.status.set(f'Saved calibrated image and calibration provenance: {saved}')
        except (OSError,ValueError) as exc:
            messagebox.showerror('Cannot save calibration',str(exc),parent=self.app.root)

    def export_csv(self):
        if self.busy or not self.points:
            self.status.set('Select reference stars first.')
            return
        from .binary_psf import reference_stars
        target = filedialog.asksaveasfilename(parent=self.app.root, title='Export reference-star coordinates',
            initialdir=Path(self.current_path).parent, initialfile='reference_stars.csv',
            defaultextension='.csv', filetypes=[('CSV', '*.csv')])
        if not target:
            return
        try:
            table = reference_stars(self.points, source=self.current_path,
                matches=None if self.solution is None else self.solution.matches,
                provisional=self.solution is not None and self.solution.provisional)
            table.write(target, format='ascii.csv', overwrite=False)
            self.status.set(f'Saved reference-star coordinates: {target}')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot export coordinates', str(exc), parent=self.app.root)
