"""Tk desktop prototype; computation is isolated from the GUI process."""

import json
import os
from pathlib import Path
import queue
import subprocess
import sys
import threading
import tempfile
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np

from .gui_worker import ERROR_PREFIX, RESULT_PREFIX, PROGRESS_PREFIX, SOURCE_PREFIX, parse_groups
from .gui_preferences import DialogHistory
from .desktop import worker_command
from .gui_tooltips import help_tip


def entry(parent, **options):
    """Explicit colours avoid an invisible insertion cursor with macOS themes."""
    return tk.Entry(parent, background='white', foreground='#172536',
                    insertbackground='#111111', insertwidth=2, insertontime=600,
                    insertofftime=300, selectbackground='#2563b9', selectforeground='white',
                    disabledbackground='#e3e8ef', disabledforeground='#667085',
                    relief='flat', highlightthickness=1, highlightbackground='#a3afbe',
                    highlightcolor='#2264b4', font=('Helvetica', 11), **options)


class PastraStackApp:
    def __init__(self, root, initial_result=None):
        self.root = root
        self.history = DialogHistory()
        self.calibration_info = None
        self.levels_timer = None
        self.process = None
        self.events = queue.Queue()
        self.busy = False
        self.cancelled = False
        self.watching = False
        self.watch_generation = 0
        self.watch_queue = []
        self.jobs = {}
        self.source = None
        self.arrays = []
        self.artists = []
        self.preview_jobs = {}
        self.preview_info = None
        self.selections = {}
        self.overlay_artists = []
        self.result_anchors = []
        self.view_mode = 'result'
        self.preview_temp = tempfile.TemporaryDirectory(prefix='pastrastack_preview_')
        self.advanced = {'bayer': 'auto', 'crop': None, 'saturation': None,
                         'reference_index': None, 'reference_xy': None,
                         'aperture_radius': 20., 'search_radius': 8., 'clip_sigma': 5.}
        root.title('PastraStack · Imaging workbench')
        root.geometry(f'{min(1380, root.winfo_screenwidth()-40)}x{min(940, root.winfo_screenheight()-100)}')
        root.minsize(1080, 700)
        root.columnconfigure(0, weight=1)
        root.rowconfigure(1, weight=1)
        root.configure(background='#eef2f6')
        root.protocol('WM_DELETE_WINDOW', self.close)
        style = ttk.Style(root)
        style.theme_use('clam')
        style.configure('.', font=('Helvetica', 11))
        style.configure('TFrame', background='#eef2f6')
        style.configure('TLabel', background='#eef2f6', foreground='#1b2b41')
        style.configure('TLabelframe', background='#eef2f6')
        style.configure('TLabelframe.Label', background='#eef2f6', foreground='#1b2b41')
        style.configure('TCheckbutton', background='#eef2f6')
        style.configure('TButton', padding=(10, 6))
        style.configure('Primary.TButton', background='#2264b4', foreground='white')
        style.map('Primary.TButton', background=[('active', '#174c8b'), ('disabled', '#9aabc0')])
        style.configure('Active.TButton', background='#2264b4', foreground='white')
        style.map('Active.TButton', background=[('active', '#174c8b')], foreground=[('active', 'white')])
        style.configure('Small.TLabel', font=('Helvetica', 10), foreground='#54657b')
        style.configure('Header.TLabel', font=('Helvetica', 22, 'bold'))

        header = ttk.Frame(root, padding=(18, 14))
        header.grid(row=0, column=0, sticky='ew')
        ttk.Label(header, text='PastraStack', style='Header.TLabel').pack(side='left')
        ttk.Label(header, text='  /  Imaging workbench', style='Small.TLabel').pack(side='left', pady=8)
        from .gui_theme import ObservationTheme
        self.theme = ObservationTheme(root)
        self.observation_mode = tk.BooleanVar(value=self.history.locations.get('appearance') == 'observation')
        self.theme_switch = help_tip(ttk.Checkbutton(header, text='Observation mode  ',
            variable=self.observation_mode, command=self.change_theme, style='ObservationSwitch.TCheckbutton'),
            'Use a dark red interface and red image display. This changes visualization only; saved image data stays unchanged.')
        self.theme_switch.pack(side='right')
        self.workspaces = ttk.Notebook(root)
        self.workspaces.grid(row=1, column=0, sticky='nsew')
        self.align_workspace = ttk.Frame(self.workspaces)
        self.align_workspace.columnconfigure(0, weight=1)
        self.align_workspace.rowconfigure(0, weight=1)
        self.workspaces.add(self.align_workspace, text='Align and stack')
        self.astrometry_workspace = ttk.Frame(self.workspaces)
        self.workspaces.add(self.astrometry_workspace, text='Astrometric calibration', state='disabled')
        self.binary_workspace = ttk.Frame(self.workspaces)
        self.workspaces.add(self.binary_workspace, text='PSF fitting', state='disabled')
        body = ttk.Panedwindow(self.align_workspace, orient='horizontal')
        body.grid(row=0, column=0, sticky='nsew')
        from .gui_browser import FileBrowser
        self.browser = FileBrowser(body, self)
        body.add(self.browser, weight=0)
        sidebar = ttk.Frame(body, width=320)
        body.add(sidebar, weight=0)
        sidebar.pack_propagate(False)
        viewer = ttk.Frame(body)
        body.add(viewer, weight=1)
        self._build_setup(sidebar)
        self._build_viewer(viewer)
        self._build_status(self.align_workspace)
        from .gui_astrometry import AstrometryWorkspace
        self.astrometry = AstrometryWorkspace(self.astrometry_workspace, self)
        from .gui_binary import BinaryWorkspace
        self.binary = BinaryWorkspace(self.binary_workspace, self)
        self.change_theme(save=False)
        root.after(200, lambda: (body.sashpos(0, 240), body.sashpos(1, 560)))
        root.after(100, self.poll)
        if initial_result and Path(initial_result).is_dir():
            root.after(300, lambda: self.start_job({'action': 'open', 'path': str(initial_result),
                                                  'groups': self.groups.get()}))

    def change_theme(self, *, save=True):
        self.theme.apply(self.observation_mode.get())
        self.theme_plots()
        self.update_display()
        if save:
            self.history.locations['appearance'] = 'observation' if self.observation_mode.get() else 'standard'
            self.history.save()

    def theme_plots(self):
        if not hasattr(self, 'theme'):
            return
        for figure, canvas in ((self.figure, self.canvas), (self.quality_figure, self.quality_canvas),
                               (self.comparison_figure, self.comparison_canvas)):
            self.theme.figure(figure)
            canvas.draw_idle()
        if hasattr(self, 'astrometry'):
            self.astrometry.apply_theme()
        if hasattr(self, 'binary'):
            self.binary.apply_theme()

    def _build_setup(self, parent):
        actions = ttk.Frame(parent)
        actions.pack(side='bottom', fill='x', pady=(8, 0))
        self.start_button = ttk.Button(actions, text='Align & stack', style='Primary.TButton', command=self.start_stack)
        self.start_button.pack(side='left', fill='x', expand=True)
        self.cancel_button = ttk.Button(actions, text='Cancel', command=self.cancel, state='disabled')
        self.cancel_button.pack(side='left', padx=(6, 0))
        scroller = tk.Canvas(parent, background='#eef2f6', highlightthickness=0, yscrollincrement=20)
        self.sidebar_scroller = scroller
        scrollbar = ttk.Scrollbar(parent, orient='vertical', command=scroller.yview)
        scrollbar.pack(side='right', fill='y')
        scroller.pack(side='left', fill='both', expand=True)
        scroller.configure(yscrollcommand=scrollbar.set)
        parent = ttk.Frame(scroller)
        content = scroller.create_window((0, 0), window=parent, anchor='nw')
        parent.bind('<Configure>', lambda _: scroller.configure(scrollregion=scroller.bbox('all')))
        scroller.bind('<Configure>', lambda event: scroller.itemconfigure(content, width=event.width))
        settings = ttk.LabelFrame(parent, text='Stack settings', padding=12)
        settings.pack(fill='x', pady=(0, 10))
        self.stack_all = tk.BooleanVar(value=True)
        self.observation_choices = {}
        self.observation_buttons = []
        self.stack_all_button = help_tip(ttk.Checkbutton(
            settings, text='Stack all available observations', variable=self.stack_all,
            command=self.toggle_observation_list),
            'Process every science observation discovered in the input. Untick to choose a subset. Each observation is aligned and saved separately.')
        self.stack_all_button.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 6))
        self.observation_list = ttk.Frame(settings)
        self.observation_list.grid(row=1, column=0, columnspan=2, sticky='ew', pady=(4, 0))
        self.refresh_observation_list()
        self.toggle_observation_list()

        self.method = tk.StringVar(value='Drizzle')
        method_help = 'Mean combines aligned images at native resolution. Drizzle projects original pixels onto an output grid using the footprint and pixel width below.'
        help_tip(ttk.Label(settings, text='Method'), method_help).grid(row=2, column=0, sticky='w')
        method = help_tip(ttk.Combobox(settings, textvariable=self.method, values=['Mean', 'Drizzle'], state='readonly', width=17), method_help)
        method.grid(row=2, column=1, sticky='ew', pady=3)
        method.bind('<<ComboboxSelected>>', self.method_changed)
        self.pixfrac, self.scale = tk.StringVar(value='0.8'), tk.StringVar(value='0.5')
        self.drizzle_inputs = []
        for row, text, var, help_text in [
                (3, 'Footprint', self.pixfrac, 'Drizzle only. Width of each input pixel footprint relative to its original width. A value of 0.8 shrinks the footprint to 80%.'),
                (4, 'Output pixel width', self.scale, 'Drizzle only. 0.5 gives twice as many pixels per axis. Widths are relative to the prepared input.')]:
            label = help_tip(ttk.Label(settings, text=text), help_text)
            label.grid(row=row, column=0, sticky='w')
            if row == 4:
                self.output_scale_label = label
            field = help_tip(entry(settings, textvariable=var, width=10), help_text)
            field.grid(row=row, column=1, sticky='ew', pady=3)
            self.drizzle_inputs.append(field)
        self.alignment = tk.StringVar(value='Single star · translation')
        alignment_help = 'Single-star alignment corrects translation. Multiple-star alignment also estimates rotation; three or more reference stars are recommended.'
        help_tip(ttk.Label(settings, text='Alignment'), alignment_help).grid(row=5, column=0, columnspan=2, sticky='w', pady=(8, 0))
        alignment = help_tip(ttk.Combobox(settings, textvariable=self.alignment, state='readonly', width=29,
                                values=['Single star · translation', 'Multiple stars · rotation + shift']), alignment_help)
        alignment.grid(row=6, column=0, columnspan=2, sticky='ew', pady=3)
        alignment.bind('<<ComboboxSelected>>', self.alignment_changed)
        self.bad_pixels = tk.BooleanVar(value=True)
        self.clipping = tk.BooleanVar(value=False)
        help_tip(ttk.Checkbutton(settings, text='Mask persistent bad pixels', variable=self.bad_pixels),
                 'Detect and mask persistent isolated detector defects before measuring and aligning exposures.').grid(row=7, column=0, columnspan=2, sticky='w', pady=(6, 2))
        help_tip(ttk.Checkbutton(settings, text='Reject outliers when stacking', variable=self.clipping),
                 'Sigma clipping rejects outlier pixels when combining enough exposures. It can affect changing stellar cores. Set the threshold in Advanced settings.').grid(row=8, column=0, columnspan=2, sticky='w')
        ttk.Button(settings, text='Advanced settings…', command=self.edit_advanced).grid(row=9, column=0, columnspan=2, sticky='w', pady=(6, 0))
        self.storage = tk.StringVar(value='Compact')
        storage_help = ('Compact keeps rankings, transforms and calibration; keep the original FITS for new percentages. '
                        'Saved stacks open without originals. Cached keeps all aligned exposures for faster new groups but uses much more disk. '
                        'Exact sigma clipping can require many resampling passes in compact mode.')
        help_tip(ttk.Label(settings, text='Storage'), storage_help).grid(row=10, column=0, sticky='w', pady=(8, 0))
        help_tip(ttk.Combobox(settings, textvariable=self.storage, values=['Compact', 'Cached'], state='readonly', width=17),
                 storage_help).grid(row=10, column=1, sticky='ew', pady=(8, 0))

        self.calibration = tk.StringVar()
        self.calibration_status = tk.StringVar(value='Choose data to discover nearby calibration files automatically.')
        calibration_help = lambda: self.calibration_status.get()+'\nLeave the override blank to discover bias, dark and flat files automatically.'
        calibration = help_tip(ttk.LabelFrame(parent, text='Calibration', padding=12), calibration_help)
        calibration.pack(fill='x', pady=(0, 10))
        help_tip(entry(calibration, textvariable=self.calibration), calibration_help).pack(fill='x', ipady=4)
        help_tip(ttk.Button(calibration, text='Override folder…', command=self.choose_calibration),
                 'Select a folder containing labelled calibration files.').pack(anchor='w', pady=5)
        help_tip(ttk.Button(calibration, text='Use automatic discovery', command=self.reset_calibration),
                 calibration_help).pack(anchor='w')
        self.calibration.trace_add('write', lambda *_: self.update_calibration_status())
        experiment = ttk.LabelFrame(parent, text='Experimental measurements', padding=12)
        experiment.pack(fill='x', pady=(0, 10))
        self.optics_filter = tk.BooleanVar(value=False)
        help_tip(ttk.Checkbutton(experiment, text='PSF Fourier filter + 4× peak sampling', variable=self.optics_filter),
                 'Single-star alignment only. Needs an optical PSF from metadata; otherwise uses normal measurements. Science pixels remain unfiltered. Not validated on sky.').pack(anchor='w')
        self.bind_sidebar_wheel(scroller)

    def bind_sidebar_wheel(self, scroller):
        tag = f'PastraSidebarWheel{id(self)}'
        def scroll(event):
            bounds = scroller.bbox('all')
            if not bounds or bounds[3] <= scroller.winfo_height():
                return 'break'
            if getattr(event, 'num', None) in (4,5):
                units = -3 if event.num == 4 else 3
            else:
                delta = event.delta
                if not delta:
                    return 'break'
                divisor = 1 if sys.platform == 'darwin' else 120
                units = -int(np.sign(delta))*max(1,min(12,int(abs(delta)/divisor)))
            scroller.yview_scroll(units, 'units')
            return 'break'
        for sequence in ('<MouseWheel>', '<Button-4>', '<Button-5>'):
            self.root.bind_class(tag, sequence, scroll)
        def attach(widget):
            if tag not in widget.bindtags():
                widget.bindtags((tag, *widget.bindtags()))
            for child in widget.winfo_children():
                attach(child)
        attach(scroller)

    def toggle_observation_list(self):
        if self.stack_all.get():
            self.observation_list.grid_remove()
        else:
            self.observation_list.grid()

    def refresh_observation_list(self):
        previous = self.observation_choices
        self.observation_choices = {}
        self.observation_buttons = []
        for widget in self.observation_list.winfo_children():
            widget.destroy()
        for name, source in self.preview_jobs.items():
            choice = previous.get(name) or tk.BooleanVar(value=True)
            self.observation_choices[name] = choice
            paths = source if isinstance(source, list) else [source]
            first = Path(paths[0])
            label = first.name if len(paths) == 1 else f'{first.parent.name} ({len(paths)} exposures)'
            label = label if len(label) <= 35 else label[:32]+'…'
            button = help_tip(ttk.Checkbutton(self.observation_list, text=label, variable=choice),
                              name+'\n'+'\n'.join(str(path) for path in paths))
            button.pack(anchor='w', fill='x')
            button.configure(state='disabled' if self.busy or self.watching else 'normal')
            self.observation_buttons.append(button)
        if not self.observation_choices:
            ttk.Label(self.observation_list, text='No observations discovered yet.').pack(anchor='w')
        self.bind_sidebar_wheel(self.sidebar_scroller)

    def selected_observations(self):
        if self.stack_all.get():
            return None
        names = [name for name, choice in self.observation_choices.items() if choice.get()]
        if not names:
            raise ValueError('Select at least one observation to align and stack.')
        return names

    def _build_viewer(self, parent):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        parent.columnconfigure(0, weight=1)
        parent.rowconfigure(3, weight=1)
        top = ttk.Frame(parent)
        top.grid(row=0, column=0, sticky='ew', pady=(0, 8))
        row = ttk.Frame(top)
        row.pack(fill='x')
        self.selected = tk.StringVar()
        help_tip(ttk.Label(row, text='Groups (%)'), 'Percentage selections, separated by commas. For example: 5, 30, 100 or 10-20. Top 5% is the lucky image.').pack(side='left', padx=(10, 2))
        self.groups = tk.StringVar(value='5, 30, 100')
        entry(row, textvariable=self.groups, width=16).pack(side='left', padx=4, ipady=4)
        self.show_button = ttk.Button(row, text='Show', command=self.show_groups, state='disabled')
        self.show_button.pack(side='left')
        self.summary = tk.StringVar(value='Open a saved result to explore it without running stacking again.')
        preview_bar = ttk.Frame(parent)
        self.preview_bar = preview_bar
        preview_bar.grid(row=1, column=0, sticky='ew', pady=(0, 6))
        self.preview_selected = tk.StringVar()
        self.preview_buttons = []
        for col, text, command in [(0, 'Previous', lambda: self.move_preview(-1)),
                                   (1, 'Next', lambda: self.move_preview(1)),
                                   (2, 'Input preview', lambda: self.load_preview()),
                                   (3, 'Use as reference', self.use_reference)]:
            button = ttk.Button(preview_bar, text=text, command=command, state='disabled')
            button.grid(row=0, column=col, padx=2)
            self.preview_buttons.append(button)
        self.show_reference = tk.BooleanVar(value=True)
        help_tip(ttk.Checkbutton(preview_bar, text='Circle reference stars', variable=self.show_reference,
                        command=self.draw_anchors), 'Show numbered circles around the alignment reference stars.').grid(row=1, column=0, columnspan=2, sticky='w')
        self.pick_anchors = tk.BooleanVar(value=False)
        help_tip(ttk.Checkbutton(preview_bar, text='Select anchors by clicking', variable=self.pick_anchors,
                        command=self.select_mode), lambda: self.anchor_hint.get()+'\nClick stars to add or remove anchors; three or more are recommended for rotation.').grid(row=1, column=2, columnspan=3, sticky='w')
        ttk.Button(preview_bar, text='Clear anchors', command=self.clear_anchors).grid(row=1, column=5, padx=2)
        self.anchor_hint = tk.StringVar(value='Preview an exposure to choose reference stars; three or more are recommended for rotation.')
        for button in self.preview_buttons:
            help_tip(button, lambda: self.anchor_hint.get())
        self.figure = Figure(figsize=(10, 6), dpi=100, facecolor='#f8fafc')
        ax = self.figure.add_subplot()
        ax.set_axis_off()
        ax.text(.5, .5, 'No image loaded', ha='center', va='center',
                transform=ax.transAxes, color='#63758a', fontsize=17)
        self.tabs = ttk.Notebook(parent)
        self.tabs.grid(row=3, column=0, sticky='nsew')
        self.image_tab = ttk.Frame(self.tabs)
        self.tabs.add(self.image_tab, text='Images')
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.image_tab)
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        self.quality_figure = Figure(figsize=(9, 6), dpi=100, facecolor='#f8fafc', layout='constrained')
        self.comparison_figure = Figure(figsize=(9, 6), dpi=100, facecolor='#f8fafc')
        for label, figure, name in [('Quality', self.quality_figure, 'quality'),
                                     ('Before / after', self.comparison_figure, 'comparison')]:
            tab = ttk.Frame(self.tabs)
            self.tabs.add(tab, text=label)
            canvas = FigureCanvasTkAgg(figure, master=tab)
            NavigationToolbar2Tk(canvas, tab).pack(side='bottom', fill='x')
            canvas.get_tk_widget().pack(fill='both', expand=True)
            setattr(self, name+'_canvas', canvas)
            ax = figure.add_subplot()
            ax.axis('off')
            ax.text(.5, .5, 'No result loaded', ha='center', transform=ax.transAxes)
        self.canvas.mpl_connect('button_press_event', self.select_anchor)
        toolbar_frame = ttk.Frame(parent)
        self.image_toolbar_frame = toolbar_frame
        toolbar_frame.grid(row=4, column=0, sticky='ew')
        # Keep Matplotlib navigation behaviour, with readable labelled controls.
        self.toolbar = NavigationToolbar2Tk(self.canvas, toolbar_frame, pack_toolbar=False)
        self.navigation_buttons = {}
        for name, command in [('Home', self.toolbar.home), ('Back', self.toolbar.back),
                              ('Forward', self.toolbar.forward),
                              ('Pan', lambda: self.navigate('pan')),
                              ('Zoom', lambda: self.navigate('zoom')),
                              ('Save figure', self.toolbar.save_figure)]:
            button = ttk.Button(toolbar_frame, text=name, command=command, width=10 if name == 'Save figure' else 7)
            button.pack(side='left', padx=(0,4))
            self.navigation_buttons[name] = button
        self.navigation_hint = tk.StringVar(value='Pan: left-drag · Zoom: draw a box')
        for name, button in self.navigation_buttons.items():
            help_tip(button, {'Pan': 'Drag with the left mouse button to pan.', 'Zoom': 'Drag a rectangle to zoom.',
                             'Home': 'Reset the image view.', 'Back': 'Previous view.', 'Forward': 'Next view.',
                             'Save figure': 'Export the displayed figure.'}[name])
        controls = help_tip(ttk.LabelFrame(parent, text='Display', padding=10), 'Display settings change the visualization only; saved pixel values stay unchanged.')
        self.display_controls = controls
        controls.grid(row=5, column=0, sticky='ew', pady=(6, 0))
        self.stretch = tk.StringVar(value='Asinh')
        self.palette = tk.StringVar(value='gray')
        self.black, self.white = tk.StringVar(value='5'), tk.StringVar(value='99.9')
        help_tip(ttk.Label(controls, text='Scale'), 'Choose a linear, logarithmic, asinh or square-root display stretch.').grid(row=0, column=0, sticky='w')
        for col, variable, values in [(1, self.stretch, ['Linear', 'Log', 'Asinh', 'Sqrt']),
                                      (2, self.palette, ['gray', 'magma', 'viridis'])]:
            field = ttk.Combobox(controls, textvariable=variable, values=values, state='readonly', width=10)
            field.grid(row=0, column=col, padx=5)
            field.bind('<<ComboboxSelected>>', self.update_display)
        help_tip(ttk.Label(controls, text='Black / white percentiles'), 'Set the pixel-value percentiles mapped to black and white. This changes visualization only.').grid(row=0, column=3, padx=(10, 4))
        for col, variable in [(4, self.black), (5, self.white)]:
            field = entry(controls, textvariable=variable, width=7)
            field.grid(row=0, column=col, padx=2)
            field.bind('<Return>', self.apply_levels)
        ttk.Button(controls, text='Apply', command=self.apply_levels).grid(row=0, column=6, padx=4)
        self.brightness, self.contrast = tk.DoubleVar(value=0), tk.DoubleVar(value=1)
        help_tip(ttk.Label(controls, text='Brightness'), 'Shift the display brightness without changing saved pixels.').grid(row=1, column=0, sticky='w', pady=7)
        ttk.Scale(controls, variable=self.brightness, from_=-1, to=1, command=self.update_display).grid(row=1, column=1, columnspan=2, sticky='ew', padx=5)
        help_tip(ttk.Label(controls, text='Contrast'), 'Expand or narrow the displayed intensity range.').grid(row=1, column=3, sticky='e')
        ttk.Scale(controls, variable=self.contrast, from_=.25, to=4, command=self.update_display).grid(row=1, column=4, columnspan=2, sticky='ew', padx=5)
        ttk.Button(controls, text='Reset display', command=self.reset_display).grid(row=1, column=6, padx=4)
        self.black_slider, self.white_slider = tk.DoubleVar(value=5), tk.DoubleVar(value=99.9)
        help_tip(ttk.Label(controls, text='Black %'), 'Pixels below this percentile are displayed as black.').grid(row=2, column=0, sticky='w', pady=4)
        ttk.Scale(controls, variable=self.black_slider, from_=0, to=99.99,
                  command=lambda value: self.slide_percentile('black', value)).grid(row=2, column=1, columnspan=2, sticky='ew', padx=5)
        help_tip(ttk.Label(controls, text='White %'), 'Pixels above this percentile are displayed as white.').grid(row=2, column=3, sticky='e')
        ttk.Scale(controls, variable=self.white_slider, from_=.01, to=100,
                  command=lambda value: self.slide_percentile('white', value)).grid(row=2, column=4, columnspan=3, sticky='ew', padx=5)
        self.comparison_help = 'Compare the unaligned mean with the aligned stack of the same accepted exposures. Widths are descriptive Gaussian fits, not atmospheric seeing.'
        help_tip(self.tabs, self.tab_help)
        self.tabs.bind('<<NotebookTabChanged>>', self.change_view_tab)

    def tab_help(self):
        x = self.tabs.winfo_pointerx()-self.tabs.winfo_rootx()
        y = self.tabs.winfo_pointery()-self.tabs.winfo_rooty()
        try:
            index = self.tabs.index(f'@{x},{y}')
        except tk.TclError:
            return ''
        return [self.summary.get(),
                'Quality, cutoffs and reference positions. Scatter panels show at most 5,000 samples; histograms use all exposures. Tied scores are ordered by original exposure index.',
                self.comparison_help][index]

    def change_view_tab(self, _=None):
        images = self.tabs.select() == str(self.image_tab)
        for widget in (self.preview_bar, self.image_toolbar_frame, self.display_controls):
            widget.grid() if images else widget.grid_remove()

    def navigate(self, mode):
        getattr(self.toolbar, mode)()
        if self.toolbar.mode:
            self.pick_anchors.set(False)
        self.refresh_navigation()

    def select_mode(self):
        if self.pick_anchors.get():
            if str(self.toolbar.mode) == 'pan/zoom':
                self.toolbar.pan()
            elif str(self.toolbar.mode) == 'zoom rect':
                self.toolbar.zoom()
        self.refresh_navigation()

    def refresh_navigation(self):
        mode = str(self.toolbar.mode)
        self.navigation_buttons['Pan'].configure(style='Active.TButton' if mode == 'pan/zoom' else 'TButton')
        self.navigation_buttons['Zoom'].configure(style='Active.TButton' if mode == 'zoom rect' else 'TButton')
        self.navigation_hint.set('Select stars: click to add/remove' if self.pick_anchors.get() else
                                 'Pan active · drag with left button' if mode == 'pan/zoom' else
                                 'Zoom active · drag a rectangle' if mode == 'zoom rect' else
                                 'Pan: left-drag · Zoom: draw a box')

    def slide_percentile(self, which, value):
        low, high = self.black_slider.get(), self.white_slider.get()
        if which == 'black':
            low = max(0, min(float(value), high-min(.01, high/2)))
        else:
            high = min(100, max(float(value), low+min(.01, (100-low)/2)))
        self.black_slider.set(low)
        self.white_slider.set(high)
        self.black.set(f'{low:.12g}')
        self.white.set(f'{high:.12g}')
        if self.levels_timer is None:
            self.levels_timer = self.root.after(80, self.apply_levels)

    def _build_status(self, parent):
        footer = ttk.Frame(parent, padding=(16, 0, 16, 12))
        footer.grid(row=2, column=0, sticky='ew')
        self.status = tk.StringVar(value='Ready')
        ttk.Label(footer, textvariable=self.status).pack(anchor='w')
        self.step_status = tk.StringVar(value='No processing job running')
        ttk.Label(footer, textvariable=self.step_status, style='Small.TLabel').pack(anchor='w')
        self.current_path = tk.StringVar(value='No input selected')
        ttk.Entry(footer, textvariable=self.current_path, state='readonly').pack(fill='x', pady=2)
        self.progress = ttk.Progressbar(footer, maximum=100)
        self.progress.pack(fill='x', pady=5)
        self.log = tk.Text(footer, height=4, font=('Menlo', 10), background='#172536',
                           foreground='#d2deec', relief='flat', state='disabled')
        self.log.pack(fill='x')

    def append_log(self, text):
        self.log.configure(state='normal')
        self.log.insert('end', text.rstrip() + '\n')
        if int(self.log.index('end-1c').split('.')[0]) > 500:
            self.log.delete('1.0', '100.0')
        self.log.see('end')
        self.log.configure(state='disabled')

    def set_source(self, source):
        if self.busy or self.watching:
            return
        self.source = source
        self.history.source(source)
        self.calibration_info = None
        self.calibration.set('')
        self.calibration_status.set('Looking for calibration files in this observation…')
        self.preview_jobs = {}
        self.observation_choices = {}
        self.refresh_observation_list()
        self.preview_info = None
        self.selections = {}
        self.advanced['reference_index'] = None
        self.advanced['reference_xy'] = None
        if isinstance(source, list):
            first = Path(source[0])
            label = f'{len(source)} FITS exposures\n{first.parent}'
            parent = first.parent
        else:
            first = Path(source)
            label = str(first)
            parent = first if first.is_dir() else first.parent
        for figure, canvas in ((self.quality_figure, self.quality_canvas),
                               (self.comparison_figure, self.comparison_canvas)):
            figure.clear()
            ax = figure.add_subplot()
            ax.axis('off')
            ax.text(.5, .5, 'No result loaded',
                    ha='center', va='center', transform=ax.transAxes, fontsize=9, wrap=True)
            canvas.draw_idle()
        self.current_path.set('Selected input: '+label.replace('\n', ' · '))
        self.browser.navigate(parent)
        self.browser.set_default_output(parent / 'PastraStack_results')
        self.theme_plots()
        self.load_preview(0)

    def load_preview(self, index=None):
        if self.busy or self.source is None:
            return
        if index is None:
            index = self.preview_info['index'] if self.preview_info else 0
        job = {'action': 'preview', 'source': self.source, 'index': index,
               'preview_jobs': self.preview_jobs, 'output': self.output.get(),
               'calibration_info': self.calibration_info,
               'preview_path': str(Path(self.preview_temp.name)/'exposure.npy'),
               'processing': {key: self.advanced[key] for key in ('bayer', 'crop', 'saturation')}}
        if self.preview_jobs:
            job['preview_selected'] = self.preview_selected.get()
        self.start_job(job)

    def move_preview(self, delta):
        if self.preview_info:
            self.load_preview(max(0, min(self.preview_info['count']-1, self.preview_info['index']+delta)))

    def use_reference(self):
        if self.busy or self.view_mode != 'preview' or not self.preview_info:
            return
        key = self.preview_info['preview_selected']
        index = self.preview_info['index']
        old = self.selections.get(key, {})
        anchors = old.get('anchors', []) if old.get('reference_index') == index else []
        self.selections[key] = {'reference_index': index, 'anchors': anchors}
        self.draw_anchors()

    def clear_anchors(self):
        if self.busy or not self.preview_info:
            return
        self.selections.pop(self.preview_info['preview_selected'], None)
        self.advanced['reference_index'] = None
        self.advanced['reference_xy'] = None
        self.draw_anchors()

    def alignment_changed(self, _=None):
        if self.preview_info:
            points = self.selections.get(self.preview_info['preview_selected'], {}).get('anchors', [])
            if points:
                self.alignment.set('Multiple stars · rotation + shift' if len(points) >= 2 else 'Single star · translation')
                self.anchor_hint.set('Manual anchors set the alignment: 1 = translation, 2+ = rotation + shift. Clear anchors to choose automatic mode.')

    def select_anchor(self, event):
        if (self.busy or self.view_mode != 'preview' or not self.pick_anchors.get()
                or not self.preview_info or event.inaxes not in self.figure.axes
                or event.button != 1 or self.toolbar.mode):
            return
        stars = np.asarray(self.preview_info['stars'])
        if not len(stars):
            self.anchor_hint.set('No usable star detected in this exposure. Try another image.')
            return
        distances = np.linalg.norm(stars - [event.xdata, event.ydata], axis=1)
        if distances.min() > self.advanced['search_radius']:
            self.anchor_hint.set('Click closer to a detected star; no star found within the search radius.')
            return
        point = stars[distances.argmin()].tolist()
        self.use_reference()
        selected = self.selections[self.preview_info['preview_selected']]['anchors']
        if point in selected:
            selected.remove(point)
        else:
            selected.append(point)
        self.alignment.set('Multiple stars · rotation + shift' if len(selected) >= 2 else 'Single star · translation')
        self.draw_anchors()

    def draw_anchors(self):
        from matplotlib.patches import Circle
        for artist in self.overlay_artists:
            artist.remove()
        self.overlay_artists = []
        points = self.result_anchors
        if self.view_mode == 'preview' and self.preview_info:
            info = self.preview_info
            choice = self.selections.get(info['preview_selected'])
            points = []
            if choice:
                same_frame = choice['reference_index'] == info['index']
                points = choice.get('anchors', []) if same_frame else []
                count = len(choice.get('anchors', []))
                model = 'rotation + shift' if count >= 2 else 'translation' if count else 'automatic star selection'
                self.anchor_hint.set(f"Reference: exposure {choice['reference_index']+1}; {count} anchor(s) · {model}. "
                                     + ('Click to add/remove; 3+ recommended for rotation.' if same_frame else 'Circles appear on the reference exposure only.'))
            else:
                self.anchor_hint.set('Automatic reference selection. Enable “Select anchors” and click a star to choose manually.')
        for ax in self.figure.axes:
            for index, point in enumerate(points):
                circle = Circle(point, radius=self.advanced['search_radius'], fill=False, edgecolor='#48e5a4', linewidth=1.3,
                                visible=self.show_reference.get())
                ax.add_patch(circle)
                label = ax.text(point[0]+self.advanced['search_radius'], point[1], str(index+1), color='#48e5a4', fontsize=9,
                                visible=self.show_reference.get())
                self.overlay_artists.extend([circle, label])
        self.theme_plots()
        self.canvas.draw_idle()

    def render_preview(self, info):
        self.tabs.select(self.image_tab)
        self.current_path.set('Preview: '+info.get('source_path', ''))
        self.browser.highlight(info.get('source_path', ''))
        self.preview_info = info
        self.calibration_info = info.get('calibration_info')
        self.update_calibration_status()
        self.preview_jobs = info['preview_jobs']
        self.refresh_observation_list()
        self.preview_selected.set(info['preview_selected'])
        choice = self.selections.get(info['preview_selected'], {})
        if choice.get('anchors'):
            self.alignment.set('Multiple stars · rotation + shift' if len(choice['anchors']) >= 2 else 'Single star · translation')
        self.view_mode = 'preview'
        self.figure.clear()
        self.overlay_artists = []
        ax = self.figure.add_subplot()
        data = np.load(info['path'])
        self.arrays = [np.ma.masked_invalid(data)]
        self.artists = [ax.imshow(self.arrays[0], origin='lower', interpolation='nearest')]
        ax.set_title(f"Exposure {info['index']+1} / {info['count']} · {info['preview_selected']}", fontsize=10)
        ax.set_xlabel('Prepared x (pixels)')
        ax.set_ylabel('Prepared y (pixels)')
        self.figure.subplots_adjust(left=.09, right=.98, bottom=.14, top=.90)
        self.summary.set('Input preview · Bayer/crop applied · calibration and persistent-defect masking run during stacking.')
        self.toolbar.update()
        self.reset_display()
        self.draw_anchors()
        self.status.set('Preview ready')

    def choose_calibration(self):
        if self.busy:
            return
        path = filedialog.askdirectory(parent=self.root, title='Choose a folder with labelled calibration files', initialdir=self.history.start('calibration'))
        if path:
            self.history.remember('calibration', Path(path).parent)
            self.calibration.set(path)
            self.update_calibration_status()

    def update_calibration_status(self):
        manual = self.calibration.get().strip()
        if manual:
            self.calibration_status.set('Using the manual calibration folder below.')
        elif self.calibration_info:
            self.calibration_status.set(self.calibration_info['message'])
        else:
            self.calibration_status.set('Choose data to discover nearby calibration files automatically.')

    def reset_calibration(self):
        if self.busy:
            return
        self.calibration.set('')
        self.calibration_info = None
        self.update_calibration_status()
        self.load_preview()

    def method_changed(self, _=None):
        for field in self.drizzle_inputs:
            field.configure(state='normal' if self.method.get() == 'Drizzle' else 'disabled')

    def edit_advanced(self):
        if self.busy:
            return
        window = tk.Toplevel(self.root)
        window.title('Advanced processing settings')
        window.transient(self.root)
        window.grab_set()
        form = ttk.Frame(window, padding=20)
        form.pack(fill='both', expand=True)
        fields = {}
        rows = [('bayer', 'Bayer handling', 'auto = green superpixels when BAYERPAT is present; none = preserve raw'),
                ('crop', 'Crop x0, y0, x1, y1', 'Optional fixed region in the prepared image; blank keeps the full field'),
                ('saturation', 'Saturation (raw counts)', 'Optional raw-count threshold; blank uses available header/settings'),
                ('reference_index', 'Reference exposure', 'Zero-based exposure index; blank chooses automatically'),
                ('reference_xy', 'Reference star x, y', 'Prepared-image coordinates; blank chooses a star'),
                ('aperture_radius', 'Quality aperture radius', 'Radius in prepared pixels; the aperture must contain valid data'),
                ('search_radius', 'Core search radius', 'Local star search radius in prepared pixels'),
                ('clip_sigma', 'Clipping threshold (sigma)', 'Used only when “Reject outliers” is enabled')]
        for row, (key, label, help_text) in enumerate(rows):
            value = self.advanced[key]
            fields[key] = tk.StringVar(value='' if value is None else ', '.join(map(str, value)) if isinstance(value, tuple) else str(value))
            help_tip(ttk.Label(form, text=label), help_text).grid(row=row*2, column=0, sticky='w', padx=(0, 12))
            if key == 'bayer':
                field = ttk.Combobox(form, textvariable=fields[key], values=['auto', 'green', 'none'], state='readonly')
            else:
                field = entry(form, textvariable=fields[key], width=26)
            field.grid(row=row*2, column=1, sticky='ew')
            help_tip(field, help_text)

        def save():
            from . import CoreConfig, ProcessingConfig
            try:
                settings = {}
                for key, variable in fields.items():
                    value = variable.get().strip()
                    if key == 'bayer':
                        settings[key] = value
                    elif key in ('crop', 'reference_xy'):
                        settings[key] = tuple((int if key == 'crop' else float)(part.strip()) for part in value.split(',')) if value else None
                    elif key == 'reference_index':
                        settings[key] = int(value) if value else None
                        if settings[key] is not None and settings[key] < 0:
                            raise ValueError('Reference index must be nonnegative.')
                    else:
                        settings[key] = float(value) if value else None
                ProcessingConfig(bayer=settings['bayer'], crop=settings['crop'], saturation=settings['saturation'], clip_sigma=settings['clip_sigma'])
                CoreConfig(reference_xy=settings['reference_xy'], aperture_radius=settings['aperture_radius'], search_radius=settings['search_radius'])
                if settings['clip_sigma'] is None:
                    raise ValueError('Enter a clipping threshold; use the checkbox to disable clipping.')
                changed = settings != self.advanced
                self.advanced = settings
            except (ValueError, TypeError) as exc:
                messagebox.showerror('Check advanced settings', str(exc), parent=window)
                return
            window.destroy()
            if changed:
                self.selections = {}
                self.load_preview(0)

        ttk.Button(form, text='Save settings', command=save, style='Primary.TButton').grid(row=len(rows)*2, column=1, sticky='e')
        self.theme.apply_widgets(window)

    def start_stack(self):
        if self.busy or self.watching:
            return
        try:
            self.start_job(self.stack_job())
        except (ValueError, OSError) as exc:
            messagebox.showerror('Cannot start stacking', str(exc), parent=self.root)

    def stack_job(self):
        from .resampling import resolve_method
        if not self.source:
            raise ValueError('Choose input data first.')
        observations = self.selected_observations()
        parse_groups(self.groups.get())
        self.browser.validate_output()
        output = Path(self.output.get()).expanduser()
        if not self.output.get().strip():
            raise ValueError('Choose an output folder.')
        automatic_output = self.browser.save_here.get()
        if output.exists() and (not output.is_dir() or (not automatic_output and any(output.iterdir()))):
            raise ValueError('The output folder is not empty. Choose a new folder, or open it as a saved result.')
        method = ('drizzle', float(self.pixfrac.get()), float(self.scale.get())) if self.method.get() == 'Drizzle' else 'mean'
        resolve_method(method)
        calibration = self.calibration.get().strip() or None
        if calibration is None and self.calibration_info:
            if self.calibration_info.get('error'):
                raise ValueError(self.calibration_info['error'])
            calibration = self.calibration_info.get('folder')
        if calibration and not Path(calibration).is_dir():
            raise ValueError('Calibration folder does not exist.')
        advanced = self.advanced
        if self.optics_filter.get() and self.alignment.get().startswith('Multiple'):
            raise ValueError('Experimental PSF filtering supports single-star alignment only.')
        options = {'output_dir': str(output), 'method': method, 'calibration': calibration,
                   'storage': self.storage.get().lower(),
                   'alignment': 'rigid' if self.alignment.get().startswith('Multiple') else 'core',
                   'reference_index': advanced['reference_index'], 'batch_size': 4,
                   'core': {'optics_filter': self.optics_filter.get(),
                            **{key: advanced[key] for key in ('reference_xy', 'aperture_radius', 'search_radius')}},
                   'processing': {'bad_pixels': self.bad_pixels.get(),
                                  'clip_sigma': advanced['clip_sigma'] if self.clipping.get() else None,
                                  **{key: advanced[key] for key in ('bayer', 'crop', 'saturation')}}}
        return {'action': 'stack', 'source': self.source, 'options': options,
                        'automatic_output': automatic_output,
                        'automatic_calibration': not bool(self.calibration.get().strip()),
                        'selected_observations': observations,
                        'selections': self.selections, 'groups': self.groups.get()}

    def toggle_watch(self):
        if self.watching:
            self.stop_watch()
            return
        if self.busy:
            return
        try:
            if not isinstance(self.source, str) or not Path(self.source).is_dir():
                raise ValueError('Use the file browser to select an observing folder first.')
            self.watch_job = self.stack_job()
        except (ValueError, OSError) as exc:
            messagebox.showerror('Cannot watch folder', str(exc), parent=self.root)
            return
        self.watching = True
        self.watch_generation += 1
        generation = self.watch_generation
        self.watch_queue = []
        self.watch_stop = threading.Event()
        stop = self.watch_stop
        source, output = self.source, self.output.get()
        self.watch_output = Path(output)
        self.watch_button.configure(text='Stop watching')
        self.watch_status.set('Recording existing files; only new cubes will be queued…')
        self.set_busy(False)
        self.append_log(f'Watching {source}. Settings are captured now; each new cube uses an automatic reference. '
                        'Write to a temporary filename and rename when complete if possible.')
        def watch():
            from .watch import CubeWatcher
            try:
                watcher = CubeWatcher(source, output)
                self.events.put(('watch', (generation, [], [], 0, None)))
                while not stop.wait(5):
                    ready, messages, pending = watcher.poll()
                    self.events.put(('watch', (generation, ready, messages, pending, None)))
            except Exception as exc:
                self.events.put(('watch', (generation, [], [], 0, f'Folder watching stopped: {exc}')))
        threading.Thread(target=watch, daemon=True).start()

    def stop_watch(self):
        self.watching = False
        self.watch_generation += 1
        self.watch_stop.set()
        self.watch_queue.clear()
        self.watch_button.configure(text='Watch selected folder')
        self.watch_status.set('Watching stopped. Pending jobs cleared; current job can finish.')
        self.set_busy(self.busy)

    def start_next_watched(self):
        import copy
        import hashlib
        source = self.watch_queue.pop(0)
        job = copy.deepcopy(self.watch_job)
        job.update(source=source, selections={}, selected_observations=None,
                   watched=True, discover_calibration=True)
        options = job['options']
        options['reference_index'] = None
        options['core']['reference_xy'] = None
        if job['automatic_calibration']:
            options['calibration'] = None
        suffix = hashlib.sha256(source.encode()).hexdigest()[:8]
        options['output_dir'] = str(self.watch_output if job.get('automatic_output') else
                                   self.watch_output/(Path(source).stem+'_'+suffix))
        self.watch_status.set(f'Processing {Path(source).name} · {len(self.watch_queue)} queued')
        self.start_job(job)

    def show_groups(self):
        name = self.selected.get()
        if not self.busy and name in self.jobs:
            self.start_job({'action': 'open', 'path': self.jobs[name], 'groups': self.groups.get(),
                            'keep_batch': True})

    def set_busy(self, busy):
        self.busy = busy
        for button in (self.start_button, self.open_button):
            button.configure(state='disabled' if busy or self.watching else 'normal')
        self.cancel_button.configure(state='normal' if busy else 'disabled')
        self.browser.set_busy(busy or self.watching)
        for button in [self.stack_all_button, *self.observation_buttons]:
            button.configure(state='disabled' if busy or self.watching else 'normal')
        self.show_button.configure(state='normal' if self.jobs and not busy else 'disabled')
        for button in self.preview_buttons:
            button.configure(state='normal' if self.source is not None and not busy else 'disabled')

    def start_job(self, job):
        if self.busy:
            return
        try:
            if job['action'] != 'preview':
                parse_groups(job['groups'])
            self.process = subprocess.Popen(worker_command(),
                                            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                            stderr=subprocess.STDOUT, text=True, encoding='utf-8', bufsize=1,
                                            env={**os.environ, 'PYTHONIOENCODING': 'utf-8'},
                                            creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0)
        except (ValueError, OSError) as exc:
            messagebox.showerror('Unable to start', str(exc), parent=self.root)
            return
        self.cancelled = False
        self.job_is_watched = job.get('watched', False)
        self.job_action = job['action']
        self.job_failed = False
        self.keep_batch = job.get('keep_batch', False)
        self.set_busy(True)
        self.progress.configure(mode='indeterminate')
        self.progress.start(12)
        self.step_status.set('Discovering input…' if job['action'] == 'preview' else 'Preparing step list…')
        self.status.set({'stack': 'Processing…', 'open': 'Opening saved images…', 'preview': 'Loading exposure preview…'}[job['action']])
        self.append_log(self.status.get())
        path = job.get('source', job.get('path', ''))
        self.current_path.set(('Searching / reading: ' if job['action'] != 'open' else 'Saved result: ')+str(path))
        process = self.process

        def collect():
            try:
                process.stdin.write(json.dumps(job))
                process.stdin.close()
                for line in process.stdout:
                    self.events.put(('line', line))
            except Exception as exc:
                self.events.put(('line', ERROR_PREFIX + str(exc)))
            finally:
                self.events.put(('finished', process.wait()))

        threading.Thread(target=collect, daemon=True).start()

    def poll(self):
        try:
            while True:
                kind, value = self.events.get_nowait()
                if kind == 'browser':
                    self.browser.display(value)
                elif kind == 'output_browser':
                    self.browser.output_selector.display(value)
                elif kind == 'watch':
                    generation, ready, messages, pending, error = value
                    if generation != self.watch_generation or not self.watching:
                        continue
                    if error:
                        self.append_log(error)
                        self.stop_watch()
                        continue
                    self.watch_queue.extend(ready)
                    for message in messages:
                        self.append_log(message)
                    self.watch_status.set(f'{len(self.watch_queue)} queued · {pending} waiting for completion')
                elif kind == 'finished':
                    self.progress.stop()
                    self.progress.configure(mode='determinate')
                    if not (self.cancelled or value or self.job_failed):
                        self.progress['value'] = 100
                    self.set_busy(False)
                    if self.cancelled:
                        self.status.set('Cancelled. Completed results are kept; partial output may need a new destination.')
                        self.step_status.set('Cancelled · incomplete')
                    elif value:
                        self.status.set('Processing failed. See the log for details.')
                        self.step_status.set('Failed · incomplete')
                    elif self.job_action == 'preview':
                        self.step_status.set('Preview loaded · no stacking performed')
                    self.process = None
                    if self.current_path.get().startswith('Reading: '):
                        self.current_path.set(self.current_path.get().replace('Reading: ', 'Last input: ', 1))
                    self.browser.navigate(self.browser.directory, remember=False)
                elif value.startswith(SOURCE_PREFIX):
                    path = json.loads(value[len(SOURCE_PREFIX):])['path']
                    self.current_path.set('Reading: '+path)
                    self.browser.highlight(path)
                elif value.startswith(PROGRESS_PREFIX):
                    info = json.loads(value[len(PROGRESS_PREFIX):])
                    self.progress.stop()
                    self.progress.configure(mode='determinate')
                    self.progress['value'] = info['percent']
                    self.step_status.set(f"{info['completed']}/{info['total']} steps completed · {info['label']}")
                elif value.startswith(RESULT_PREFIX):
                    result = json.loads(value[len(RESULT_PREFIX):])
                    try:
                        if result.get('kind') == 'preview':
                            self.render_preview(result)
                        elif result.get('kind') == 'empty_preview':
                            self.calibration_info = result['calibration_info']
                            self.update_calibration_status()
                            self.figure.clear()
                            self.arrays, self.artists, self.overlay_artists = [], [], []
                            ax = self.figure.add_subplot()
                            ax.axis('off')
                            ax.text(.5, .5, 'No science exposures found',
                                    ha='center', va='center', transform=ax.transAxes)
                            self.tabs.select(self.image_tab)
                            self.canvas.draw_idle()
                            self.summary.set('Empty observing folder · ready to watch for new cubes')
                            self.status.set('Folder selected · no science exposures found yet')
                        else:
                            if not self.keep_batch:
                                self.jobs = result['jobs']
                            self.history.remember('result', Path(result['jobs'][result['selected']]).parent)
                            self.selected.set(result['selected'])
                            self.render(result)
                            if self.job_action == 'stack':
                                self.browser.navigate(self.browser.directory, remember=False)
                        self.theme_plots()
                    except Exception as exc:
                        self.job_failed = True
                        self.status.set('Unable to display images. See the log.')
                        self.append_log(f'Unable to display images: {exc}')
                        messagebox.showerror('Display error', str(exc), parent=self.root)
                elif value.startswith(ERROR_PREFIX):
                    self.append_log(value[len(ERROR_PREFIX):])
                    if not self.cancelled and not self.job_is_watched:
                        messagebox.showerror('Processing error', value[len(ERROR_PREFIX):].strip(), parent=self.root)
                else:
                    self.append_log(value)
        except queue.Empty:
            pass
        if self.watching and self.watch_queue and not self.busy:
            self.start_next_watched()
        self.root.after(100, self.poll)

    def render(self, result):
        from astropy.io import fits
        self.tabs.select(self.image_tab)
        self.render_diagnostics(result)
        self.view_mode = 'result'
        self.result_anchors = result.get('anchors', [])
        self.figure.clear()
        self.overlay_artists = []
        self.arrays, self.artists = [], []
        images = result['images']
        cols = min(3, len(images))
        rows = (len(images) + cols - 1) // cols
        first = None
        for i, info in enumerate(images):
            data, header = fits.getdata(info['path'], header=True, memmap=False)
            ax = self.figure.add_subplot(rows, cols, i+1, sharex=first, sharey=first)
            first = ax if first is None else first
            scale = header.get('OUTSCALE', 1.)
            x, y = header.get('ORIGINX', 0.), header.get('ORIGINY', 0.)
            extent = (x-scale/2, x+(data.shape[1]-.5)*scale, y-scale/2, y+(data.shape[0]-.5)*scale)
            self.arrays.append(np.ma.masked_invalid(data))
            self.artists.append(ax.imshow(self.arrays[-1], origin='lower', extent=extent, interpolation='nearest'))
            ax.set_title(f"{info['title']}\n{info['frames']} exposures", fontsize=10)
            ax.set_xlabel('Reference x (pixels)', fontsize=9)
            if i % cols == 0:
                ax.set_ylabel('Reference y (pixels)', fontsize=9)
            ax.tick_params(labelsize=8)
        self.figure.subplots_adjust(left=.065, right=.99, bottom=.10, top=.89, wspace=.25, hspace=.45)
        self.summary.set(f"{result['accepted']} / {result['total']} exposures accepted  ·  {result['method']}  ·  "
                         f"Ranking: {result['quality']}  ·  {result['bad_pixels']} bad pixels masked")
        self.toolbar.update()
        self.reset_display()
        self.anchor_hint.set(f"Reference exposure {result.get('reference_index', 0)+1} · circles mark alignment reference stars."
                             if self.result_anchors else 'This older result did not save reference-star coordinates; no circles can be shown.')
        self.draw_anchors()
        self.status.set('Ready')
        self.astrometry.add_result(result)
        self.workspaces.tab(self.astrometry_workspace, state='normal')
        self.binary.add_result(result)
        self.workspaces.tab(self.binary_workspace, state='normal')

    def render_diagnostics(self, result):
        from .diagnostics import draw_quality
        from astropy.io import fits
        from astropy.visualization import ImageNormalize, AsinhStretch
        draw_quality(self.quality_figure, result['diagnostics'])
        self.quality_canvas.draw_idle()
        info = result['comparison']
        self.comparison_figure.clear()
        images = info['images']
        if images:
            arrays = [fits.getdata(image['path'], memmap=False)/image['scale']**2 for image in images]
            finite = arrays[-1][np.isfinite(arrays[-1])]
            lo, hi = np.percentile(finite, [5, 99.9])
            norm = ImageNormalize(vmin=lo, vmax=max(hi, lo+1e-10), stretch=AsinhStretch())
            for i, (image, data) in enumerate(zip(images, arrays)):
                ax = self.comparison_figure.add_subplot(1, len(images), i+1)
                header = fits.getheader(image['path'])
                scale = image['scale']
                x, y = header.get('ORIGINX', 0.), header.get('ORIGINY', 0.)
                extent = (x-scale/2, x+(data.shape[1]-.5)*scale, y-scale/2, y+(data.shape[0]-.5)*scale)
                ax.imshow(data, origin='lower', extent=extent, norm=norm, cmap='gray')
                width = image['width']
                label = (f"FWHM: {width['minor']:.2f} × {width['major']:.2f} px\ne = {width['ellipticity']:.3f}"
                         if 'minor' in width else 'Width unavailable: unsuitable Gaussian fit')
                ax.set_title(image['title']+'\n'+label, fontsize=9)
                ax.set_xlabel('Prepared-input pixels')
                ax.tick_params(labelsize=8)
            self.comparison_figure.subplots_adjust(left=.08, right=.98, bottom=.14, top=.86, wspace=.25)
        self.comparison_help = info['note']
        if not images:
            ax = self.comparison_figure.add_subplot()
            ax.axis('off')
            ax.text(.5, .5, 'No comparison saved', ha='center', va='center', transform=ax.transAxes)
        self.comparison_canvas.draw_idle()

    def apply_levels(self, _=None):
        if self.levels_timer is not None:
            self.root.after_cancel(self.levels_timer)
            self.levels_timer = None
        if not self.arrays:
            return
        try:
            low, high = float(self.black.get()), float(self.white.get())
            if not 0 <= low < high <= 100:
                raise ValueError('Percentiles must satisfy 0 ≤ black < white ≤ 100.')
            self.black_slider.set(low)
            self.white_slider.set(high)
            finite = self.arrays[-1].compressed()
            if not finite.size:
                raise ValueError('The displayed stack contains no finite pixels.')
            self.levels = np.percentile(finite, [low, high])
            self.update_display()
        except ValueError as exc:
            messagebox.showerror('Check display levels', str(exc), parent=self.root)

    def update_display(self, _=None):
        if not self.artists or not hasattr(self, 'levels'):
            return
        from astropy.visualization import ImageNormalize, LinearStretch, LogStretch, AsinhStretch, SqrtStretch
        low, high = self.levels
        width = max(high-low, max(abs(low), 1)*1e-8)
        centre = (low+high)/2 - self.brightness.get()*width
        half = width/(2*self.contrast.get())
        stretches = {'Linear': LinearStretch, 'Log': LogStretch, 'Asinh': AsinhStretch, 'Sqrt': SqrtStretch}
        norm = ImageNormalize(vmin=centre-half, vmax=centre+half,
                              stretch=stretches[self.stretch.get()](), clip=True)
        for artist in self.artists:
            artist.set_norm(norm)
            artist.set_cmap(self.palette.get())
        if hasattr(self, 'theme'):
            self.theme.figure(self.figure)
        self.canvas.draw_idle()

    def reset_display(self):
        self.black.set('5')
        self.white.set('99.9')
        self.black_slider.set(5)
        self.white_slider.set(99.9)
        self.brightness.set(0)
        self.contrast.set(1)
        self.stretch.set('Asinh')
        self.apply_levels()

    def cancel(self):
        if self.watching:
            self.stop_watch()
        if self.process is not None and self.process.poll() is None:
            self.cancelled = True
            self.process.terminate()
            self.status.set('Cancelling…')
            self.cancel_button.configure(state='disabled')

    def close(self):
        if self.busy:
            if not messagebox.askyesno('Stop processing?', 'A job is running. Stop it and close the window?', parent=self.root):
                return
            self.cancel()
        if self.watching:
            self.stop_watch()
        self.astrometry.cancel()
        self.binary.cancel()
        self.root.destroy()


def main(initial_result=None):
    root = tk.Tk()
    PastraStackApp(root, initial_result=initial_result)
    root.mainloop()


if __name__ == '__main__':
    main()
