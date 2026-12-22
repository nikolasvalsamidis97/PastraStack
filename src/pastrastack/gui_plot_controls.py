"""Shared navigation and intensity controls for image workspaces.

Hosts provide root, figure, canvas, theme, arrays and artists. Controls affect
rendering only; image data, astrometry and photometry remain unchanged.
"""
import tkinter as tk
from tkinter import ttk, messagebox
import numpy as np
from .gui_tooltips import help_tip


def plot_model_surface(ax, model, centres):
    """Keep the original fitted heights and sample densely around stellar cores."""
    from matplotlib.colors import AsinhNorm
    z = np.asarray(model)
    low, high = float(np.nanmin(z)), float(np.nanmax(z))
    # Keep both extrema, even if the brightest peak is between coarse mesh lines.
    tips = np.array(np.unravel_index([np.nanargmin(z), np.nanargmax(z)], z.shape))
    axes = []
    for i, size in enumerate(z.shape):
        samples = np.linspace(0, size-1, min(size, 65), dtype=int)
        near = np.rint(centres[:, 1-i, None]).astype(int) + np.arange(-3, 4)
        axes.append(np.unique(np.r_[samples, tips[i], near.ravel().clip(0, size-1)]))
    iy, ix = axes
    xx, yy = np.meshgrid(ix, iy)
    norm = AsinhNorm(linear_width=max((high-low)*.01, 1e-12), vmin=low, vmax=high)
    ax.plot_surface(xx, yy, z[np.ix_(iy, ix)], rstride=1, cstride=1, cmap='viridis',
                    norm=norm, linewidth=0, antialiased=False)
    ax.set_box_aspect((z.shape[1], z.shape[0], .7*max(z.shape)), zoom=.8)


def plot_residual_surface(ax, residual, limit):
    """Keep narrow extrema visible on a bounded, zero-centred 3D mesh."""
    from scipy.ndimage import map_coordinates
    # Matplotlib colours each facet by its mean height. A coarse facet
    # spanning a nearby peak and trough can look white. Refine both tips
    # with linear interpolation, which cannot overshoot the measured values.
    z = np.asarray(residual)
    step = max(1, int(np.ceil(max(z.shape)/45)))
    tips = np.array(np.unravel_index([np.nanargmin(z), np.nanargmax(z)], z.shape))
    axes = []
    for n, extrema in zip(z.shape, tips):
        local = extrema[:, None] + np.array([-1., -.2, 0., .2, 1.])
        axes.append(np.unique(np.r_[0:n:step, n-1, local.ravel().clip(0, n-1)]))
    yy, xx = np.meshgrid(*axes, indexing='ij')
    heights = map_coordinates(z, [yy, xx], order=1, mode='nearest')
    # Preserve finite grid samples even if an adjacent pixel is masked.
    exact = (yy == np.floor(yy)) & (xx == np.floor(xx))
    heights[exact] = z[yy[exact].astype(int), xx[exact].astype(int)]
    return ax.plot_surface(xx, yy, heights, rstride=1, cstride=1, cmap='RdBu_r',
                           vmin=-limit, vmax=limit, linewidth=0)


class PlotControlsMixin:
    def build_plot_controls(self, *, selection, display_tip=None):
        from .gui_plot_toolbar import PlotToolbar
        from .gui_plot_gestures import install_plot_gestures
        from .gui_companion_display import FaintDetail
        from .gui_measure import ImageRuler
        self._navigation_pick = selection
        self.levels_timer = None
        parent = self.plot_settings = self.layout.settings
        header = ttk.Frame(parent)
        header.grid(row=0,column=0,sticky='ew',pady=(0,4))
        help_tip(ttk.Label(header,text='Plot settings',style='Section.TLabel'),
                 display_tip or 'Display adjustments leave the original pixels unchanged.').pack(side='left')
        ttk.Button(header,text='Reset',command=self.reset_all_display,padding=(7,3)).pack(side='right')

        controls = self.display_controls = ttk.Frame(parent)
        controls.grid(row=1,column=0,sticky='ew')
        controls.columnconfigure((0,1), weight=1, uniform='scale')
        self.stretch = tk.StringVar(value='Asinh')
        self.palette = tk.StringVar(value='gray')
        for col, variable, values in [(0, self.stretch, ['Linear', 'Log', 'Asinh', 'Sqrt']),
                                      (1, self.palette, ['gray', 'magma', 'viridis'])]:
            field = ttk.Combobox(controls,textvariable=variable,values=values,state='readonly',width=5)
            field.grid(row=0,column=col,sticky='ew',padx=2)
            field.bind('<<ComboboxSelected>>', self.update_display)
            help_tip(field, 'Image stretch' if col==0 else 'Colour map')
        self.black, self.white = tk.StringVar(value='5'), tk.StringVar(value='99.9')
        self.brightness = tk.DoubleVar(value=0)
        self.contrast = tk.DoubleVar(value=1)
        self.black_slider = tk.DoubleVar(value=5)
        self.white_slider = tk.DoubleVar(value=99.9)
        self.gamma = tk.DoubleVar(value=1.)
        self.invert = tk.BooleanVar(value=False)
        self.level_sliders = []
        self.level_rows = []
        levels = ttk.Frame(controls)
        levels.grid(row=1,column=0,columnspan=2,sticky='ew')
        levels.columnconfigure(1,weight=1)
        for name,var,low,high,tip in (
                ('Brightness',self.brightness,-1,1,'Shift the display brightness.'),
                ('Contrast',self.contrast,.25,4,'Expand or narrow the intensity range.'),
                ('Black %',self.black_slider,0,99.99,'Pixels below this percentile appear black. Enter an exact value and press Return.'),
                ('White %',self.white_slider,.01,100,'Pixels above this percentile appear white. Enter an exact value and press Return.'),
                ('Gamma',self.gamma,.2,3,'Adjust the midtones after stretching. 1 leaves them unchanged.')):
            caption = help_tip(ttk.Label(levels,text=name,style='Small.TLabel'),tip)
            command = self.update_display
            if var in (self.black_slider,self.white_slider):
                which = 'black' if var is self.black_slider else 'white'
                value = ttk.Entry(levels,textvariable=getattr(self,which),justify='right',width=6)
                value.configure(style='Level.TEntry')
                value.bind('<Return>',self.apply_levels)
                command = lambda v,k=which:self.slide_percentile(k,v)
            else:
                value = ttk.Label(levels,text=f'{var.get():.2f}',style='Small.TLabel')
                var.trace_add('write',lambda *_,v=var,label=value:label.configure(text=f'{v.get():.2f}'))
            help_tip(value,tip)
            slider = ttk.Scale(levels,variable=var,from_=low,to=high,command=command)
            self.level_rows.append((caption,slider,value))
            self.level_sliders.append(slider)
        ttk.Checkbutton(controls,text='Invert',variable=self.invert,command=self.update_display).grid(row=11,column=0,sticky='w')
        ttk.Button(controls,text='Histogram…',padding=(5,3),command=self.show_histogram).grid(row=11,column=1,sticky='e')

        tools = self.image_toolbar_frame = ttk.Frame(parent)
        tools.grid(row=2,column=0,sticky='ew',pady=(6,0))
        tools.columnconfigure((0,1),weight=1,uniform='tools')
        self.toolbar = PlotToolbar(self.canvas, tools, pack_toolbar=False)
        install_plot_gestures(self.canvas,mirror_parent=tools,
                              mirror_grid=dict(row=2,column=0,sticky='ew',padx=(0,2)))
        self.faint = FaintDetail(self, tools)
        self.navigation_hint = tk.StringVar(value='Right-drag to pan · Scroll to zoom')
        help_tip(ttk.Button(tools,text='Fit view',padding=(5,4),command=self.fit_view),
                 'Restore the view of the active plot.').grid(row=2,column=1,sticky='ew',padx=(2,0))
        button = help_tip(ttk.Button(tools,text='Save image',padding=(5,4),command=self.save_plot),
                          'Save the displayed plot. Right-drag to pan and scroll to zoom.')
        button.grid(row=3,column=1,sticky='ew',padx=(2,0),pady=(4,0))
        self.navigation_buttons = {'Save image':button}
        self.measure_enabled = tk.BooleanVar(value=False)
        self.measure_mode = tk.StringVar(value='Free click')
        self.measure_report = tk.StringVar(value='Click two points to measure.')
        self.ruler = ImageRuler(enabled=lambda: self.measuring() and not getattr(self,'busy',False),
            mode=self.measure_mode.get,report=self.measure_report.set,calibration=self.measure_calibration,
            color=lambda:self.root.appearance_colors.get('accent','#49ced0'))
        ruler = self.ruler_panel = ttk.Frame(tools)
        ruler.grid(row=4,column=0,columnspan=2,sticky='ew',pady=(4,0))
        ruler.grid_remove()
        ruler.columnconfigure(0,weight=1)
        help_tip(ttk.Checkbutton(tools,text='Measure',variable=self.measure_enabled,command=self.toggle_measure),
                 'Click two points to measure distance. Drag a free point to adjust it.').grid(row=3,column=0,sticky='w')
        ttk.Combobox(ruler,textvariable=self.measure_mode,state='readonly',width=9,
                     values=['Free click','Snap to centre']).grid(row=0,column=0,sticky='ew')
        ttk.Button(ruler,text='Clear',padding=(6,4),command=self.ruler.clear).grid(row=0,column=1)
        ttk.Label(ruler,textvariable=self.measure_report,wraplength=190).grid(row=1,column=0,columnspan=2,sticky='w')
        self.measure_enabled.trace_add('write',lambda *_:ruler.grid() if self.measure_enabled.get() else ruler.grid_remove())
        self.show_axes = tk.BooleanVar(value=True)
        ttk.Checkbutton(parent,text='Show axes',variable=self.show_axes,
                        command=self.sync_axes).grid(row=3,column=0,sticky='w')
        self.image_canvases = list(getattr(self,'plot_canvases',{}).values()) or [self.canvas]
        if hasattr(self, 'comparison_canvas'):
            self.image_canvases.extend([self.comparison_canvas,self.psf_views.canvases['2d']])
        for canvas in self.image_canvases:
            install_plot_gestures(canvas).view.show_axes=self.show_axes.get
        self.layout.settings_canvas.bind('<Configure>', self.arrange_levels, add='+')
        self.faint.enabled.trace_add('write',self.arrange_levels)
        self.arrange_levels()
        self.layout.app.bind_sidebar_wheel(self.layout.settings_canvas)

    def arrange_levels(self, *_):
        # On short screens reserve room for the optional detail sliders.
        height = self.layout.settings_canvas.winfo_height()
        compact = height < (680 if self.faint.enabled.get() else 550)*self.root.ui_font_scale
        if getattr(self,'_compact_levels',None)==compact:
            return
        self._compact_levels = compact
        for i,(label,slider,value) in enumerate(self.level_rows):
            row = i*2
            label.grid(row=row,column=0,sticky='w',pady=(4,0))
            value.grid(row=row,column=2,sticky='e',pady=(4,0))
            slider.grid(row=row if compact else row+1,column=int(compact),columnspan=1 if compact else 3,
                        sticky='ew',padx=4 if compact else 0,pady=(4,0) if compact else 0)

    def fit_view(self):
        self.toolbar.reset_view()

    def sync_axes(self):
        for canvas in self.image_canvases:
            if canvas._pastra_gestures.view.sync():
                canvas.draw_idle()

    def show_histogram(self):
        if not self.arrays:
            return
        from .gui_histogram import HistogramWindow
        previous = getattr(self, '_histogram', None)
        if previous is not None and previous.window.winfo_exists():
            previous.refresh()
            previous.window.lift()
        else:
            self._histogram = HistogramWindow(self)

    def measuring(self):
        return hasattr(self, 'measure_enabled') and self.measure_enabled.get()

    def clear_measurement(self):
        if hasattr(self, 'ruler'):
            self.ruler.clear()

    def register_measurement(self, image, **metadata):
        if hasattr(self, 'ruler'):
            self.ruler.register(image, **metadata)

    def refresh_measurement(self):
        if hasattr(self, 'ruler'):
            self.ruler.refresh()

    def toggle_measure(self):
        if self.measuring():
            self._navigation_pick.set(False)
            if hasattr(self, 'removing_stars'):
                self.removing_stars = False
            if str(self.toolbar.mode) == 'pan/zoom':
                self.toolbar.pan()
            elif str(self.toolbar.mode) == 'zoom rect':
                self.toolbar.zoom()
        self.ruler.clear()
        self.refresh_navigation()

    def measure_calibration(self, metadata):
        from .gui_measure import header_calibration
        from pathlib import Path
        path = metadata['path']
        app = getattr(self, 'app', self)
        astrometry = getattr(app, 'astrometry', None)
        if path and astrometry is not None:
            current = getattr(astrometry, 'current_path', None)
            if current and Path(path).resolve() == Path(current).resolve() and astrometry.solution is not None:
                solution = astrometry.solution
                return (None, solution.scale_arcsec) if solution.provisional else (solution.wcs, None)
            for target, (_, errors) in astrometry.cluster.applied.items():
                if Path(path).resolve() == Path(target).resolve():
                    return None, errors['calibration_scale']
        captured = getattr(self, 'captured_calibration', None)
        if captured and path and Path(path).resolve() == Path(captured['source']).resolve():
            from astropy.io import fits
            return header_calibration(fits.Header.fromstring(captured['header'], sep='\n'))
        return header_calibration(metadata['header'])

    def navigate(self, mode):
        getattr(self.toolbar, mode)()
        if self.toolbar.mode:
            self._navigation_pick.set(False)
        self.refresh_navigation()

    def select_mode(self):
        if self._navigation_pick.get():
            if self.measuring():
                self.measure_enabled.set(False)
                self.ruler.clear()
            if str(self.toolbar.mode) == 'pan/zoom':
                self.toolbar.pan()
            elif str(self.toolbar.mode) == 'zoom rect':
                self.toolbar.zoom()
        self.refresh_navigation()

    def save_plot(self):
        self.toolbar.save_figure()

    def refresh_navigation(self):
        self.navigation_hint.set('Right-drag to pan · Scroll to zoom')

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

    def display_groups(self):
        """Images that share intensity limits and the array defining those limits."""
        return [(self.arrays[-1], self.artists)]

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
            groups = []
            if not hasattr(self, '_percentile_cache'):
                from .gui_percentiles import DisplayPercentiles
                self._percentile_cache = DisplayPercentiles()
            for data, artists in self.display_groups():
                groups.append((artists, self._percentile_cache.percentile(data, [low, high])))
            self._display_levels = groups
            self._display_percentiles = (low, high)
            self.levels = groups[0][1]
            self.update_display()
            histogram = getattr(self, '_histogram', None)
            if histogram is not None and histogram.window.winfo_exists():
                if histogram._source_id != id(self.display_groups()[0][0]):
                    histogram.refresh()
                else:
                    histogram.sync_levels()
        except ValueError as exc:
            messagebox.showerror('Check display levels', str(exc), parent=self.root)

    def update_display(self, _=None):
        if not self.artists or not hasattr(self, 'levels'):
            return
        self.apply_display_groups(self._display_levels)
        self.canvas.draw_idle()

    def apply_display_groups(self, groups):
        """Only update normalization for the images whose display levels changed."""
        from astropy.visualization import ImageNormalize, LinearStretch, LogStretch, AsinhStretch, SqrtStretch, PowerStretch
        stretches = {'Linear': LinearStretch, 'Log': LogStretch, 'Asinh': AsinhStretch, 'Sqrt': SqrtStretch}
        for artists, (low, high) in groups:
            width = max(high-low, max(abs(low), 1)*1e-8)
            centre = (low+high)/2 - self.brightness.get()*width
            half = width/(2*self.contrast.get())
            norm = ImageNormalize(vmin=centre-half, vmax=centre+half,
                                  stretch=PowerStretch(self.gamma.get()) + stretches[self.stretch.get()](), clip=True)
            for artist in artists:
                artist.set_norm(norm)
                artist.set_cmap(self.palette.get() + ('_r' if self.invert.get() else ''))
                if hasattr(self, 'theme') and self.theme.enabled:
                    # Restore the latest palette when leaving observation mode.
                    self.theme.artists.setdefault(artist, {})['cmap'] = artist.get_cmap()
                    artist.set_cmap(self.theme.cmap.reversed() if self.invert.get() else self.theme.cmap)

    def reset_all_display(self):
        self.faint.reset()
        self.reset_display()

    def reset_display(self):
        self.toolbar.reset_view()
        self.black.set('5')
        self.white.set('99.9')
        self.black_slider.set(5)
        self.white_slider.set(99.9)
        self.brightness.set(0)
        self.contrast.set(1)
        self.stretch.set('Asinh')
        self.gamma.set(1.)
        self.invert.set(False)
        self.apply_levels()

