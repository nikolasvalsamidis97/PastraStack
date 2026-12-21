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
    def build_plot_controls(self, parent, *, navigation_row, display_row, selection,
                            display_tip=None, compact=False):
        from .gui_plot_toolbar import PlotToolbar
        from .gui import entry
        self._navigation_pick = selection
        self.levels_timer = None
        toolbar_frame = ttk.Frame(parent,padding=(0,7,0,2))
        self.image_toolbar_frame = toolbar_frame
        toolbar_frame.grid(row=navigation_row, column=0, sticky='ew')
        # Hidden toolbar retains figure export and programmatic view history.
        self.toolbar = PlotToolbar(self.canvas, toolbar_frame, pack_toolbar=False)
        from .gui_plot_gestures import install_plot_gestures
        install_plot_gestures(self.canvas)
        button = help_tip(ttk.Button(toolbar_frame, text='Save image', command=self.save_plot),
                          'Save the displayed plot. Right-drag to pan; scroll to zoom around the pointer.')
        button.grid(row=0, column=0, sticky='w')
        self.navigation_buttons = {'Save image': button}
        from .gui_companion_display import FaintDetail
        self.faint = FaintDetail(self, toolbar_frame)
        toolbar_frame.columnconfigure(1, weight=1)
        self.navigation_hint = tk.StringVar(value='Right-drag to pan · Scroll to zoom')
        from .gui_measure import ImageRuler
        self.measure_enabled = tk.BooleanVar(value=False)
        self.measure_mode = tk.StringVar(value='Free click')
        self.measure_report = tk.StringVar(value='Measure distances on the image.')
        self.ruler = ImageRuler(enabled=lambda: self.measuring() and not getattr(self, 'busy', False), mode=self.measure_mode.get,
            report=self.measure_report.set, calibration=self.measure_calibration,
            color=lambda: self.root.appearance_colors.get('accent', '#49ced0'))
        ruler_controls = ttk.Frame(toolbar_frame)
        ruler_controls.grid(row=2, column=0, columnspan=2, sticky='ew', pady=(8, 0))
        ruler_controls.columnconfigure(1, weight=1)
        help_tip(ttk.Checkbutton(ruler_controls, text='Measure', variable=self.measure_enabled,
                                command=self.toggle_measure),
                 'Click two points in the same image. Drag a free-click point to adjust it; red points are snapped centres. '
                 'Click elsewhere to start a new measurement after placing both points. '
                 'Distances use displayed image pixels, including drizzle sampling; right-drag and scroll still navigate.').grid(row=0, column=0, sticky='w')
        modes = ttk.Combobox(ruler_controls, textvariable=self.measure_mode, state='readonly',
                            values=['Free click', 'Snap to centre'], width=14)
        modes.grid(row=0, column=1, padx=5, sticky='ew')
        help_tip(modes, 'Choose how the next endpoint is placed. Switch modes between clicks to mix '
                        'a snapped star centre and a free point; existing points are kept.')
        ttk.Button(ruler_controls, text='Clear', width=5, command=self.ruler.clear).grid(row=0, column=2)
        ttk.Label(ruler_controls, textvariable=self.measure_report, wraplength=310).grid(
            row=1, column=0, columnspan=3, sticky='w', pady=(5, 0))
        controls = help_tip(ttk.LabelFrame(parent, text='Display', padding=10), display_tip or 'Display settings change the visualization only; saved pixel values stay unchanged.')
        self.display_controls = controls
        controls.grid(row=display_row, column=0, sticky='ew', pady=(6, 0))
        self.stretch = tk.StringVar(value='Asinh')
        self.palette = tk.StringVar(value='gray')
        self.black, self.white = tk.StringVar(value='5'), tk.StringVar(value='99.9')
        help_tip(ttk.Label(controls, text='Scale'), 'Choose a linear, logarithmic, asinh or square-root display stretch.').grid(row=0, column=0, sticky='w')
        for col, variable, values in [(1, self.stretch, ['Linear', 'Log', 'Asinh', 'Sqrt']),
                                      (2, self.palette, ['gray', 'magma', 'viridis'])]:
            field = ttk.Combobox(controls, textvariable=variable, values=values, state='readonly', width=8)
            field.grid(row=0, column=col, padx=5)
            field.bind('<<ComboboxSelected>>', self.update_display)
        help_tip(ttk.Label(controls, text='Black / white %'), 'Set the pixel-value percentiles mapped to black and white. This changes visualization only.').grid(row=0, column=3, padx=(10, 4))
        for col, variable in [(4, self.black), (5, self.white)]:
            field = entry(controls, textvariable=variable, width=5)
            field.grid(row=0, column=col, padx=2)
            field.bind('<Return>', self.apply_levels)
        ttk.Button(controls, text='Apply', command=self.apply_levels).grid(row=0, column=6, padx=4)
        self.brightness, self.contrast = tk.DoubleVar(value=0), tk.DoubleVar(value=1)
        help_tip(ttk.Label(controls, text='Brightness'), 'Shift the display brightness without changing saved pixels.').grid(row=1, column=0, sticky='w', pady=7)
        ttk.Scale(controls, variable=self.brightness, from_=-1, to=1, command=self.update_display).grid(row=1, column=1, columnspan=2, sticky='ew', padx=5)
        help_tip(ttk.Label(controls, text='Contrast'), 'Expand or narrow the displayed intensity range.').grid(row=1, column=3, sticky='e')
        ttk.Scale(controls, variable=self.contrast, from_=.25, to=4, command=self.update_display).grid(row=1, column=4, columnspan=2, sticky='ew', padx=5)
        ttk.Button(controls, text='Reset display', command=self.reset_all_display).grid(row=1, column=6, padx=4)
        self.black_slider, self.white_slider = tk.DoubleVar(value=5), tk.DoubleVar(value=99.9)
        help_tip(ttk.Label(controls, text='Black %'), 'Pixels below this percentile are displayed as black.').grid(row=2, column=0, sticky='w', pady=4)
        ttk.Scale(controls, variable=self.black_slider, from_=0, to=99.99,
                  command=lambda value: self.slide_percentile('black', value)).grid(row=2, column=1, columnspan=2, sticky='ew', padx=5)
        help_tip(ttk.Label(controls, text='White %'), 'Pixels above this percentile are displayed as white.').grid(row=2, column=3, sticky='e')
        ttk.Scale(controls, variable=self.white_slider, from_=.01, to=100,
                  command=lambda value: self.slide_percentile('white', value)).grid(row=2, column=4, columnspan=3, sticky='ew', padx=5)
        if not compact:
            # Keep all controls inside narrower viewers; actions get their own row.
            for widget in controls.winfo_children():
                info=widget.grid_info()
                row,column=int(info['row']),int(info['column'])
                if column==6:
                    widget.grid_configure(row=3,column=4 if row==0 else 5,pady=(6,0))
                elif row==2 and column==4:
                    widget.grid_configure(columnspan=2)
            controls.columnconfigure((1,2,4,5),weight=1)
        if compact:
            # Keep the same widgets/callbacks in a narrow, vertically arranged panel.
            original = {(int(w.grid_info()['row']),int(w.grid_info()['column'])):w
                        for w in controls.winfo_children()}
            for widget in original.values():
                widget.grid_forget()
            placements = [((0,0),0,0,1),((0,1),0,1,1),((0,2),0,2,1),
                          ((0,3),1,0,1),((0,4),1,1,1),((0,5),1,2,1),
                          ((1,0),2,0,1),((1,1),2,1,2),
                          ((1,3),3,0,1),((1,4),3,1,2),
                          ((2,0),4,0,1),((2,1),4,1,2),
                          ((2,3),5,0,1),((2,4),5,1,2),
                          ((0,6),6,1,1),((1,6),6,2,1)]
            original[(0,3)].configure(text='Black / white %')
            controls.columnconfigure((1,2),weight=1)
            for old,row,column,span in placements:
                original[old].grid(row=row,column=column,columnspan=span,sticky='ew',padx=3,pady=4)
        self.gamma = tk.DoubleVar(value=1.)
        self.invert = tk.BooleanVar(value=False)
        extra = ttk.Frame(controls)
        extra.grid(row=7 if compact else 4, column=0, columnspan=3 if compact else 7, sticky='ew', pady=(8, 0))
        extra.columnconfigure(1, weight=1)
        help_tip(ttk.Label(extra, text='Gamma'), 'Adjust midtone brightness after the display stretch; 1 leaves it unchanged.').grid(row=0, column=0)
        ttk.Scale(extra, variable=self.gamma, from_=.2, to=3, command=self.update_display).grid(row=0, column=1, sticky='ew', padx=8)
        ttk.Checkbutton(extra, text='Invert', variable=self.invert, command=self.update_display).grid(row=1, column=0, columnspan=2, sticky='w', pady=4)
        ttk.Button(extra, text='Histogram…', command=self.show_histogram).grid(row=1, column=2)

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

