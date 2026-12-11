"""Lazy, read-only stellar cutout views for the stacking workspace."""
import tkinter as tk
from tkinter import ttk

import numpy as np


def stellar_cutout(data, extent, centre=None, radius=16.):
    """Return original samples and their displayed coordinates (including drizzle).

    The centre/radius use the Images plot's reference coordinates, not array
    indices. No PSF fitting, background subtraction or interpolation is applied.
    """
    data = np.ma.asarray(data, dtype=float).filled(np.nan)
    if data.ndim != 2 or not np.isfinite(data).any():
        raise ValueError('No finite image pixels available')
    left, right, bottom, top = extent
    height, width = data.shape
    dx, dy = (right-left)/width, (top-bottom)/height
    if dx <= 0 or dy <= 0 or not np.isfinite(radius) or radius <= 0:
        raise ValueError('Invalid image extent or PSF radius')
    if centre is None:
        # Ignore isolated hot pixels when selecting an initial star. This only
        # locates the view: the displayed samples below are always original.
        from scipy.ndimage import gaussian_filter, median_filter
        background = np.nanmedian(data)
        clean = np.where(np.isfinite(data), data, background)
        smooth = gaussian_filter(median_filter(clean, size=3), 1.)
        smooth[~np.isfinite(data)] = -np.inf
        iy, ix = np.unravel_index(np.argmax(smooth), data.shape)
        centre = (left+(ix+.5)*dx, bottom+(iy+.5)*dy)
    cx, cy = centre
    x = left+(np.arange(width)+.5)*dx
    y = bottom+(np.arange(height)+.5)*dy
    xi = np.flatnonzero(np.abs(x-cx) <= radius)
    yi = np.flatnonzero(np.abs(y-cy) <= radius)
    if not len(xi) or not len(yi):
        raise ValueError('Selected star is outside this image')
    xs, ys = slice(xi[0], xi[-1]+1), slice(yi[0], yi[-1]+1)
    cut = data[ys, xs].copy()
    if not np.isfinite(cut).any():
        raise ValueError('No finite pixels around the selected position')
    bounds = (x[xi[0]]-dx/2, x[xi[-1]]+dx/2,
              y[yi[0]]-dy/2, y[yi[-1]]+dy/2)
    return cut, x[xs], y[ys], bounds, tuple(centre)


class PSFViews:
    def __init__(self, app):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from .gui import entry
        from .gui_plot_toolbar import PlotToolbar
        from .gui_plot_gestures import install_plot_gestures
        from .gui_tooltips import help_tip
        self.app = app
        self.pages, self.figures, self.canvases, self.toolbars = {}, {}, {}, {}
        self.centre = None
        self.radius = tk.StringVar(value='16')
        self.report = tk.StringVar(value='Open an image to inspect its stellar profile.')
        self.dirty = {'2d', '3d'}
        for key, title in [('2d', '2D PSF'), ('3d', '3D PSF')]:
            page = ttk.Frame(app.tabs)
            app.tabs.add(page, text=title)
            controls = ttk.Frame(page, padding=(4, 4))
            controls.pack(fill='x')
            ttk.Label(controls, text='Radius (px)').pack(side='left')
            field = entry(controls, textvariable=self.radius, width=5)
            field.pack(side='left', padx=6)
            field.bind('<Return>', self.refresh)
            ttk.Button(controls, text='Apply', command=self.refresh).pack(side='left')
            help_tip(field, 'Cutout radius in the Images plot coordinates. For another star, '
                     'click its position in Images with anchor selection and Measure switched off.')
            help_tip(ttk.Label(page, textvariable=self.report, padding=(6, 3)),
                     'Observed stellar profile; no PSF model is fitted. Pixel values are unchanged. '
                     'Choose another centre by clicking a star in Images with anchor selection and Measure off. '
                     + ('Right-drag to pan; scroll to zoom.' if key == '2d' else
                        'Drag to rotate. Surface height is linear in pixel value; the display mesh uses at most 65 × 65 samples.')).pack(fill='x')
            figure = Figure(figsize=(9, 6), dpi=100, layout='constrained')
            canvas = FigureCanvasTkAgg(figure, master=page)
            canvas.get_tk_widget().pack(fill='both', expand=True)
            self.pages[key], self.figures[key], self.canvases[key] = page, figure, canvas
            self.toolbars[key] = PlotToolbar(canvas, page, pack_toolbar=False)
            install_plot_gestures(canvas)
        app.canvas.mpl_connect('button_press_event', self.pick)

    def active(self):
        return next((key for key, page in self.pages.items()
                     if str(page) == self.app.tabs.select()), None)

    def reset(self, centre=None):
        self.centre = tuple(centre) if centre is not None else None
        self.dirty = {'2d', '3d'}

    def refresh(self, _=None):
        self.dirty = {'2d', '3d'}
        self.show()

    def pick(self, event):
        app = self.app
        if (event.button != 1 or event.inaxes is None or event.xdata is None
                or app.busy or app.measuring() or app.pick_anchors.get()
                or event.inaxes not in [artist.axes for artist in app.artists]):
            return
        self.reset((float(event.xdata), float(event.ydata)))

    def show(self):
        key = self.active()
        if key is None or key not in self.dirty:
            return
        try:
            radius = float(self.radius.get())
            if not np.isfinite(radius) or not 1 <= radius <= 128:
                raise ValueError
        except ValueError:
            self.report.set('Choose a radius between 1 and 128 pixels.')
            return
        figure = self.figures[key]
        figure.clear()
        app = self.app
        count = len(app.artists)
        if not count:
            ax = figure.subplots()
            ax.axis('off')
            ax.text(.5, .5, 'Open an image to inspect its PSF', ha='center', va='center', transform=ax.transAxes)
            self.report.set('No image loaded.')
        else:
            from astropy.visualization import ImageNormalize, AsinhStretch
            cols = min(3, count)
            rows = (count+cols-1)//cols
            for i, artist in enumerate(app.artists):
                ax = figure.add_subplot(rows, cols, i+1, projection='3d' if key == '3d' else None)
                ax.set_title(artist.axes.get_title(), fontsize=10)
                try:
                    cut, x, y, bounds, centre = stellar_cutout(
                        artist.get_array(), artist.get_extent(), self.centre, radius)
                    if self.centre is None:
                        self.centre = centre
                    finite = cut[np.isfinite(cut)]
                    lo, hi = np.percentile(finite, [1, 99.9])
                    norm = ImageNormalize(vmin=lo, vmax=max(hi, lo+max(abs(lo), 1)*1e-8), stretch=AsinhStretch())
                    if key == '2d':
                        image = ax.imshow(cut, origin='lower', extent=bounds, cmap='viridis',
                                          norm=norm, interpolation='nearest')
                        figure.colorbar(image, ax=ax, shrink=.75, label='Pixel value')
                    else:
                        # Bound interactive mesh size without changing image data.
                        ix = np.unique(np.linspace(0, len(x)-1, min(65, len(x))).astype(int))
                        iy = np.unique(np.linspace(0, len(y)-1, min(65, len(y))).astype(int))
                        xx, yy = np.meshgrid(x[ix], y[iy])
                        ax.plot_surface(xx, yy, cut[np.ix_(iy, ix)], cmap='viridis',
                                        rstride=1, cstride=1, linewidth=0, antialiased=False)
                        ax.set_zlabel('Pixel value')
                        ax.view_init(elev=30, azim=-60)
                        ax.set_box_aspect((1, 1, .7), zoom=.8)
                    ax.set_xlabel(artist.axes.get_xlabel())
                    ax.set_ylabel(artist.axes.get_ylabel() or app.artists[0].axes.get_ylabel())
                except ValueError as exc:
                    ax.set_axis_off()
                    text = ax.text2D if key == '3d' else ax.text
                    text(.5, .5, str(exc), ha='center', transform=ax.transAxes)
            centre_text = '' if self.centre is None else f'Centre: {self.centre[0]:.2f}, {self.centre[1]:.2f} px. '
            self.report.set(centre_text+'Observed stellar profile')
        app.theme.figure(figure)
        self.toolbars[key].update()
        self.canvases[key].draw_idle()
        self.dirty.discard(key)
