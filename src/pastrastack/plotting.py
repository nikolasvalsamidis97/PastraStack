"""Shared interactive display controls for saved stacks and image arrays."""

import numpy as np


class _DisplayControls:
    def __init__(self, figure, artists, limits):
        from matplotlib.colors import AsinhNorm, LogNorm, PowerNorm
        from matplotlib.widgets import Slider, RangeSlider, RadioButtons, Button

        self.figure, self.artists = figure, artists
        self.original_norm = artists[0].norm
        low, high = self.original_norm.vmin, self.original_norm.vmax
        if not np.isfinite([low, high]).all() or high <= low:
            low, high = limits
        minimum, maximum = min(limits[0], low), max(limits[1], high)
        self.levels = RangeSlider(figure.add_axes([.14, .21, .48, .025]),
                                  'Black / white', minimum, maximum,
                                  valinit=(low, high), valfmt='%.3g')
        self.brightness = Slider(figure.add_axes([.14, .15, .48, .025]),
                                 'Brightness', -1, 1, valinit=0)
        self.contrast = Slider(figure.add_axes([.14, .09, .48, .025]),
                               'Contrast', .25, 4, valinit=1)
        mode = ('Asinh' if isinstance(self.original_norm, AsinhNorm) else
                'Log' if isinstance(self.original_norm, LogNorm) else
                'Sqrt' if isinstance(self.original_norm, PowerNorm)
                and self.original_norm.gamma == .5 else 'Linear')
        self.initial_mode = ('Linear', 'Log', 'Asinh', 'Sqrt').index(mode)
        self.scale = RadioButtons(figure.add_axes([.73, .07, .12, .19]),
                                  ('Linear', 'Log', 'Asinh', 'Sqrt'),
                                  active=self.initial_mode)
        self.reset = Button(figure.add_axes([.87, .12, .10, .05]), 'Reset')
        self._resetting = False
        for slider in (self.levels, self.brightness, self.contrast):
            slider.on_changed(self.update)
        self.scale.on_clicked(self.update)
        self.reset.on_clicked(self.restore)
        figure.text(.14, .025, 'Display only · shared across panels · pan/zoom with the toolbar',
                    fontsize=9, color='0.35')

    def update(self, _=None):
        if self._resetting:
            return
        from astropy.visualization import (ImageNormalize, LinearStretch, LogStretch,
                                            AsinhStretch, SqrtStretch)
        low, high = self.levels.val
        width = max(high-low, np.finfo(float).eps * max(abs(low), abs(high), 1))
        centre = (low+high)/2 - self.brightness.val*width
        half = width/(2*self.contrast.val)
        stretch = {'Linear': LinearStretch, 'Log': LogStretch,
                   'Asinh': AsinhStretch, 'Sqrt': SqrtStretch}[self.scale.value_selected]()
        norm = ImageNormalize(vmin=centre-half, vmax=centre+half, stretch=stretch, clip=True)
        for artist in self.artists:
            artist.set_norm(norm)
        self.figure.canvas.draw_idle()

    def restore(self, _=None):
        self._resetting = True
        try:
            for slider in (self.levels, self.brightness, self.contrast):
                slider.reset()
            self.scale.set_active(self.initial_mode)
            for artist in self.artists:
                artist.set_norm(self.original_norm)
        finally:
            self._resetting = False
        self.figure.canvas.draw_idle()


def plot_images(image, *images, ax=None, show=True, controls=None, titles=None,
                ncols=3, **imshow_kwargs):
    import matplotlib.pyplot as plt
    from .pipeline import StackImage
    from .resampling import AlignedStack
    from .visualization import image_display_norm

    if images:
        items = [image, *images]
    elif isinstance(image, np.ndarray) and image.ndim == 3:
        items = list(image)
    elif isinstance(image, (list, tuple)):
        if not image:
            raise ValueError('Provide at least one image')
        items = (list(image) if isinstance(image[0], AlignedStack)
                 or np.ndim(image[0]) == 2 else [image])
    else:
        items = [image]
    if not items:
        raise ValueError('Provide at least one image')
    if isinstance(ncols, (bool, np.bool_)) or not isinstance(ncols, (int, np.integer)) or ncols < 1:
        raise ValueError('ncols must be a positive integer')
    controls = ax is None if controls is None else controls
    if ax is not None and (len(items) != 1 or controls):
        raise ValueError('ax= supports one image with controls=False; omit ax for a controlled figure')
    if titles is not None:
        titles = [titles] if isinstance(titles, str) else list(titles)
        if len(titles) != len(items):
            raise ValueError('titles must contain one title per image')
    arrays, bounds = [], []
    for item in items:
        data = np.ma.masked_invalid(item.data if isinstance(item, AlignedStack) else np.asanyarray(item))
        if data.ndim != 2 or not data.count():
            raise ValueError('Each image must be a 2-D array with finite, unmasked pixels')
        arrays.append(data)
        bounds.append((float(data.min()), float(data.max())))
    low, high = min(v[0] for v in bounds), max(v[1] for v in bounds)
    high = max(high, low + max(abs(low)*1e-6, 1e-6))

    if ax is None:
        cols = min(ncols, len(items))
        rows = (len(items)+cols-1)//cols
        fig, grid = plt.subplots(rows, cols, squeeze=False,
                                 figsize=(max(10, 5*cols) if controls else 5*cols,
                                          4.5*rows + (2.5 if controls else 0)))
        fig.subplots_adjust(left=.07, right=.98, top=.90,
                            bottom=.34 if controls else .14, wspace=.25, hspace=.4)
        axes = grid.ravel()[:len(items)]
        for extra in grid.ravel()[len(items):]:
            fig.delaxes(extra)
    else:
        fig, axes = ax.figure, np.array([ax])
    artists = []
    for index, (item, data, panel) in enumerate(zip(items, arrays, axes)):
        options = dict(origin='lower', cmap='magma', interpolation='nearest')
        if isinstance(item, AlignedStack):
            x, y = item.origin_xy
            scale = item.pixel_scale
            options['extent'] = (x-scale/2, x+(data.shape[1]-.5)*scale,
                                 y-scale/2, y+(data.shape[0]-.5)*scale)
        options.update(imshow_kwargs)
        if index:
            options.pop('vmin', None)
            options.pop('vmax', None)
            options['norm'] = artists[0].norm
        elif not any(key in options for key in ('norm', 'vmin', 'vmax')):
            options['norm'] = image_display_norm(data)
        artists.append(panel.imshow(data, **options))
        panel.set(xlabel='Reference x (pixels)', ylabel='Reference y (pixels)')
        if titles is not None:
            panel.set_title(titles[index])
        elif isinstance(item, StackImage):
            lo, hi = item.percentage_range
            label = f'Auto · top {hi:.4g}%' if item.auto_selection else f'{lo:g}–{hi:g}%'
            panel.set_title(f'{label} · {len(item.frame_indices)} exposures · {item.method}')
    if controls:
        # Keep widgets/callbacks alive even if the caller only keeps an Axes.
        fig._pastrastack_controls = _DisplayControls(fig, artists, (low, high))
    if show:
        plt.show()
    return axes[0] if len(axes) == 1 else axes
