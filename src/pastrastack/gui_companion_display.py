"""Inline, display-only faint detail controls shared by the three workspaces."""
from concurrent.futures import ThreadPoolExecutor
from threading import Event
import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.colors import AsinhNorm
from matplotlib.image import AxesImage

from .companion_display import filtered_frames, visible_samples
from .gui_measure import pixel_transform
from .gui_tooltips import help_tip


class FaintDetail:
    def __init__(self, workspace, parent):
        self.workspace = workspace
        self.root = workspace.root
        self.originals, self.arrays, self.layers = [], [], []
        self.timer = self.cancelled = self.future = None
        self.worker = ThreadPoolExecutor(max_workers=1, thread_name_prefix='faint-detail')
        self.enabled = tk.BooleanVar(value=False)
        self.strength = tk.DoubleVar(value=1.3)
        self.sigma = tk.DoubleVar(value=4.)
        self.notice = tk.StringVar()
        self.checkbox = help_tip(
            ttk.Checkbutton(parent, text='Faint detail', variable=self.enabled,
                            command=self.toggle, state='disabled'),
            'Subtract local glow for display only. Red is above the local background, '
            'blue below and white near zero. Rings and spikes can be PSF artifacts.')
        self.checkbox.grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 5))
        box = self.controls = ttk.Frame(parent)
        box.grid(row=1, column=0, columnspan=2, sticky='ew', pady=(8, 0))
        box.columnconfigure(0, weight=1)
        self.values = []
        for row, (label, var, low, high, callback, tip) in enumerate((
            ('Strength', self.strength, 0, 2, self.style_changed, 'Increase contrast for small differences near white.'),
            ('Detail size', self.sigma, .5, 12, self.filter_changed, 'Blur radius (Gaussian sigma) in image pixels.'),
        )):
            ttk.Label(box, text=label).grid(row=2*row, column=0, sticky='w')
            slider = ttk.Scale(box, variable=var, from_=low, to=high, command=callback)
            help_tip(slider, tip).grid(row=2*row+1, column=0, columnspan=2, sticky='ew')
            value = ttk.Label(box, width=8, anchor='e')
            value.grid(row=2*row, column=1, sticky='e')
            self.values.append(value)
        row = ttk.Frame(box)
        row.grid(row=4, column=0, columnspan=2, sticky='ew', pady=(4, 0))
        self.auto = help_tip(ttk.Button(row, text='Auto levels in view', command=self.auto_levels),
                             'Stretch the visible pixels to emphasize faint detail. Zoom or pan and press again to rescale.')
        self.auto.grid(row=0, column=0)
        ttk.Label(row, textvariable=self.notice, wraplength=190,style='Small.TLabel').grid(row=1, column=0, sticky='w')
        box.grid_remove()

    def attach(self, artists, arrays):
        # A PSF redraw can recreate the axes without changing the source.
        same = len(arrays) == len(self.arrays) and all(a is b for a, b in zip(arrays, self.arrays))
        reuse = [layer.get_array() for layer in self.layers] if same else []
        self._stop()
        self._remove()
        self.originals, self.arrays = list(artists), list(arrays)
        self.checkbox.configure(state='normal' if artists else 'disabled')
        if not artists:
            self.enabled.set(False)
        if reuse and self.enabled.get() and self.filtered_sigma == self.sigma.get():
            self._show(reuse, keep_levels=True)
        else:
            self.toggle()

    def toggle(self):
        self._stop()
        if self.enabled.get() and self.originals:
            self.checkbox.configure(text='Faint detail · active')
            self.controls.grid()
            self.filter_changed(immediate=True)
        else:
            self.checkbox.configure(text='Faint detail')
            self.controls.grid_remove()
            self._remove()

    def reset(self):
        self.enabled.set(False)
        self.strength.set(1.3)
        self.sigma.set(4.)
        self.toggle()

    def _remove(self):
        for raw, layer in zip(self.originals, self.layers):
            if layer.axes is not None and layer in layer.axes.images:
                layer.remove()
                raw.set_visible(True)
                raw.figure.canvas.draw_idle()
        self.layers = []

    def _stop(self):
        if self.timer is not None:
            self.root.after_cancel(self.timer)
            self.timer = None
        if self.cancelled is not None:
            self.cancelled.set()
            self.cancelled = None
        if self.future is not None:
            self.future.cancel()
            self.future = None

    def close(self):
        self._stop()
        self.worker.shutdown(wait=False, cancel_futures=True)

    def filter_changed(self, _=None, *, immediate=False):
        self._stop()
        self.pending_auto = False
        self.values[0].configure(text=f'{self.strength.get():.2f}')
        self.values[1].configure(text=f'{self.sigma.get():.2f} px')
        self.notice.set('Updating…')
        if immediate:
            self._start()
        else:
            self.timer = self.root.after(90, self._start)

    def _start(self):
        self.timer = None
        self.cancelled = Event()
        args = (self.arrays, self.sigma.get(), self.cancelled)
        if sum(a.size for a in self.arrays) <= 262144:
            self._show(filtered_frames(*args))
        else:
            self.future = self.worker.submit(filtered_frames, *args)
            self._poll()

    def _poll(self):
        if not self.future.done():
            self.timer = self.root.after(30, self._poll)
            return
        self.timer = None
        future, self.future = self.future, None
        try:
            frames = future.result()
        except (MemoryError, ValueError) as exc:
            self.enabled.set(False)
            self.toggle()
            self.workspace.status.set(f'Cannot show faint detail: {exc}')
            return
        self._show(frames)

    def _show(self, frames, keep_levels=False):
        # Keep the original artists registered for measuring and snapping.
        self._remove()
        self.filtered_sigma = self.sigma.get()
        for raw, pixels in zip(self.originals, frames):
            layer = AxesImage(raw.axes, origin=raw.origin, extent=raw.get_extent(),
                              interpolation='nearest', transform=raw.get_transform(), cmap='RdBu_r')
            layer.set_data(pixels)
            if self.workspace.theme.enabled:
                theme = self.workspace.theme
                theme.artists.setdefault(layer, {})['cmap'] = layer.get_cmap()
                layer.set_cmap(theme.cmap)
            raw.axes.add_image(layer)
            raw.set_visible(False)
            self.layers.append(layer)
        if not keep_levels:
            self.limit = self._limit(visible=False) or 1e-8
            self.notice.set(f'±{self.limit:.4g}')
        if self.pending_auto:
            self.auto_levels()
        else:
            self.style_changed()

    def sync_transform(self):
        for raw, layer in zip(self.originals, self.layers):
            layer.set_transform(raw.get_transform())

    def _limit(self, visible):
        samples = []
        for layer in self.layers:
            data, ax = layer.get_array(), layer.axes
            if visible:
                transform = pixel_transform(layer) - ax.transData
                samples.append(visible_samples(data, transform, ax.get_xlim(), ax.get_ylim()))
            else:
                step = max(1, int(np.ceil(np.sqrt(data.size/200000))))
                samples.append(data[::step, ::step].compressed())
        values = np.concatenate(samples)
        if values.size:
            # Start gently to preserve bright structure. Auto boosts faint contrast.
            return max(float(np.percentile(np.abs(values), 99 if visible else 99.9)), 1e-8)

    def auto_levels(self):
        if self.timer is not None or self.future is not None:
            self.pending_auto = True
            self.notice.set('Auto pending…')
            return
        self.pending_auto = False
        limit = self._limit(visible=True)
        if limit is None:
            self.notice.set('No valid pixels')
            self.style_changed()
            return
        label = 'Already' if limit == self.limit else 'Auto'
        self.limit = limit
        self.notice.set(f'{label} ±{limit:.4g}')
        self.style_changed()

    def style_changed(self, _=None):
        strength = self.strength.get()
        self.values[0].configure(text=f'{strength:.2f}')
        for layer in self.layers:
            layer.set_norm(AsinhNorm(linear_width=max(self.limit*.1*10**(-strength), 1e-12),
                                     vmin=-self.limit, vmax=self.limit))
        if self.layers:
            self.layers[0].figure.canvas.draw_idle()
