"""Separate post-stacking workspace; catalogue solving is added independently."""

from pathlib import Path
import tkinter as tk
from tkinter import messagebox, ttk

import numpy as np

from .gui_tooltips import help_tip


class AstrometryWorkspace:
    def __init__(self, parent, app):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        self.app = app
        self.images = {}
        self.current_path = None
        self.data = None
        self.header = None
        parent.columnconfigure(0, weight=1)
        parent.rowconfigure(1, weight=1)
        controls = ttk.Frame(parent, padding=12)
        controls.grid(row=0, column=0, sticky='ew')
        controls.columnconfigure(1, weight=1)
        ttk.Label(controls, text='Stacked image').grid(row=0, column=0, padx=(0, 8))
        self.selected = tk.StringVar()
        self.selector = help_tip(ttk.Combobox(controls, textvariable=self.selected, state='readonly'),
                                 lambda: self.current_path or 'Choose a saved stack and percentage group. This selection is independent of the alignment preview.')
        self.selector.grid(row=0, column=1, sticky='ew')
        self.selector.bind('<<ComboboxSelected>>', self.show_selected)
        self.match_button = help_tip(ttk.Button(controls, text='Match Gaia', state='disabled'),
                                    'Gaia matching and calibration calculations are not implemented yet. This workspace prepares the selected stack for that next step.')
        self.match_button.grid(row=0, column=2, padx=(12, 0))
        self.figure = Figure(figsize=(10, 7), dpi=100, facecolor='#f8fafc')
        self.canvas = FigureCanvasTkAgg(self.figure, master=parent)
        self.canvas.get_tk_widget().grid(row=1, column=0, sticky='nsew')
        toolbar_frame = ttk.Frame(parent)
        toolbar_frame.grid(row=2, column=0, sticky='ew')
        self.toolbar = NavigationToolbar2Tk(self.canvas, toolbar_frame)
        self.status = tk.StringVar(value='Produce or open a stack to start.')
        ttk.Label(parent, textvariable=self.status, padding=12).grid(row=3, column=0, sticky='w')

    def add_result(self, result):
        """Include batch members and preserve the user's current calibration image."""
        preferred = {}
        for info in result['images']:
            path = str(Path(info['path']).resolve())
            preferred[path] = info['title']
        for folder in result['jobs'].values():
            folder = Path(folder).resolve()
            for path in sorted((folder/'data').glob('stack_*.fits')):
                path = str(path)
                title = preferred.get(path, Path(path).stem.replace('stack_', '').replace('_', '–')+'%')
                self.images[path] = f'{folder.name} · {title}'
        for path, title in preferred.items():
            self.images[path] = f'{Path(path).parent.parent.name} · {title}'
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
        from astropy.visualization import AsinhStretch, ImageNormalize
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
        self.current_path, self.data, self.header = path, data, header
        self.figure.clear()
        ax = self.figure.add_subplot()
        finite = data[np.isfinite(data)]
        low, high = np.percentile(finite, [5, 99.9])
        high = max(high, low+max(abs(float(low)), 1.)*1e-8)
        ax.imshow(np.ma.masked_invalid(data), origin='lower', interpolation='nearest', cmap='gray',
                  norm=ImageNormalize(vmin=low, vmax=high, stretch=AsinhStretch(), clip=True))
        ax.set_title(self.images[path], fontsize=11)
        # These are actual output pixels, not the alignment viewer's reference grid.
        ax.set_xlabel('Stack x (pixels)')
        ax.set_ylabel('Stack y (pixels)')
        self.figure.tight_layout()
        self.toolbar.update()
        self.status.set('Stack loaded · Gaia matching and calibration calculations are not implemented yet.')
        self.apply_theme()

    def apply_theme(self):
        self.app.theme.figure(self.figure)
        self.canvas.draw_idle()
