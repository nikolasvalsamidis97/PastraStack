"""Collapsible reference-star picker over the target preview."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk

import numpy as np

from .gui_shell import Card
from .gui_theme import set_button_active
from .gui_tooltips import help_tip


class ReferencePicker:
    def __init__(self, parent, workspace):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        self.parent, self.workspace = parent, workspace
        self.path = None
        self.collapsed = False
        self.panel = Card(parent, padding=10)
        self.panel.columnconfigure(0, weight=1)
        self.panel.rowconfigure(1, weight=1)
        header = ttk.Frame(self.panel)
        header.grid(row=0, column=0, sticky='ew')
        header.columnconfigure(0, weight=1)
        self.title = ttk.Label(header, text='Reference PSF', style='Section.TLabel')
        self.title.grid(row=0, column=0, sticky='w')
        self.toggle_button = help_tip(ttk.Button(header, text='Minimize', width=8,
                                                command=self.toggle),
                                      'Collapse or restore this reference viewer; the selected star is retained.')
        self.toggle_button.grid(row=0, column=1, padx=(4, 0))
        self.body = ttk.Frame(self.panel)
        self.body.grid(row=1, column=0, sticky='nsew')
        self.body.columnconfigure(0, weight=1)
        self.body.rowconfigure(1, weight=1)
        self.filename = ttk.Label(self.body, text='', style='Small.TLabel')
        self.filename.grid(row=0, column=0, sticky='ew', pady=4)
        self.figure = Figure(figsize=(3.5, 3.2), dpi=100, layout='constrained')
        self.ax = self.figure.add_subplot()
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.body)
        self.canvas.get_tk_widget().grid(row=1, column=0, sticky='nsew')
        controls = ttk.Frame(self.body)
        controls.grid(row=2, column=0, sticky='ew', pady=(4, 0))
        self.toolbar = NavigationToolbar2Tk(self.canvas, controls, pack_toolbar=False)
        self.buttons = {}
        for col, (name, action) in enumerate([
                ('Home', self.toolbar.home), ('Pan', lambda: self.navigate('pan')),
                ('Zoom', lambda: self.navigate('zoom')), ('Select star', self.select_mode)]):
            button = ttk.Button(controls, text=name, command=action, width=0, padding=(4, 5))
            button.grid(row=0, column=col, sticky='ew', padx=1)
            controls.columnconfigure(col, weight=1)
            self.buttons[name] = button
        self.canvas.mpl_connect('button_press_event', self.pick)
        self.parent.bind('<Configure>', self.position, add='+')
        self.workspace.app.theme.apply_widgets(self.panel)

    def position(self, _=None):
        if self.path is None or self.workspace.measurement_type.get() == 'Wide binary':
            self.panel.place_forget()
            return
        width = min(420, max(240, int(self.parent.winfo_width() * .72)),
                    max(1, self.parent.winfo_width() - 24))
        height = 48 if self.collapsed else min(430, max(180, self.parent.winfo_height() - 70))
        self.panel.place(relx=1, x=-12, y=38, anchor='ne', width=width, height=height)
        self.panel.lift()

    def show(self, path, data, *, expand=False):
        if self.path != path:
            from astropy.visualization import ImageNormalize, AsinhStretch
            self.path = path
            self.ax.clear()
            low, high = np.percentile(data[np.isfinite(data)], [5, 99.9])
            high = max(high, low + max(abs(low), 1.) * 1e-8)
            self.ax.imshow(np.ma.masked_invalid(data), origin='lower', interpolation='nearest',
                           cmap='gray', norm=ImageNormalize(vmin=low, vmax=high, stretch=AsinhStretch()))
            self.ax.set_xlabel('x (pixels)', fontsize=8)
            self.ax.set_ylabel('y (pixels)', fontsize=8)
            self.ax.tick_params(labelsize=8)
            name = Path(path).name
            self.filename.configure(text=name if len(name) <= 38 else name[:17]+'…'+name[-18:])
            help_tip(self.filename, str(path))
            self.toolbar.update()
            self.toolbar.push_current()
            self.select_mode()
            expand = True
        if expand:
            self.collapsed = False
            self.body.grid()
            self.toggle_button.configure(text='Minimize')
        self.mark()
        self.position()

    def hide(self):
        self.path = None
        self.panel.place_forget()

    def toggle(self):
        self.collapsed = not self.collapsed
        if self.collapsed:
            self.body.grid_remove()
        else:
            self.body.grid()
        self.toggle_button.configure(text='Restore' if self.collapsed else 'Minimize')
        self.position()

    def navigate(self, mode):
        getattr(self.toolbar, mode)()
        self.refresh_buttons()

    def select_mode(self):
        if str(self.toolbar.mode) == 'pan/zoom':
            self.toolbar.pan()
        elif str(self.toolbar.mode) == 'zoom rect':
            self.toolbar.zoom()
        self.refresh_buttons()

    def refresh_buttons(self):
        mode = str(self.toolbar.mode)
        for name, active in [('Pan', mode == 'pan/zoom'), ('Zoom', mode == 'zoom rect'),
                             ('Select star', not mode)]:
            set_button_active(self.buttons[name], active)

    def pick(self, event):
        if (self.workspace.busy or self.toolbar.mode or self.collapsed or
                self.path != self.workspace.psf_path or event.button != 1 or
                event.inaxes is not self.ax or event.xdata is None or event.ydata is None):
            return
        self.workspace.select_external_reference((event.xdata, event.ydata))

    def mark(self):
        from matplotlib.patches import Circle
        for artist in list(self.ax.lines) + list(self.ax.patches):
            artist.remove()
        xy = self.workspace.points.get('PSF reference')
        if xy is not None:
            self.ax.plot(*xy, '+', color='#cf25bd', ms=12, scalex=False, scaley=False)
            try:
                radius = float(self.workspace.radius.get())
                if np.isfinite(radius) and radius > 0:
                    self.ax.add_patch(Circle(xy, radius, fill=False, edgecolor='#cf25bd'))
            except ValueError:
                pass
        self.apply_theme()

    def apply_theme(self):
        self.workspace.app.theme.figure(self.figure)
        if self.path is not None and not self.collapsed:
            self.canvas.draw_idle()
