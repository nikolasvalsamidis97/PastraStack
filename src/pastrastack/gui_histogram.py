"""Bounded, display-only histogram with draggable percentile limits."""
import tkinter as tk
from tkinter import ttk
import numpy as np


class HistogramWindow:
    def __init__(self, owner):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from .gui_shell import Card
        self.owner, self.dragging = owner, None
        self.window = tk.Toplevel(owner.root)
        self.window.title('Display histogram')
        self.window.geometry('620x380')
        self.window.transient(owner.root)
        panel = Card(self.window, padding=18)
        panel.pack(fill='both', expand=True, padx=12, pady=12)
        ttk.Label(panel, text='Drag the black / white limits · Display only', style='Section.TLabel').pack(anchor='w')
        self.figure = Figure(figsize=(6, 3), dpi=100, layout='constrained')
        self.ax = self.figure.add_subplot()
        self.canvas = FigureCanvasTkAgg(self.figure, master=panel)
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        self.canvas.mpl_connect('button_press_event', self.press)
        self.canvas.mpl_connect('motion_notify_event', self.motion)
        self.canvas.mpl_connect('button_release_event', self.release)
        owner.theme.apply_widgets(self.window)
        self.refresh()

    def refresh(self):
        self.dragging = None
        self.lines = {}
        source = self.owner.display_groups()[0][0]
        self._source_id = id(source)
        data = np.ma.asarray(source).ravel()
        # A regular bounded sample avoids a full-size allocation on large stacks.
        data = data[::max(1, (data.size + 199999)//200000)].compressed()
        self.values = np.sort(data[np.isfinite(data)])
        self.ax.clear()
        if not self.values.size:
            self.canvas.draw_idle()
            return
        lo, hi = np.percentile(self.values, [0.1, 99.99])
        if hi <= lo:
            hi = lo + 1
        self.ax.hist(self.values, bins=160, range=(lo, hi), color='#43c7cb')
        self.ax.set_yscale('symlog', linthresh=1)
        self.ax.set_xlabel('Pixel value (sampled histogram)')
        self.ax.set_ylabel('Count')
        self.lines = {}
        for key, color in [('black', '#f0a94b'), ('white', '#b9c9ff')]:
            level = np.percentile(self.values, float(getattr(self.owner, key).get()))
            self.lines[key] = self.ax.axvline(level, color=color, linewidth=2, label=key.title())
        self.ax.legend()
        self.owner.theme.figure(self.figure)
        self.canvas.draw_idle()

    def sync_levels(self):
        """Keep the histogram consistent with sliders, entries and Reset."""
        if not self.values.size:
            return
        for key, line in self.lines.items():
            value = np.percentile(self.values, float(getattr(self.owner, key).get()))
            line.set_xdata([value, value])
        self.canvas.draw_idle()

    def press(self, event):
        if event.inaxes is not self.ax or event.button != 1 or not self.values.size:
            return
        self.dragging = min(self.lines, key=lambda k: abs(self.ax.transData.transform((self.lines[k].get_xdata()[0], 0))[0]-event.x))
        self.motion(event)

    def motion(self, event):
        if self.dragging is None or event.inaxes is not self.ax or event.xdata is None:
            return
        percentile = 100 * np.searchsorted(self.values, event.xdata, side='right') / len(self.values)
        self.owner.slide_percentile(self.dragging, percentile)
        value = np.percentile(self.values, float(getattr(self.owner, self.dragging).get()))
        self.lines[self.dragging].set_xdata([value, value])
        self.canvas.draw_idle()

    def release(self, event):
        if self.dragging is not None:
            self.dragging = None
            self.owner.apply_levels()
