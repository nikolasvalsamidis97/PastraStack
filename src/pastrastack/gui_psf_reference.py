"""Collapsible reference-star picker over the target preview."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk

import numpy as np

from .gui_shell import Card
from .gui_tooltips import help_tip


class ReferencePicker:
    def __init__(self, parent, workspace):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from .gui_plot_toolbar import PlotToolbar
        self.parent, self.workspace = parent, workspace
        self.path = None
        self.collapsed = False
        self.panel = Card(parent, padding=18)
        self.panel._appearance_inset = True
        self._corner_pending = None
        self._corners = [tk.Label(self.panel, borderwidth=0, highlightthickness=0, padx=0, pady=0)
                         for _ in range(4)]
        self.panel.bind('<Configure>', self.refresh_corners, add='+')
        workspace.plot_canvases['selection'].mpl_connect('draw_event', self.refresh_corners)
        self.panel.columnconfigure(0, weight=1)
        self.panel.rowconfigure(1, weight=1)
        header = self.header = ttk.Frame(self.panel)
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
        controls.columnconfigure((0, 1), weight=1)
        self.toolbar = PlotToolbar(self.canvas, controls, pack_toolbar=False)
        button = ttk.Button(controls, text='Save image', command=self.toolbar.save_figure)
        button.grid(row=0, column=0, sticky='w')
        self.buttons = {'Save image': button}
        change = help_tip(ttk.Button(controls, text='Change file…', command=workspace.open_psf_file),
            'Replace the reference image while keeping A, B and C on the target.')
        change.grid(row=1, column=0, columnspan=2, sticky='ew', pady=(4, 0))
        self.change_file_button = change
        workspace.widgets.append(change)
        from .gui_plot_gestures import install_plot_gestures
        install_plot_gestures(self.canvas, mirror_parent=controls,
                              mirror_grid=dict(row=0, column=1, sticky='e'))
        help_tip(self.canvas.get_tk_widget(), 'Click a star; Automatic centering controls snapping. Drag its marker for exact positioning, or select it and use arrow keys for 0.2-pixel steps. Right-drag to pan; scroll to zoom.')
        self.canvas.mpl_connect('key_press_event', lambda event: self.workspace.nudge_marker(event, external=True))
        self.canvas.mpl_connect('button_press_event', self.pick)
        self.canvas.mpl_connect('motion_notify_event', lambda event: workspace.move_marker(event, external=True))
        self.canvas.mpl_connect('button_release_event', lambda event: workspace.release_marker(event, external=True))
        self.canvas.mpl_connect('figure_leave_event', workspace.cancel_marker_drag)
        self.parent.bind('<Configure>', self.position, add='+')
        self.workspace.app.theme.apply_widgets(self.panel)

    def position(self, _=None):
        restore = self.workspace.restore_reference
        if self.path and self.collapsed and self.workspace.measurement_type.get() != 'Wide binary':
            restore.pack(side='right',padx=2,before=self.workspace.role_selector)
        else:
            restore.pack_forget()
        if self.collapsed or self.path is None or self.workspace.measurement_type.get() == 'Wide binary':
            self.panel.place_forget()
            return
        width = min(420, max(240, int(self.parent.winfo_width() * .72)),
                    max(1, self.parent.winfo_width() - 24))
        height = min(430, max(180,self.parent.winfo_height()-70))
        self.panel.place(relx=1, x=-12, y=38, anchor='ne', width=width, height=height)
        self.panel.lift()
        self.refresh_corners()

    def refresh_corners(self, _=None):
        if self._corner_pending is None:
            self._corner_pending = self.panel.after_idle(self.paint_corners)

    def paint_corners(self):
        """Blend four tiny corner cutouts with the plot under this floating card.

        Tk child windows are rectangular, even with a rounded ttk style. Read
        only the four corner tiles from Matplotlib's existing render buffer;
        never redraw or copy the full plot for this decoration.
        """
        self._corner_pending = None
        if not self.panel.winfo_ismapped():
            return
        from PIL import Image, ImageTk
        from .gui_shell import rounded_card_overlay
        canvas = self.workspace.plot_canvases['selection']
        if not hasattr(canvas, 'renderer'):
            return
        widget = canvas.get_tk_widget()
        pixels = np.asarray(canvas.buffer_rgba())
        sx, sy = pixels.shape[1]/max(1, widget.winfo_width()), pixels.shape[0]/max(1, widget.winfo_height())
        ox = self.panel.winfo_rootx() - widget.winfo_rootx()
        oy = self.panel.winfo_rooty() - widget.winfo_rooty()
        size = 16
        colors = self.workspace.app.theme.colors
        overlay = rounded_card_overlay(colors['surface']).resize((48,48), Image.Resampling.LANCZOS)
        for label, (right, bottom) in zip(self._corners, [(0,0), (1,0), (0,1), (1,1)]):
            x = (self.panel.winfo_width()-size)*right
            y = (self.panel.winfo_height()-size)*bottom
            xx = np.clip(((ox+x+np.arange(size)+.5)*sx).astype(int), 0, pixels.shape[1]-1)
            yy = np.clip(((oy+y+np.arange(size)+.5)*sy).astype(int), 0, pixels.shape[0]-1)
            backdrop = Image.fromarray(pixels[np.ix_(yy, xx)]).convert('RGB')
            # Use exactly the card style's inset, radius and shadow. A full-size
            # circular mask creates squared notches where it meets the edges.
            tile = Image.alpha_composite(backdrop.convert('RGBA'),
                overlay.crop((right*32, bottom*32, right*32+size, bottom*32+size)))
            label._corner_image = ImageTk.PhotoImage(tile, master=self.panel)
            label.configure(image=label._corner_image)
            label.place(x=x, y=y, width=size, height=size, bordermode='ignore')
            label.lift()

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
        self.position()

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
        pass

    def pick(self, event):
        if (self.workspace.busy or not self.workspace.pick.get() or self.workspace.measuring()
                or self.toolbar.mode or self.collapsed or
                self.path != self.workspace.psf_path or event.button != 1 or
                event.inaxes is not self.ax or event.xdata is None or event.ydata is None):
            return
        self.canvas.get_tk_widget().focus_set()
        if self.workspace.pick_existing_marker(event, external=True):
            self.workspace.begin_marker_drag(event, external=True)
            return
        self.workspace.select_external_reference((event.xdata, event.ydata))

    def mark(self):
        from matplotlib.patches import Circle
        for artist in list(self.ax.lines) + list(self.ax.patches):
            artist.remove()
        xy = self.workspace.points.get('PSF reference')
        if xy is not None:
            self.ax.plot(*xy, '+', color='#cf25bd', ms=12, scalex=False, scaley=False)
            if self.workspace.active_marker == 'PSF reference':
                self.ax.plot(*xy, 'o', mfc='none', mec='#cf25bd', ms=15, scalex=False, scaley=False)
            try:
                radius = self.workspace.reference_radius()
                if np.isfinite(radius) and radius > 0:
                    self.ax.add_patch(Circle(xy, radius, fill=False, edgecolor='#cf25bd'))
            except ValueError:
                pass
        self.apply_theme()

    def apply_theme(self):
        self.workspace.app.theme.figure(self.figure)
        self.refresh_corners()
        if self.path is not None and not self.collapsed:
            self.canvas.draw_idle()
