"""Shared navigation and intensity controls for image workspaces.

Hosts provide root, figure, canvas, theme, arrays and artists. Controls affect
rendering only; image data, astrometry and photometry remain unchanged.
"""
import tkinter as tk
from tkinter import ttk, messagebox
import numpy as np
from .gui_tooltips import help_tip


class PlotControlsMixin:
    def build_plot_controls(self, parent, *, navigation_row, display_row, selection, display_tip=None, compact=False):
        from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk
        from .gui import entry
        self._navigation_pick = selection
        self.levels_timer = None
        toolbar_frame = ttk.Frame(parent,padding=(0,7,0,2))
        self.image_toolbar_frame = toolbar_frame
        toolbar_frame.grid(row=navigation_row, column=0, sticky='ew')
        # Keep Matplotlib navigation behaviour, with readable labelled controls.
        self.toolbar = NavigationToolbar2Tk(self.canvas, toolbar_frame, pack_toolbar=False)
        self.navigation_buttons = {}
        for name, command in [('Home', lambda: self.toolbar.home()), ('Back', lambda: self.toolbar.back()),
                              ('Forward', lambda: self.toolbar.forward()),
                              ('Pan', lambda: self.navigate('pan')),
                              ('Zoom', lambda: self.navigate('zoom')),
                              ('Save figure', lambda: self.toolbar.save_figure())]:
            button = ttk.Button(toolbar_frame, text=name, command=command,
                                width=0 if compact else (10 if name == 'Save figure' else 7),
                                padding=(5,6) if compact else (9,6))
            if compact:
                index=len(self.navigation_buttons)
                toolbar_frame.columnconfigure(index%3,weight=1,uniform='navigation')
                button.grid(row=index//3,column=index%3,sticky='ew',padx=2,pady=2)
            else:
                button.pack(side='left', padx=(0,4))
            self.navigation_buttons[name] = button
        self.navigation_hint = tk.StringVar(value='Pan: left-drag · Zoom: draw a box')
        for name, button in self.navigation_buttons.items():
            help_tip(button, {'Pan': 'Drag with the left mouse button to pan.', 'Zoom': 'Drag a rectangle to zoom.',
                             'Home': 'Reset the image view.', 'Back': 'Previous view.', 'Forward': 'Next view.',
                             'Save figure': 'Export the displayed figure.'}[name])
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
        ttk.Button(controls, text='Reset display', command=self.reset_display).grid(row=1, column=6, padx=4)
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

    def navigate(self, mode):
        getattr(self.toolbar, mode)()
        if self.toolbar.mode:
            self._navigation_pick.set(False)
        self.refresh_navigation()

    def select_mode(self):
        if self._navigation_pick.get():
            if str(self.toolbar.mode) == 'pan/zoom':
                self.toolbar.pan()
            elif str(self.toolbar.mode) == 'zoom rect':
                self.toolbar.zoom()
        self.refresh_navigation()

    def refresh_navigation(self):
        mode = str(self.toolbar.mode)
        self.navigation_buttons['Pan'].configure(style='Active.TButton' if mode == 'pan/zoom' else 'TButton')
        self.navigation_buttons['Zoom'].configure(style='Active.TButton' if mode == 'zoom rect' else 'TButton')
        self.navigation_hint.set('Select stars: click to add/remove' if self._navigation_pick.get() else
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
            for data, artists in self.display_groups():
                finite = data.compressed()
                if not finite.size:
                    raise ValueError('The displayed stack contains no finite pixels.')
                groups.append((artists, np.percentile(finite, [low, high])))
            self._display_levels = groups
            self._display_percentiles = (low, high)
            self.levels = groups[0][1]
            self.update_display()
        except ValueError as exc:
            messagebox.showerror('Check display levels', str(exc), parent=self.root)

    def update_display(self, _=None):
        if not self.artists or not hasattr(self, 'levels'):
            return
        from astropy.visualization import ImageNormalize, LinearStretch, LogStretch, AsinhStretch, SqrtStretch
        stretches = {'Linear': LinearStretch, 'Log': LogStretch, 'Asinh': AsinhStretch, 'Sqrt': SqrtStretch}
        for artists, (low, high) in self._display_levels:
            width = max(high-low, max(abs(low), 1)*1e-8)
            centre = (low+high)/2 - self.brightness.get()*width
            half = width/(2*self.contrast.get())
            norm = ImageNormalize(vmin=centre-half, vmax=centre+half,
                                  stretch=stretches[self.stretch.get()](), clip=True)
            for artist in artists:
                artist.set_norm(norm)
                artist.set_cmap(self.palette.get())
                if hasattr(self, 'theme') and self.theme.enabled:
                    # Restore the latest palette when leaving observation mode.
                    self.theme.artists.setdefault(artist, {})['cmap'] = artist.get_cmap()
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

