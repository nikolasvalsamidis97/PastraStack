"""Reversible display-only observation theme for the Tk workbench."""

import tkinter as tk
from tkinter import ttk
from weakref import WeakKeyDictionary

RED = dict(bg='#100202', field='#200606', fg='#d56b6b', muted='#a94d4d',
           border='#602020', active='#421010', selected='#6e2020', disabled='#6f3434')


class ObservationTheme:
    def __init__(self, root):
        self.root = root
        self.enabled = False
        self.style = ttk.Style(root)
        self.normal_theme = self.style.theme_use()
        self.red_theme = f'pastrastack_observation_{id(self)}'
        self.widgets, self.artists = WeakKeyDictionary(), WeakKeyDictionary()
        from matplotlib.colors import LinearSegmentedColormap
        self.cmap = LinearSegmentedColormap.from_list('pastrastack_observation', ['#000000', '#d53b3b'])
        self._switch_images = []
        for selected in (False, True):
            image = tk.PhotoImage(master=root, width=36, height=20)
            for y in range(20):
                for x in range(36):
                    # Pill track and a sliding circular thumb, drawn without an asset dependency.
                    centre = min(26, max(9, x))
                    if (x-centre)**2+(y-9.5)**2 <= 9**2:
                        image.put('#692020' if selected else '#586575', (x, y))
                    if (x-(26 if selected else 9))**2+(y-9.5)**2 <= 6.5**2:
                        image.put('#e47474' if selected else '#e6ecf3', (x, y))
            self._switch_images.append(image)
        element = 'ObservationSwitch.indicator'
        if element not in self.style.element_names():
            self.style.element_create(element, 'image', self._switch_images[0],
                                      ('selected', self._switch_images[1]))
        self.style.layout('ObservationSwitch.TCheckbutton', [
            ('Checkbutton.padding', {'sticky': 'nswe', 'children': [
                (element, {'side': 'right', 'sticky': ''}),
                ('Checkbutton.focus', {'side': 'left', 'sticky': 'w', 'children': [
                    ('Checkbutton.label', {'sticky': 'nswe'})]})]})])
        self.style.configure('ObservationSwitch.TCheckbutton', padding=(8, 4))
        # A separate child theme preserves absent/inherited options in the normal
        # theme. Setting them to '' on restoration is not equivalent to inheritance
        # in ttk and can leave controls blank or shrink their requested dimensions.
        # ttk inherits element layouts from the parent, but not its style settings.
        # Copy the normal defaults so fonts, padding and control sizes stay intact.
        names = ('.', 'TFrame', 'TLabel', 'TLabelframe', 'TLabelframe.Label', 'TButton',
                 'TCheckbutton', 'TEntry', 'TCombobox', 'Treeview', 'Treeview.Heading',
                 'TNotebook', 'TNotebook.Tab', 'TPanedwindow', 'Horizontal.TPanedwindow',
                 'TScrollbar', 'Horizontal.TScrollbar', 'Vertical.TScrollbar',
                 'TScale', 'Horizontal.TScale', 'Vertical.TScale',
                 'TProgressbar', 'Horizontal.TProgressbar', 'Primary.TButton',
                 'Active.TButton', 'Small.TLabel', 'Header.TLabel', 'ObservationSwitch.TCheckbutton')
        settings = {name: {'configure': self.style.configure(name) or {}, 'map': self.style.map(name)}
                    for name in names}
        self.style.theme_create(self.red_theme, parent=self.normal_theme, settings=settings)

    def configure(self, name, **options):
        self.style.configure(name, **options)

    def map(self, name, **options):
        self.style.map(name, **options)

    def apply(self, enabled):
        self.enabled = bool(enabled)
        self.root.observation_colors = RED if enabled else None
        self.style.theme_use(self.red_theme if enabled else self.normal_theme)
        if enabled:
            p = RED
            self.configure('.', background=p['bg'], foreground=p['fg'],
                           bordercolor=p['border'], lightcolor=p['border'], darkcolor=p['border'],
                           troughcolor=p['field'], selectbackground=p['selected'], selectforeground=p['fg'],
                           focuscolor=p['fg'])
            for name in ('TFrame', 'TLabel', 'TLabelframe', 'TLabelframe.Label',
                         'TCheckbutton', 'TNotebook', 'TPanedwindow'):
                self.configure(name, background=p['bg'], foreground=p['fg'])
            self.configure('Small.TLabel', foreground=p['muted'])
            self.configure('TCheckbutton', upperbordercolor=p['border'], lowerbordercolor=p['border'])
            self.map('TCheckbutton', background=[('active', p['active'])],
                     foreground=[('disabled', p['disabled'])],
                     indicatorbackground=[('selected', p['selected']), ('!selected', p['field'])],
                     indicatorforeground=[('selected', p['fg'])])
            for name in ('TButton', 'Primary.TButton', 'Active.TButton', 'Treeview.Heading',
                         'TNotebook.Tab', 'Horizontal.TScrollbar', 'Vertical.TScrollbar',
                         'Horizontal.TScale', 'Vertical.TScale'):
                self.configure(name, background=p['field'], foreground=p['fg'], arrowcolor=p['fg'])
                self.map(name, background=[('disabled', p['bg']), ('pressed', p['selected']),
                                          ('selected', p['selected']), ('active', p['active'])],
                         foreground=[('disabled', p['disabled']), ('!disabled', p['fg'])])
                for key in ('lightcolor', 'darkcolor', 'bordercolor'):
                    self.map(name, **{key: [('disabled', p['border']), ('!disabled', p['border'])]})
            for name in ('Primary.TButton', 'Active.TButton'):
                self.configure(name, background=p['selected'])
            for name in ('TEntry', 'TCombobox', 'Treeview'):
                self.configure(name, background=p['field'], fieldbackground=p['field'], foreground=p['fg'],
                               arrowcolor=p['fg'], insertcolor=p['fg'])
                self.map(name, fieldbackground=[('disabled', p['bg']), ('readonly', p['field'])],
                         background=[('selected', p['selected'])],
                         foreground=[('disabled', p['disabled']), ('selected', p['fg']), ('readonly', p['fg'])],
                         selectbackground=[('!disabled', p['selected'])], selectforeground=[('!disabled', p['fg'])])
            self.configure('Horizontal.TProgressbar', background=p['selected'], troughcolor=p['field'])
        self.apply_widgets(self.root)

    def apply_widgets(self, widget):
        tip = getattr(widget, 'help_tip', None)
        if tip:
            tip.hide()
        if self.enabled:
            p = RED
            options = {}
            if isinstance(widget, ttk.Widget):
                pass  # Themed entries inherit from tk.Entry but use ttk style options.
            elif isinstance(widget, (tk.Tk, tk.Toplevel, tk.Canvas, tk.Frame)):
                options = dict(background=p['bg'])
            elif isinstance(widget, (tk.Entry, tk.Text, tk.Listbox)):
                options = dict(background=p['field'], foreground=p['fg'],
                               selectbackground=p['selected'], selectforeground=p['fg'],
                               highlightbackground=p['border'], highlightcolor=p['fg'])
                if isinstance(widget, (tk.Entry, tk.Text)):
                    options['insertbackground'] = p['fg']
                if isinstance(widget, tk.Entry):
                    options.update(disabledbackground=p['bg'], disabledforeground=p['disabled'])
            if options:
                saved = self.widgets.setdefault(widget, {})
                for key in options:
                    saved.setdefault(key, widget.cget(key))
                widget.configure(**options)
        elif widget in self.widgets:
            widget.configure(**self.widgets.pop(widget))
        if isinstance(widget, ttk.Combobox):
            # The popdown's listbox is created outside the ordinary widget children.
            popdown = widget.tk.call('ttk::combobox::PopdownWindow', str(widget))
            widget.tk.call(str(popdown)+'.f.l', 'configure',
                           '-background', RED['field'] if self.enabled else 'white',
                           '-foreground', RED['fg'] if self.enabled else 'black',
                           '-selectbackground', RED['selected'] if self.enabled else '#2563b9',
                           '-selectforeground', RED['fg'] if self.enabled else 'white')
        if isinstance(widget, ttk.Treeview):
            widget.tag_configure('active', foreground=RED['fg'] if self.enabled else '#2264b4')
        for child in list(widget.winfo_children()):
            if child.winfo_exists():
                self.apply_widgets(child)

    def figure(self, figure):
        from matplotlib.collections import Collection
        from matplotlib.image import AxesImage
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        from matplotlib.text import Text
        from matplotlib.colors import to_rgba_array
        import numpy as np

        def red(colors):
            values = to_rgba_array(colors).copy()
            if values.size:
                level = np.clip(values[:, :3] @ [.2126, .7152, .0722], 0, 1)
                values[:, 0] = .45+.45*level
                values[:, 1] = values[:, 2] = .08+.15*level
            return values

        def change(artist, prop, value):
            saved = self.artists.setdefault(artist, {})
            if prop not in saved:
                saved[prop] = getattr(artist, 'get_'+prop)()
            getattr(artist, 'set_'+prop)(value)

        for artist in figure.findobj():
            if not self.enabled:
                for prop, value in self.artists.pop(artist, {}).items():
                    getattr(artist, 'set_'+prop)(value)
                continue
            if isinstance(artist, Text):
                change(artist, 'color', RED['fg'])
            elif isinstance(artist, AxesImage):
                change(artist, 'cmap', self.cmap)
            elif isinstance(artist, Line2D):
                # Preserve the original color when repeatedly styling an existing plot.
                # Auto marker colors follow line color: capture them BEFORE
                # changing the line, otherwise switching back leaves red markers.
                originals = {prop: self.artists.get(artist, {}).get(prop, getattr(artist, 'get_'+prop)())
                             for prop in ('color', 'markerfacecolor', 'markeredgecolor')}
                original = originals['color']
                change(artist, 'color', red(original)[0])
                for prop in ('markerfacecolor', 'markeredgecolor'):
                    original = originals[prop]
                    if not isinstance(original, str) or original != 'auto':
                        colors = red(original)
                        if len(colors):
                            self.artists.setdefault(artist, {}).setdefault(prop, original)
                            change(artist, prop, colors[0])
            elif isinstance(artist, (Patch, Collection)):
                if isinstance(artist, Collection) and artist.get_array() is not None:
                    change(artist, 'cmap', self.cmap)
                for prop in ('facecolor', 'edgecolor'):
                    original = self.artists.get(artist, {}).get(prop, getattr(artist, 'get_'+prop)())
                    colors = red(original)
                    change(artist, prop, colors[0] if isinstance(artist, Patch) else colors)
        if self.enabled:
            change(figure.patch, 'facecolor', RED['bg'])
            for ax in figure.axes:
                change(ax.patch, 'facecolor', RED['bg'])
                if ax.get_legend():
                    change(ax.get_legend().get_frame(), 'facecolor', RED['field'])
        for ax in figure.axes:
            # Applies to new ticks too when zooming or panning after the switch.
            ax.tick_params(colors=RED['fg'] if self.enabled else 'black', which='both')
