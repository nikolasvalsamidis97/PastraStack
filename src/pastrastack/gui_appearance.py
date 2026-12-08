"""Persisted presentation preferences, independent of scientific settings."""
import re
import tkinter as tk
from tkinter import ttk, colorchooser, messagebox

DEFAULTS = dict(background='#171b22', panels='#222832', fields='#181e27', font_size=13)


def appearance_values(values):
    result = DEFAULTS.copy()
    for key in ('background', 'panels', 'fields'):
        value = values.get(key)
        if isinstance(value, str) and re.fullmatch(r'#[0-9a-fA-F]{6}', value):
            result[key] = value.lower()
    try:
        size = int(values.get('font_size', 13))
        if 11 <= size <= 18:
            result['font_size'] = size
    except (TypeError, ValueError):
        pass
    return result


def saved_appearance(locations):
    return appearance_values({key: locations.get('ui_'+key) for key in DEFAULTS})


class AppearanceSettings:
    def __init__(self, app):
        self.app = app
        self.window = None

    def open(self):
        if self.window is not None and self.window.winfo_exists():
            self.window.lift()
            return
        from .gui import entry
        from .gui_shell import Card
        self.window = window = tk.Toplevel(self.app.root)
        window.title('PastraStack settings')
        window.transient(self.app.root)
        window.resizable(False, False)
        card = Card(window, padding=24)
        card.pack(fill='both', expand=True, padx=24, pady=24)
        ttk.Label(card, text='Appearance', style='Section.TLabel').grid(row=0, column=0, columnspan=3, sticky='w', pady=(0, 16))
        self.values = {key: tk.StringVar(window, value=value) for key, value in self.app.theme.appearance.items()}
        for row, (key, label) in enumerate((('background', 'Outer background'), ('panels', 'Panel interiors'),
                                            ('fields', 'Text fields and lists')), 1):
            ttk.Label(card, text=label).grid(row=row, column=0, sticky='w', padx=(0, 16), pady=8)
            entry(card, textvariable=self.values[key], width=10).grid(row=row, column=1, padx=(0, 8))
            ttk.Button(card, text='Choose colour…', command=lambda key=key: self.choose(key)).grid(row=row, column=2)
        ttk.Label(card, text='Font size').grid(row=4, column=0, sticky='w', pady=8)
        ttk.Combobox(card, textvariable=self.values['font_size'], values=list(range(11, 19)),
                     state='readonly', width=8).grid(row=4, column=1, sticky='ew')
        ttk.Label(card, text='Colours apply to the normal workspace. Observation mode stays red.',
                  style='Small.TLabel', wraplength=430).grid(row=5, column=0, columnspan=3, sticky='w', pady=16)
        actions = ttk.Frame(card)
        actions.grid(row=6, column=0, columnspan=3, sticky='ew')
        ttk.Button(actions, text='Restore defaults', command=self.defaults).pack(side='left')
        ttk.Button(actions, text='Apply', command=self.apply, style='Primary.TButton').pack(side='right', padx=(8, 0))
        ttk.Button(actions, text='Close', command=window.destroy).pack(side='right')
        self.app.theme.apply_widgets(window)

    def choose(self, key):
        current = appearance_values({key: self.values[key].get()})[key]
        colour = colorchooser.askcolor(current, parent=self.window, title='Choose '+key)[1]
        if colour:
            self.values[key].set(colour)

    def defaults(self):
        for key, value in DEFAULTS.items():
            self.values[key].set(value)

    def apply(self):
        raw = {key: variable.get().strip() for key, variable in self.values.items()}
        if any(not re.fullmatch(r'#[0-9a-fA-F]{6}', raw[key]) for key in ('background', 'panels', 'fields')):
            messagebox.showerror('Check colours', 'Use a colour picker or a six-digit hex colour, such as #222832.', parent=self.window)
            return
        values = appearance_values(raw)
        self.app.theme.customize(values)
        self.app.shell.refresh_navigation()
        self.app.theme_plots()
        for key, value in values.items():
            self.app.history.locations['ui_'+key] = str(value)
        self.app.history.save()
