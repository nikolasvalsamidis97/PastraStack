"""Embedded, read-only filesystem navigation. Listing runs off the Tk thread."""

from pathlib import Path
import threading
import tkinter as tk
from tkinter import ttk

FITS_SUFFIXES = {'.fits', '.fit', '.fts'}


def list_directory(directory):
    rows = []
    for path in Path(directory).iterdir():
        if path.name.startswith('.'):
            continue
        try:
            is_dir = path.is_dir()
            if is_dir or path.suffix.lower() in FITS_SUFFIXES:
                result = is_dir and ((path/'batch.json').is_file() or
                                     (path/'data/processing.json').is_file())
                rows.append((str(path), 'Result' if result else 'Folder' if is_dir else 'FITS'))
        except OSError:
            continue
    return sorted(rows, key=lambda row: (row[1] == 'FITS', Path(row[0]).name.casefold()))


class FileBrowser(ttk.Frame):
    def __init__(self, parent, app):
        super().__init__(parent, padding=(0, 0, 10, 0))
        self.app = app
        self.directory = Path(app.history.start('browser'))
        self.back = []
        self.generation = 0
        self.active_path = ''
        self.columnconfigure(0, weight=1)
        self.rowconfigure(3, weight=1)
        ttk.Label(self, text='Files', style='Header.TLabel').grid(row=0, column=0, sticky='w')
        self.location = tk.StringVar(value=str(self.directory))
        field = ttk.Entry(self, textvariable=self.location)
        field.grid(row=1, column=0, sticky='ew', pady=6)
        field.bind('<Return>', lambda _: self.navigate(self.location.get()))
        nav = ttk.Frame(self)
        nav.grid(row=2, column=0, sticky='ew')
        for label, command in [('Back', self.go_back), ('Up', lambda: self.navigate(self.directory.parent)),
                               ('Home', lambda: self.navigate(Path.home())), ('Refresh', lambda: self.navigate(self.directory, remember=False))]:
            ttk.Button(nav, text=label, command=command, padding=2, width=7).pack(side='left')
        listing = ttk.Frame(self)
        listing.grid(row=3, column=0, sticky='nsew', pady=6)
        listing.columnconfigure(0, weight=1)
        listing.rowconfigure(0, weight=1)
        self.tree = ttk.Treeview(listing, columns=('kind',), selectmode='extended')
        self.tree.heading('#0', text='Name')
        self.tree.heading('kind', text='Type')
        self.tree.column('#0', width=165, minwidth=80)
        self.tree.column('kind', width=55, stretch=False)
        self.tree.grid(row=0, column=0, sticky='nsew')
        scroll = ttk.Scrollbar(listing, command=self.tree.yview)
        scroll.grid(row=0, column=1, sticky='ns')
        self.tree.configure(yscrollcommand=scroll.set)
        self.tree.tag_configure('active', foreground='#2264b4')
        self.tree.bind('<Double-1>', self.activate)
        self.tree.bind('<Return>', self.activate)
        actions = ttk.Frame(self)
        actions.grid(row=4, column=0, sticky='ew')
        ttk.Button(actions, text='Use as input', command=self.use_input, padding=4).pack(fill='x', pady=2)
        app.open_button = ttk.Button(actions, text='Open result', command=self.open_result, padding=4)
        app.open_button.pack(fill='x', pady=2)
        ttk.Label(actions, text='Save results to', style='Small.TLabel').pack(anchor='w', pady=(6, 2))
        from .gui import entry
        app.output = tk.StringVar()
        app.output_entry = entry(actions, textvariable=app.output, width=20)
        app.output_entry.pack(fill='x', ipady=4)
        self.default_output = ''
        self.setting_output = False
        self.save_here = tk.BooleanVar(value=False)
        self.save_here_check = ttk.Checkbutton(actions, text='Save here', variable=self.save_here,
                                              command=self.toggle_save_here)
        self.save_here_check.pack(anchor='w', pady=4)
        app.output.trace_add('write', self.output_edited)
        self.message = tk.StringVar(value='Folders, FITS files and saved results')
        ttk.Label(self, textvariable=self.message, wraplength=230, style='Small.TLabel').grid(row=5, column=0, sticky='ew', pady=6)
        app.watch_button = ttk.Button(self, text='Watch selected folder', command=app.toggle_watch)
        app.watch_button.grid(row=6, column=0, sticky='ew', pady=(4, 0))
        app.watch_status = tk.StringVar(value='New cubes only · 20 seconds stable · automatic reference')
        ttk.Label(self, textvariable=app.watch_status, wraplength=230, style='Small.TLabel').grid(
            row=7, column=0, sticky='ew', pady=4)
        self.navigate(self.directory, remember=False)

    def navigate(self, path, *, remember=True):
        path = Path(path).expanduser().resolve()
        if remember and path != self.directory:
            self.back.append(self.directory)
        self.directory = path
        self.location.set(str(path))
        self.generation += 1
        generation = self.generation
        self.message.set('Reading folder…')
        self.tree.delete(*self.tree.get_children())
        def read():
            try:
                payload = (generation, list_directory(path), None)
            except OSError as exc:
                payload = (generation, [], str(exc))
            self.app.events.put(('browser', payload))
        threading.Thread(target=read, daemon=True).start()

    def display(self, payload):
        generation, rows, error = payload
        if generation != self.generation:
            return
        for path, kind in rows:
            self.tree.insert('', 'end', iid=path, text=Path(path).name, values=(kind,))
        self.message.set(error or f'{len(rows)} folders / FITS files · double-click to open')
        if not error:
            self.app.history.remember('browser', self.directory)
        self.highlight(self.active_path)

    def go_back(self):
        if self.back:
            self.navigate(self.back.pop(), remember=False)

    def chosen(self):
        return [Path(p) for p in self.tree.selection()]

    def activate(self, _=None):
        paths = self.chosen()
        if len(paths) == 1 and paths[0].is_dir():
            self.navigate(paths[0])
        else:
            self.use_input()

    def use_input(self):
        if self.app.busy or self.app.watching:
            self.message.set('Stop watching / wait for processing before changing the input.')
            return
        paths = self.chosen() or [self.directory]
        if len(paths) > 1 and any(p.is_dir() for p in paths):
            self.message.set('Choose one folder, or select FITS files only.')
            return
        self.app.set_source(str(paths[0]) if len(paths) == 1 else list(map(str, paths)))

    def open_result(self):
        if not self.app.busy and not self.app.watching:
            path = next(iter(self.chosen()), self.directory)
            self.app.start_job({'action': 'open', 'path': str(path), 'groups': self.app.groups.get()})

    def set_output(self, path):
        self.setting_output = True
        try:
            self.app.output.set(str(path))
        finally:
            self.setting_output = False

    def set_default_output(self, path):
        self.default_output = str(path)
        if not self.save_here.get():
            self.set_output(path)

    def output_edited(self, *_):
        # Typing a destination is an explicit override too.
        if not self.setting_output:
            self.save_here.set(True)

    def toggle_save_here(self):
        if self.save_here.get():
            self.use_output()
        else:
            self.set_output(self.default_output)

    def use_output(self):
        from datetime import datetime
        if self.app.busy or self.app.watching:
            return
        path = next(iter(self.chosen()), self.directory)
        if not path.is_dir():
            path = path.parent
        self.set_output(path / ('pastrastack_'+datetime.now().strftime('%Y%m%d_%H%M%S')))
        self.app.history.remember('output', path)

    def highlight(self, path):
        path = str(Path(path).expanduser().resolve()) if path else ''
        self.active_path = path
        for item in self.tree.get_children():
            self.tree.item(item, tags=('active',) if item == path else ())
        if self.tree.exists(path):
            self.tree.see(path)
