"""Embedded, read-only filesystem navigation. Listing runs off the Tk thread."""

from pathlib import Path
import threading
import tkinter as tk
from tkinter import filedialog, ttk

from .gui_tooltips import help_tip
from .gui_shell import Card

INPUT_SUFFIXES = {'.fits', '.fit', '.fts', '.ser'}


def list_directory(directory):
    rows = []
    for path in Path(directory).iterdir():
        if path.name.startswith('.'):
            continue
        try:
            is_dir = path.is_dir()
            if is_dir or path.suffix.lower() in INPUT_SUFFIXES:
                result = is_dir and ((path/'batch.json').is_file() or
                                     (path/'data/processing.json').is_file())
                rows.append((str(path), 'Result' if result else 'Folder' if is_dir else 'SER' if path.suffix.lower() == '.ser' else 'FITS'))
        except OSError:
            continue
    return sorted(rows, key=lambda row: (row[1] in ('FITS', 'SER'), Path(row[0]).name.casefold()))


class FileBrowser(Card):
    def __init__(self, parent, app):
        super().__init__(parent, padding=16)
        self.app = app
        self.directory = Path(app.history.start('browser'))
        self.back = []
        self.generation = 0
        self.loaded_folders = set()
        self.pending_folders = set()
        self.active_path = ''
        self.columnconfigure(0, weight=1)
        self.rowconfigure(3, weight=1)
        ttk.Label(self, text='Files', style='Section.TLabel').grid(row=0, column=0, sticky='w')
        self.location = tk.StringVar(value=str(self.directory))
        working = ttk.Frame(self)
        working.grid(row=1, column=0, sticky='ew', pady=6)
        self.choose_folder_button = ttk.Button(working, text='Choose working folder…',
                                               command=self.choose_working_folder)
        self.choose_folder_button.pack(fill='x')
        self.working_folder = tk.StringVar()
        help_tip(ttk.Label(working, textvariable=self.working_folder, style='Small.TLabel',
                           wraplength=220), self.location.get).pack(anchor='w', pady=(4, 0))
        nav = ttk.Frame(self)
        nav.grid(row=2, column=0, sticky='ew')
        for column, (label, command) in enumerate([('Back', self.go_back), ('Up', lambda: self.navigate(self.directory.parent)),
                               ('Home', lambda: self.navigate(Path.home())), ('Refresh', lambda: self.navigate(self.directory, remember=False))]):
            nav.columnconfigure(column,weight=1,uniform='browser_nav')
            ttk.Button(nav,text=label,command=command,padding=(3,5),width=1).grid(row=0,column=column,sticky='ew',padx=1)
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
        # Tk 9 supplies the opened item in virtual-event data and no longer
        # moves row focus when an arrow is clicked. Tk 8 sets focus instead.
        # tkinter.Event does not expose %d on our supported Python versions.
        opened = self.tree.register(lambda item: self.expand_folder(item=item or self.tree.focus()))
        self.tree.bind('<<TreeviewOpen>>', opened+' %d')
        actions = ttk.Frame(self)
        actions.grid(row=4, column=0, sticky='ew')
        ttk.Button(actions, text='Use as input', command=self.use_input, padding=4).pack(fill='x', pady=2)
        app.open_button = ttk.Button(actions, text='Open result', command=self.open_result, padding=4)
        app.open_button.pack(fill='x', pady=2)
        app.output = tk.StringVar()
        self.default_output = ''
        self.default_parent = None
        self.setting_output = False
        self.custom_output_used = False
        self.save_here = tk.BooleanVar(value=True)
        self.save_here_check = help_tip(ttk.Checkbutton(actions, text='Save here', variable=self.save_here,
                                              command=self.toggle_save_here),
            lambda: 'Checked: save inside the selected input folder, or alongside a selected FITS/SER file. Uncheck to choose another destination. The result name is editable in either mode.\n'+self.default_output)
        self.save_here_check.pack(anchor='w', pady=4)
        self.result_name = tk.StringVar(value='PastraStack_results')
        self.output_selector = FolderSelector(actions, app, self.apply_output, self.result_name)
        self.result_name_label = ttk.Label(actions, text='Result name', style='Small.TLabel')
        self.result_name_label.pack(anchor='w', pady=(4, 2))
        from .gui import entry
        self.result_name_entry = help_tip(entry(actions, textvariable=self.result_name, width=20),
            'Name of the results folder, editable with Save here on or off. With Save here, observations are collected inside this folder; repeated results get numbered copies.')
        self.result_name_entry.pack(fill='x', ipady=3, pady=(0, 4))
        app.output.trace_add('write', self.output_edited)
        self.message = tk.StringVar(value='Folders, FITS/SER files and saved results')
        help_tip(self.tree, lambda: self.message.get())
        help_tip(app.open_button, 'Open the selected saved result folder, or the displayed folder when nothing is selected.')
        app.watch_button = help_tip(ttk.Button(self, text='Watch selected folder', command=app.toggle_watch),
            lambda: app.watch_status.get()+'\nWatch newly arriving science cubes. Each file must be complete and stable for 20 seconds. Existing files are ignored.')
        app.watch_button.grid(row=6, column=0, sticky='ew', pady=(4, 0))
        app.watch_status = tk.StringVar(value='New cubes only · automatic reference')
        self.navigate(self.directory, remember=False)

    def choose_working_folder(self):
        initial = self.directory if self.directory.is_dir() else self.app.history.start('browser')
        path = filedialog.askdirectory(parent=self.app.root, title='Choose working folder',
                                       initialdir=str(initial), mustexist=True)
        if path:
            self.navigate(path)

    def navigate(self, path, *, remember=True):
        path = Path(path).expanduser().resolve()
        if remember and path != self.directory:
            self.back.append(self.directory)
        self.directory = path
        self.location.set(str(path))
        self.working_folder.set('Working folder: '+(path.name or str(path)))
        self.generation += 1
        generation = self.generation
        self.message.set('Reading folder…')
        self.loaded_folders.clear()
        self.pending_folders.clear()
        self.tree.delete(*self.tree.get_children())
        def read():
            try:
                payload = (generation, list_directory(path), None)
            except OSError as exc:
                payload = (generation, [], str(exc))
            self.app.events.put(('browser', payload))
        threading.Thread(target=read, daemon=True).start()

    def display(self, payload):
        generation, rows, error, *branch = payload
        if generation != self.generation:
            return
        parent = branch[0] if branch else ''
        if parent:
            self.pending_folders.discard(parent)
            if not self.tree.exists(parent):
                return
            if error:
                self.app.status.set('Cannot read input folder: '+error)
                return
            self.tree.delete(*self.tree.get_children(parent))
            self.loaded_folders.add(parent)
        for path, kind in rows:
            self.tree.insert(parent, 'end', iid=path, text=Path(path).name, values=(kind,))
            if kind in ('Folder', 'Result'):
                # Lazy placeholder supplies the disclosure arrow without
                # reading every subdirectory on the main UI thread.
                self.tree.insert(path, 'end', text='Loading…', tags=('placeholder',))
        self.message.set(error or 'Double-click folders to expand or collapse; double-click FITS/SER files to use as input.')
        if not error and not parent:
            self.app.history.remember('browser', self.directory)
        elif error:
            self.app.status.set('Cannot read input folder: '+error)
        self.highlight(self.active_path)

    def go_back(self):
        if self.back:
            self.navigate(self.back.pop(), remember=False)

    def chosen(self):
        return [Path(p) for p in self.tree.selection() if 'placeholder' not in self.tree.item(p, 'tags')]

    def expand_folder(self, _=None, *, item=None):
        item = item or self.tree.focus()
        if (not item or not self.tree.exists(item) or item in self.loaded_folders
                or item in self.pending_folders or not self.tree.item(item, 'values')
                or self.tree.item(item, 'values')[0] in ('FITS', 'SER')):
            return
        self.pending_folders.add(item)
        generation = self.generation
        def read():
            try:
                rows, error = list_directory(item), None
            except OSError as exc:
                rows, error = [], str(exc)
            self.app.events.put(('browser', (generation, rows, error, item)))
        threading.Thread(target=read, daemon=True).start()

    def activate(self, event=None):
        if event is not None and getattr(event, 'num', None) == 1:
            item = self.tree.identify_row(event.y)
            if not item or 'placeholder' in self.tree.item(item, 'tags'):
                return 'break'
            # The first click on an arrow already toggled it via Tk's binding.
            if 'indicator' in self.tree.identify_element(event.x, event.y):
                return 'break'
            self.tree.selection_set(item)
            self.tree.focus(item)
        paths = self.chosen()
        if len(paths) == 1 and paths[0].is_dir():
            item = str(paths[0])
            opening = not self.tree.item(item, 'open')
            self.tree.item(item, open=opening)
            if opening:
                self.expand_folder(item=item)
        else:
            self.use_input()
        return 'break'

    def use_input(self):
        if self.app.busy or self.app.watching:
            self.message.set('Stop watching / wait for processing before changing the input.')
            return
        paths = self.chosen() or [self.directory]
        if len(paths) > 1 and any(p.is_dir() or p.suffix.lower() == '.ser' for p in paths):
            self.message.set('Choose one recording, one folder, or a sequence of 2-D FITS files.')
            self.app.status.set(self.message.get())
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
        self.default_parent = Path(path).parent
        if self.save_here.get():
            if not self.custom_output_used:
                self.output_selector.navigate(self.default_parent)
        self.apply_output()

    def output_edited(self, *_):
        # External callers assigning a path choose an explicit destination.
        if not self.setting_output:
            self.custom_output_used = True
            self.save_here.set(False)
            if self.app.output.get():
                self.output_selector.set_destination(Path(self.app.output.get()))
            self.show_output_selector()

    def show_output_selector(self):
        self.output_selector.pack(fill='both', expand=True, pady=(0, 4), before=self.result_name_label)

    def toggle_save_here(self):
        if self.save_here.get():
            self.output_selector.pack_forget()
        else:
            self.custom_output_used = True
            self.show_output_selector()
        self.apply_output()

    def apply_output(self):
        try:
            name = validate_result_name(self.result_name.get())
            self.default_output = str(self.default_parent/name) if self.default_parent else ''
            path = self.default_output if self.save_here.get() else self.output_selector.destination()
        except ValueError:
            self.default_output = ''
            self.set_output('')
        else:
            self.set_output(path)

    def validate_output(self):
        validate_result_name(self.result_name.get())
        if not self.save_here.get():
            self.output_selector.destination()  # Explain invalid names before starting a worker.

    def set_busy(self, busy):
        self.save_here_check.configure(state='disabled' if busy else 'normal')
        self.result_name_entry.configure(state='disabled' if busy else 'normal')
        self.output_selector.set_busy(busy)

    def highlight(self, path):
        path = str(Path(path).expanduser().resolve()) if path else ''
        self.active_path = path
        def visit(parent=''):
            for item in self.tree.get_children(parent):
                if 'placeholder' not in self.tree.item(item, 'tags'):
                    self.tree.item(item, tags=('active',) if item == path else ())
                    visit(item)
        visit()
        if self.tree.exists(path):
            self.tree.see(path)


def validate_result_name(name):
    """Use a single portable directory name, never a path or a parent traversal."""
    import re
    if (not name or name.strip() != name or name in ('.', '..')
            or any(c in name for c in '/\\<>:"|?*') or any(ord(c) < 32 for c in name)
            or name.endswith(('.', ' ')) or len(name.encode('utf-8')) > 240
            or re.fullmatch(r'(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\..*)?', name, re.I)):
        raise ValueError('Enter a result folder name, without slashes or reserved filename characters.')
    return name


class FolderSelector(ttk.Frame):
    """Independent folder navigation for output; never changes the input preview."""
    def __init__(self, parent, app, changed, name):
        super().__init__(parent)
        self.app, self.changed = app, changed
        self.directory = Path(app.history.start('output')).resolve()
        self.generation = 0
        self.busy = False
        self.syncing = False
        self.columnconfigure(0, weight=1)
        ttk.Label(self, text='Save results to', style='Small.TLabel').grid(row=0, column=0, sticky='w')
        self.location = tk.StringVar(value=str(self.directory))
        self.folder_label = tk.StringVar(value=self.directory.name or str(self.directory))
        path_label = ttk.Label(self, textvariable=self.folder_label, width=28, style='Small.TLabel')
        path_label.grid(row=1, column=0, sticky='ew')
        help_tip(path_label, self.location.get)
        nav = ttk.Frame(self)
        nav.grid(row=2, column=0, sticky='ew', pady=3)
        self.buttons = []
        for label, fn in [('Up', lambda: self.navigate(self.directory.parent)),
                           ('Home', lambda: self.navigate(Path.home())),
                           ('Refresh', lambda: self.navigate(self.directory))]:
            button = ttk.Button(nav, text=label, command=fn, padding=2, width=7)
            button.pack(side='left')
            self.buttons.append(button)
        listing = ttk.Frame(self)
        listing.grid(row=3, column=0, sticky='nsew')
        listing.columnconfigure(0, weight=1)
        self.tree = ttk.Treeview(listing, show='tree', height=4, selectmode='browse')
        self.tree.column('#0', width=180, minwidth=80)
        self.tree.grid(row=0, column=0, sticky='ew')
        scroll = ttk.Scrollbar(listing, command=self.tree.yview)
        scroll.grid(row=0, column=1, sticky='ns')
        self.tree.configure(yscrollcommand=scroll.set)
        self.tree.bind('<<TreeviewSelect>>', lambda _: self.selection_changed())
        self.tree.bind('<Double-1>', self.enter_selected)
        self.tree.bind('<Return>', self.enter_selected)
        help_tip(self.tree, 'Select a destination folder. Double-click to enter it. With no selection, use the displayed folder.')
        self.name = name
        self.name.trace_add('write', lambda *_: self.selection_changed())
        self.navigate(self.directory)

    def set_destination(self, path):
        self.syncing = True
        try:
            self.name.set(path.name)
            self.navigate(path.parent)
        finally:
            self.syncing = False

    def selection_changed(self):
        if not self.syncing and not self.busy:
            self.changed()

    def navigate(self, path):
        if self.busy:
            return
        self.directory = Path(path).expanduser().resolve()
        self.location.set(str(self.directory))
        self.folder_label.set(self.directory.name or str(self.directory))
        self.generation += 1
        generation = self.generation
        directory = self.directory
        self.tree.delete(*self.tree.get_children())
        self.selection_changed()
        def read():
            try:
                rows = [(p, kind) for p, kind in list_directory(directory) if kind in ('Folder', 'Result')]
                error = None
            except OSError as exc:
                rows, error = [], str(exc)
            self.app.events.put(('output_browser', (generation, rows, error)))
        threading.Thread(target=read, daemon=True).start()

    def display(self, payload):
        generation, rows, error = payload
        if generation != self.generation:
            return
        for path, _ in rows:
            self.tree.insert('', 'end', iid=path, text=Path(path).name)
        if error:
            self.app.status.set('Cannot read output folder: '+error)

    def enter_selected(self, _=None):
        if not self.busy and self.tree.selection():
            self.navigate(self.tree.selection()[0])

    def destination(self):
        name = validate_result_name(self.name.get())
        parent = Path(next(iter(self.tree.selection()), str(self.directory)))
        if not parent.is_dir():
            raise ValueError('Choose an existing destination folder.')
        return parent/name

    def set_busy(self, busy):
        self.busy = busy
        for widget in self.buttons:
            widget.configure(state='disabled' if busy else 'normal')
        self.tree.configure(selectmode='none' if busy else 'browse')
