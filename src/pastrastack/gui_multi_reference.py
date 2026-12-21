"""Review independent reference fits without changing the single-fit workspace."""
from concurrent.futures import CancelledError
from pathlib import Path
from queue import Empty, Queue
import re
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from .multi_reference import measure_folder, review_notes, save_report, summarize


class MultiReferenceWindow:
    def __init__(self, workspace, roles):
        self.workspace = w = workspace
        self.kind = w.measurement_type.get()
        self.source = w.current_path
        self.components = [tuple(w.points[k]) for k in roles]
        self.pairs = ('B/A', 'C/A', 'C/B') if self.kind == 'Real triple' else ('B/A',)
        self.rows = []
        self.running = self.closing = False
        self.window = win = tk.Toplevel(w.root)
        win.title('Multi-reference photometry · PastraStack')
        win.transient(w.root)
        win.protocol('WM_DELETE_WINDOW', self.close)
        win.bind('<Escape>', lambda _: self.close())
        win.geometry(f'{min(1060,win.winfo_screenwidth()-60)}x{min(650,win.winfo_screenheight()-90)}')
        win.minsize(760, 540)
        win.columnconfigure(0, weight=1)
        win.rowconfigure(5, weight=1)
        body = dict(sticky='ew', padx=14)
        top = ttk.Frame(win)
        top.grid(row=0, pady=(14, 6), **body)
        ttk.Label(top, text='Multi-reference photometry', style='Header.TLabel').pack(side='left')
        self.stop_button = ttk.Button(top, text='Stop', command=self.stop)
        self.again = ttk.Button(top, text='Run again', command=lambda: self.start(self.folder))
        self.choose = ttk.Button(top, text='Choose folder…', command=self.choose_folder)
        for button in (self.stop_button, self.again, self.choose):
            button.pack(side='right', padx=3)
        self.context = ttk.Label(win, style='Small.TLabel')
        self.context.grid(row=1, **body)
        self.summary = ttk.Label(win, style='Section.TLabel')
        self.summary.grid(row=2, pady=(12, 4), **body)
        self.status = ttk.Label(win)
        self.status.grid(row=3, **body)
        self.warning = ttk.Label(win)
        self.warning.grid(row=4, pady=(4, 8), **body)
        win.bind('<Configure>', self.resize)

        table = ttk.Frame(win)
        table.grid(row=5, sticky='nsew', padx=14)
        table.columnconfigure(0, weight=1)
        table.rowconfigure(0, weight=1)
        columns = [('Reference file', 295), ('Status', 100), ('Quality', 110),
                   *((p, 108) for p in self.pairs), ('A–B (px)', 96), ('Trials', 74), ('Filter', 82)]
        self.tree = tree = ttk.Treeview(table, show='headings', height=5, selectmode='browse',
                                         columns=[c for c, _ in columns])
        for col, width in columns:
            tree.heading(col, text=col, anchor='w')
            tree.column(col, width=width, minwidth=width, stretch=col == 'Reference file')
        tree.grid(row=0, column=0, sticky='nsew')
        for axis, orient, r, c, sticky in [('y', 'vertical', 0, 1, 'ns'), ('x', 'horizontal', 1, 0, 'ew')]:
            bar = ttk.Scrollbar(table, orient=orient, command=getattr(tree, axis+'view'))
            tree.configure(**{axis+'scrollcommand':bar.set})
            bar.grid(row=r, column=c, sticky=sticky)
        tree.bind('<<TreeviewSelect>>', self.details)
        info = ttk.Frame(win)
        info.grid(row=6, pady=(8, 4), **body)
        self.description = tk.Text(info, height=5, width=1, wrap='word', relief='flat', state='disabled')
        scroll = ttk.Scrollbar(info, orient='vertical', command=self.description.yview)
        scroll.pack(side='right', fill='y')
        self.description.configure(yscrollcommand=scroll.set)
        self.description.pack(side='left', fill='both', expand=True)
        bottom = ttk.Frame(win)
        bottom.grid(row=7, pady=(6, 14), **body)
        self.toggle_button = ttk.Button(bottom, text='Exclude reference', command=self.toggle)
        self.toggle_button.pack(side='left')
        ttk.Button(bottom, text='Close', command=self.close).pack(side='right')
        self.export = ttk.Button(bottom, text='Export CSV…', style='Primary.TButton', command=self.save)
        self.export.pack(side='right', padx=8)
        w.theme.apply_widgets(win)

    def resize(self, event):
        if event.widget is self.window:
            for label in (self.summary, self.status, self.warning):
                label.configure(wraplength=max(720, event.width-32))

    def show(self):
        self.show_context()
        self.window.deiconify()
        self.window.lift()
        self.window.grab_set()

    def show_context(self):
        self.context.configure(text=f'{self.workspace.system_id.get()}   ·   Automatic fits   ·   {self.folder}')

    def choose_folder(self):
        folder = filedialog.askdirectory(parent=self.window, title='Choose a PSF reference folder',
                                         initialdir=self.folder)
        if folder:
            self.start(folder)

    def start(self, folder):
        if self.running:
            return
        w = self.workspace
        self.folder = folder
        w.app.history.remember('psf', folder)
        self.show()
        self.rows = []
        self.tree.delete(*self.tree.get_children())
        self.details()
        self.export.configure(state='disabled')
        self.summary.configure(text='Fitting each reference separately…')
        self.status.configure(text='Reading folder…')
        self.warning.configure(text='All converged fits start included. Review their quality before exporting.')
        try:
            header, scale = w.sampling_target()
            args = (folder, w.data, header.copy(), self.source, self.components, self.kind)
        except Exception as exc:
            self.summary.configure(text='Could not read the target calibration.')
            self.status.configure(text=str(exc))
            self.stop_button.configure(state='disabled')
            return
        w.cancel_event = self.cancel = threading.Event()
        self.events = events = Queue()
        options = dict(target_scale=scale, current_path=w.psf_path, current_point=w.points.get('PSF reference'),
                       cancel=self.cancel, progress=lambda i,n,name: events.put(('progress', f'{i+1} of {n}   ·   {name}')))
        self.running = True
        w.set_busy(True)
        self.again.configure(state='disabled')
        self.choose.configure(state='disabled')
        self.stop_button.configure(state='normal')

        def work():
            try:
                events.put(('done', measure_folder(*args, **options)))
            except CancelledError:
                events.put(('cancelled', ''))
            except Exception as exc:
                events.put(('error', str(exc)))

        threading.Thread(target=work, daemon=True).start()
        self.window.after(75, self.poll)

    def poll(self):
        while True:
            try:
                event, value = self.events.get_nowait()
            except Empty:
                self.window.after(75, self.poll)
                return
            if event != 'progress':
                break
            if not self.cancel.is_set():
                self.status.configure(text=value)
        self.running = False
        self.workspace.set_busy(False)
        if self.closing:
            self.discard()
            return
        self.again.configure(state='normal')
        self.choose.configure(state='normal')
        self.stop_button.configure(state='disabled')
        self.warning.configure(text='')
        if self.cancel.is_set() or event == 'cancelled':
            self.summary.configure(text='Stopped')
            self.status.configure(text='No partial measurement was saved.')
        elif event == 'error':
            self.summary.configure(text='Could not complete the measurement')
            self.status.configure(text=value)
        else:
            self.rows = sorted(value, key=lambda row: not row.included)
            for i, row in enumerate(self.rows):
                self.tree.insert('', 'end', iid=str(i), values=self.values(row))
            self.tree.selection_set('0')
            self.refresh()

    def values(self, row):
        if not row.pairs:
            return (row.path.name, 'Rejected')
        d = row.details
        return (row.path.name, 'Included' if row.included else 'Excluded', row.grade,
                *(f"{row.pairs[p]['brightness_ratio']:.6g}" for p in self.pairs),
                f"{row.pairs['B/A']['separation_pixel']:.3f}",
                f"{d['successful_trials']}/{d['attempted_trials']}", d['filter'] or 'Unknown')

    def refresh(self):
        self.show_context()
        count = sum(r.included for r in self.rows)
        failed = sum(not r.pairs for r in self.rows)
        excluded = len(self.rows)-count-failed
        lines = [f'{s.pair}   Median {s.median:.6g}     Range {s.low:.6g} – {s.high:.6g}     '
                 f'Spread {s.spread:.1%}     MAD {s.mad:.4g}' for s in summarize(self.rows)]
        self.summary.configure(text='\n'.join(lines) or 'No multi-reference median')
        self.status.configure(text=f'{count} included   ·   {excluded} excluded   ·   {failed} rejected'
                              '     |     MAD measures variation across references. Shared bias can remain.')
        self.warning.configure(text=review_notes(self.rows) or 'Check the reference stars for isolation and shared bias.')
        self.export.configure(state='normal' if count else 'disabled')
        self.details()

    def details(self, _=None):
        selected = self.tree.selection()
        row = self.rows[int(selected[0])] if selected else None
        self.toggle_button.configure(state='normal' if row and row.pairs else 'disabled',
                                     text='Include reference' if row and row.pairs and not row.included else 'Exclude reference')
        text = ''
        if row:
            text = row.path.name
            d = row.details
            if d:
                text += (f"   ·   PSF ({d['psf_x_pixel']:.1f}, {d['psf_y_pixel']:.1f})"
                         f"   ·   Sampling {d['psf_scale_ratio']:.4g} ({d['sampling_source']})"
                         f"   ·   Fit radius {d['fit_radius_pixel']} px")
            text += '\n'+row.notes
        self.description.configure(state='normal')
        self.description.delete('1.0', 'end')
        self.description.insert('1.0', text)
        self.description.configure(state='disabled')

    def toggle(self):
        key = self.tree.selection()[0]
        row = self.rows[int(key)]
        row.included = not row.included
        self.tree.item(key, values=self.values(row))
        self.refresh()

    def save(self):
        w = self.workspace
        name = re.sub(r'[^\w.-]+', '_', w.system_id.get().strip()) or Path(self.source).stem
        path = filedialog.asksaveasfilename(parent=self.window, title='Export multi-reference photometry',
            initialdir=w.app.history.start('measurements'), initialfile=name+'_multi_reference.csv',
            defaultextension='.csv', filetypes=[('CSV', '*.csv')])
        if path:
            try:
                save_report(path, self.rows, system_id=w.system_id.get(), source=self.source,
                            kind=self.kind, components=self.components)
                w.app.history.remember('measurements', Path(path).parent)
                self.context.configure(text=f'Saved {Path(path).name}   ·   {Path(path).parent}')
            except Exception as exc:
                messagebox.showerror('Cannot export measurements', str(exc), parent=self.window)

    def stop(self):
        self.cancel.set()
        self.stop_button.configure(state='disabled')
        self.status.configure(text='Stopping…')

    def close(self):
        if self.running or not self.rows:
            self.discard()
        else:
            self.window.grab_release()
            self.window.withdraw()
            self.workspace.status.set('Reopen Multi-reference photometry to review or export. Main plots and exports use the single fit.')

    def discard(self):
        if self.running:
            self.closing = True
            self.stop()
        else:
            self.workspace.multi_window = None
            self.window.destroy()
