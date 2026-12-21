"""Reference file list and on-demand comparison in one chooser."""
from datetime import datetime
from pathlib import Path
import queue
import threading
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import numpy as np

from .reference_comparison import (compare_reference, fixed_options, reference_files,
                                   reference_spread, score_comparison)
from .gui_tooltips import help_tip


class ReferenceComparisonWindow:
    def __init__(self, workspace, folder=None):
        self.workspace = w = workspace
        self.rows, self.cards, self.figures, self.canvases = [], [], [], []
        self.running = self.closing = self.mirrored = self.restart = False
        self.folder = folder
        self.source = w.current_path
        self.data_identity = w.data
        self.cache_key = None
        self.window = tk.Toplevel(w.root)
        self.window.title(f'Choose {w.target_filter or "reference"} PSF · PastraStack')
        self.window.geometry('1240x820')
        self.window.minsize(760, 500)
        self.window.protocol('WM_DELETE_WINDOW', self.close)
        self.window.columnconfigure(0, weight=1)
        self.window.rowconfigure(1, weight=1)
        self.window.bind('<Escape>', lambda _: self.close())
        sourcebar = ttk.Frame(self.window, padding=(14, 12, 14, 4))
        sourcebar.grid(row=0, column=0, sticky='ew')
        sourcebar.columnconfigure(0, weight=1)
        self.location = ttk.Label(sourcebar, style='Section.TLabel')
        self.location.grid(row=0, column=0, sticky='w')
        help_tip(self.location, lambda: str(self.folder or 'Choose the folder containing your references.'))
        self.folder_button = ttk.Button(sourcebar, text='Choose folder…', command=self.choose_folder)
        self.folder_button.grid(row=0, column=1, padx=6)
        self.file_button = ttk.Button(sourcebar, text='Open one file…', command=self.open_file)
        self.file_button.grid(row=0, column=2)
        self.tabs = ttk.Notebook(self.window)
        self.tabs.grid(row=1, column=0, sticky='nsew', padx=8, pady=6)
        self.list_tab = ttk.Frame(self.tabs, padding=8)
        self.compare_tab = ttk.Frame(self.tabs)
        self.tabs.add(self.list_tab, text='Reference files')
        self.tabs.add(self.compare_tab, text='Comparison')
        self.build_list()
        self.compare_tab.columnconfigure(0, weight=1)
        self.compare_tab.rowconfigure(2, weight=1)
        top = ttk.Frame(self.compare_tab, padding=10)
        top.grid(row=0, column=0, sticky='ew')
        top.columnconfigure(0, weight=1)
        self.status = tk.StringVar()
        ttk.Label(top, textvariable=self.status, wraplength=420).grid(row=0, column=0, sticky='w')
        self.stop_button = ttk.Button(top, text='Stop comparison', command=self.stop, state='disabled')
        self.stop_button.grid(row=0, column=1, padx=8)
        self.columns = tk.IntVar(value=3)
        columns = ttk.Combobox(top, textvariable=self.columns, values=(2,3,4), state='readonly', width=3)
        columns.grid(row=0,column=3)
        ttk.Label(top,text='Columns').grid(row=0,column=2,padx=(12,4))
        columns.bind('<<ComboboxSelected>>', lambda _:self.layout())
        self.summary = tk.StringVar(value='Choose a reference folder to compare its files.')
        ttk.Label(top, textvariable=self.summary, wraplength=680).grid(
            row=1, column=0, columnspan=4, sticky='w', pady=(6, 0))
        self.detail = tk.StringVar()
        ttk.Label(self.compare_tab, padding=(10,0,10,8), wraplength=680, textvariable=self.detail).grid(
            row=1, column=0, sticky='ew')
        body = ttk.Frame(self.compare_tab)
        body.grid(row=2,column=0,sticky='nsew')
        body.columnconfigure(0,weight=1); body.rowconfigure(0,weight=1)
        self.scroll = tk.Canvas(body,highlightthickness=0,yscrollincrement=25)
        self.scroll.grid(row=0,column=0,sticky='nsew')
        scrollbar = ttk.Scrollbar(body,orient='vertical',command=self.scroll.yview)
        scrollbar.grid(row=0,column=1,sticky='ns')
        self.scroll.configure(yscrollcommand=scrollbar.set)
        self.grid = ttk.Frame(self.scroll,padding=6)
        self.grid_id = self.scroll.create_window(0,0,window=self.grid,anchor='nw')
        self.grid.bind('<Configure>', lambda _:self.scroll.configure(scrollregion=self.scroll.bbox('all')))
        self.scroll.bind('<Configure>', lambda e:self.scroll.itemconfigure(self.grid_id,width=e.width))
        self.window.bind('<MouseWheel>', self.scroll_comparison)
        footer = ttk.Frame(self.window, padding=(14, 0, 14, 12))
        footer.grid(row=2, column=0, sticky='ew')
        footer.columnconfigure(0, weight=1)
        ttk.Button(footer, text='Close', command=self.close).grid(row=0, column=0, sticky='w')
        self.mirror_button = ttk.Button(footer, text='Mirror: off', command=self.toggle_mirror)
        self.open_button = ttk.Button(footer, text='Open selected file', command=self.open_selected,
                                      style='Primary.TButton', state='disabled')
        self.open_button.grid(row=0, column=1, sticky='e')
        self.refresh_files()
        self.tabs.bind('<<NotebookTabChanged>>', self.tab_changed)
        self.apply_theme()

    def build_list(self):
        page = self.list_tab
        page.columnconfigure(0, weight=1)
        page.rowconfigure(1, weight=1)
        self.list_status = tk.StringVar()
        ttk.Label(page, textvariable=self.list_status, wraplength=680).grid(
            row=0, column=0, sticky='w', pady=(0, 10))
        self.files = ttk.Treeview(page, columns=('file', 'modified', 'size', 'state'),
                                  show='headings', selectmode='browse')
        for key, title, width in [('file','Reference file',420), ('modified','Modified',165),
                                  ('size','Size',95), ('state','',85)]:
            self.files.heading(key, text=title, anchor='w')
            self.files.column(key, width=width, minwidth=80, stretch=key=='file', anchor='w')
        self.files.grid(row=1, column=0, sticky='nsew')
        bar = ttk.Scrollbar(page, orient='vertical', command=self.files.yview)
        bar.grid(row=1, column=1, sticky='ns')
        self.files.configure(yscrollcommand=bar.set)
        self.files.bind('<<TreeviewSelect>>', self.selection_changed)
        self.files.bind('<Return>', self.open_selected)
        self.files.bind('<Double-Button-1>', self.double_click)

    def refresh_files(self, *, changed_only=False):
        error = None
        try:
            paths = reference_files(self.folder, target_path=self.source) if self.folder else []
        except OSError as exc:
            paths, error = [], str(exc)
        if changed_only and not error and paths == self.paths and paths:
            return
        self.cache_key = None
        self.clear_cards()
        self.files.delete(*self.files.get_children())
        self.paths = paths
        label = (Path(self.folder).name or str(self.folder)) if self.folder else 'Reference folder'
        self.location.configure(text=label)
        self.open_button.configure(state='disabled')
        if not self.folder:
            self.list_status.set('Choose a folder to list reference images here, or open a single FITS file.')
            return
        if error:
            self.list_status.set(f'Cannot read folder: {error}')
            return
        current = Path(self.workspace.psf_path).resolve() if self.workspace.psf_path else None
        for i, path in enumerate(self.paths):
            try:
                info = path.stat()
                modified = datetime.fromtimestamp(info.st_mtime).strftime('%Y-%m-%d  %H:%M')
                size = f'{info.st_size/1048576:.1f} MB' if info.st_size >= 1048576 else f'{info.st_size/1024:.0f} KB'
            except (OSError, ValueError, OverflowError):
                modified, size = 'Unavailable', ''
            active = path == current
            self.files.insert('', 'end', iid=str(i), values=(path.name, modified, size, 'Current' if active else ''))
            if active:
                self.files.selection_set(str(i))
                self.files.focus(str(i))
                self.files.see(str(i))
        count = len(self.paths)
        self.list_status.set(f'{count} FITS {"file" if count == 1 else "files"} · Open a file to select its star manually. '
                             'Switch to Comparison to compare the folder.' if self.paths else
                             'No reference FITS files in this folder. Choose another folder or open a single file.')

    def selection_changed(self, _=None):
        enabled = self.files.selection() and not self.running
        self.open_button.configure(state='normal' if enabled else 'disabled')

    def double_click(self, event):
        item = self.files.identify_row(event.y)
        if item and self.files.identify_region(event.x, event.y) == 'cell':
            self.files.selection_set(item)
            self.open_selected()
            return 'break'

    def open_selected(self, _=None):
        selection = self.files.selection()
        if selection:
            self.open_file(self.paths[int(selection[0])])

    def scroll_comparison(self, event):
        if self.tabs.select() == str(self.compare_tab):
            self.scroll.yview_scroll(-int(np.sign(event.delta)), 'units')

    def tab_changed(self, _=None):
        if self.closing:
            return
        if self.tabs.select() == str(self.list_tab):
            self.mirror_button.grid_remove()
            self.open_button.grid()
            if self.running:
                self.stop()
            return
        self.open_button.grid_remove()
        self.mirror_button.grid(row=0, column=1, sticky='e')
        if self.running:
            self.restart = self.cancel_event.is_set()
        elif not self.folder:
            self.choose_folder()
        else:
            self.refresh_files(changed_only=True)
            self.start_comparison()

    def stop(self):
        self.restart = False
        self.cancel_event.set()
        self.cache_key = None
        self.stop_button.configure(state='disabled')
        self.status.set('Stopping comparison…')

    def clear_cards(self):
        for card in self.cards:
            card.destroy()
        for figure in self.figures:
            figure.set_canvas(None)
        self.rows.clear()
        self.cards.clear()
        self.canvases.clear()
        self.figures.clear()
        self.scroll.yview_moveto(0)

    def check_target(self):
        w = self.workspace
        if w.current_path != self.source or w.data is not self.data_identity or w.measurement_type.get() == 'Wide binary':
            messagebox.showerror('Target changed', 'Reopen the PSF chooser for the current target.', parent=self.window)
            return False
        return True

    def start_comparison(self):
        w = self.workspace
        if self.running or w.busy or not self.check_target():
            return
        if not self.paths:
            self.status.set('No reference files')
            self.summary.set(self.list_status.get())
            self.detail.set('')
            return
        from .measurement_batch import system_type, TRIPLES, file_stamp
        kind = w.measurement_type.get()
        components = {k:tuple(w.points[k]) for k in ('A','B','C') if k in w.points}
        required = ('A','B','C') if system_type(kind) in TRIPLES else ('A','B')
        preview_only = not all(k in components for k in required)
        current_point = w.points.get('PSF reference')
        current_path = w.psf_path
        try:
            options = (fixed_options(w.result) if w.result is not None else
                       None if w.automatic.get() or preview_only else w.options())
            target_stamp = file_stamp(self.source)
            target_header, target_scale = w.sampling_target()
            key = (kind, components, current_path, current_point, options, target_scale, target_stamp,
                   [file_stamp(p) for p in self.paths])
        except (OSError, ValueError, KeyError) as exc:
            self.clear_cards()
            self.status.set('Cannot compare references')
            self.summary.set(str(exc))
            self.detail.set('')
            self.cache_key = None
            return
        if self.cache_key == key:
            return
        self.clear_cards()
        self.cache_key = key
        self.target_stamp, self.kind, self.components = target_stamp, kind, components
        self.options, self.preview_only = options, preview_only
        self.events = queue.Queue()
        self.cancel_event = threading.Event()
        self.running = True
        paths = list(self.paths)
        self.total = len(paths)
        image = w.data.copy()
        self.stop_button.configure(state='normal')
        for button in (self.file_button, self.folder_button, self.open_button):
            button.configure(state='disabled')
        self.status.set(f'Comparing {self.total} references…')
        self.summary.set('Mark '+', '.join(required)+' on the target to compare fits. Showing reference previews.'
                         if preview_only else 'Fitting the references with your selected target stars.')
        self.update_detail()
        w.set_busy(True)
        w.cancel_event = self.cancel_event
        w.status.set('Comparing reference folder… A/B/C selections are retained.')
        def work():
            options = self.options
            try:
                for path in paths:
                    if self.cancel_event.is_set(): break
                    current = bool(current_path and path == Path(current_path).resolve())
                    row = compare_reference(path,image,target_header,self.source,list(self.components.values()),
                        self.kind,options,target_scale=target_scale,
                        point=current_point if current else None,cancel=self.cancel_event,current=current,
                        preview_only=self.preview_only)
                    # The first successful reference establishes geometry/filter;
                    # all subsequent fits use that same target problem.
                    if options is None and row.fit is not None:
                        options = row.options.copy()
                        self.events.put(('settings',options))
                    if self.cancel_event.is_set(): break
                    self.events.put(('row',row))
            except Exception as exc:
                self.events.put(('error',str(exc)))
            finally:
                self.events.put(('done',None))
        threading.Thread(target=work,daemon=True).start()
        self.window.after(100,self.poll)

    def poll(self):
        try:
            # Bound Tk work per tick even when a large folder finishes quickly.
            for _ in range(2):
                kind,value = self.events.get_nowait()
                if kind == 'row':
                    if self.closing or (self.cancel_event.is_set() and self.tabs.select() == str(self.list_tab)):
                        continue
                    self.rows.append(value)
                    self.add_card(value)
                    self.status.set(f'Compared {len(self.rows)}/{self.total} references…')
                elif kind == 'error':
                    self.status.set(value)
                elif kind == 'settings':
                    self.options = value
                    self.update_detail()
                elif kind == 'done':
                    self.running = False
                    self.workspace.set_busy(False)
                    self.workspace.status.set('Reference chooser stopped.' if self.cancel_event.is_set() else 'Choose a reference in the side-by-side grid.')
                    if self.closing:
                        self.destroy()
                        return
                    self.finish()
                    if self.restart:
                        self.restart = False
                        self.tab_changed()
                    return
        except queue.Empty:
            pass
        if self.running:
            self.window.after(100,self.poll)

    def update_detail(self):
        settings = (f'Common high-pass {self.options["highpass_fwhm"]:g} px · Target radius {self.options["fit_radius"]:g} px'
                    if self.options and not self.preview_only else 'Reference previews' if self.preview_only else 'Automatic comparison settings')
        note = '' if self.preview_only else ' · Automatic refits the chosen PSF, so measurements may differ from the preview.'
        self.detail.set(f'{Path(self.source).name} · {settings}{note}\nPSFs use peak-normalized brightness. '
                        'Residuals, when available, share one colour scale. Lowest residual does not establish brightness accuracy.')

    def choose_folder(self):
        if self.running or self.workspace.busy: return
        w = self.workspace
        folder = filedialog.askdirectory(parent=self.window,title='Choose the PSF reference folder',
                                        initialdir=self.folder or w.app.history.start('psf'))
        if folder:
            w.app.history.remember('psf',folder)
            self.folder = folder
            self.refresh_files()
            if self.tabs.select() == str(self.compare_tab):
                self.start_comparison()

    def open_file(self, path=None):
        if self.running or self.workspace.busy or not self.check_target():
            return
        if self.workspace.open_psf_file(path, parent=self.window):
            self.close()

    def layout(self):
        count = self.columns.get()
        for i in range(4):
            self.grid.columnconfigure(i,weight=1 if i<count else 0,uniform='cards' if i<count else '')
        for i,card in enumerate(self.cards):
            card.grid(row=i//count,column=i%count,sticky='nsew',padx=5,pady=5)

    def add_card(self,row):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        card = ttk.Frame(self.grid,padding=10,relief='ridge',borderwidth=1)
        card.columnconfigure(0,weight=1)
        card.rowconfigure(4,weight=1)
        title = ttk.Label(card,text=Path(row.path).name,style='Section.TLabel',wraplength=325)
        title.grid(row=0,column=0,sticky='w')
        help_tip(title,row.path)
        badge = ttk.Label(card,text='Current reference' if row.current else '',wraplength=325)
        badge.grid(row=1,column=0,sticky='w',pady=4)
        row._badge = badge
        if row.error or row.stamp is None:
            ttk.Label(card,text='Not fitted\n'+row.error,wraplength=320).grid(row=2,column=0,sticky='nw',pady=20)
        else:
            fit = row.fit
            from astropy.visualization import ImageNormalize, AsinhStretch
            figure = Figure(figsize=(3.5,1.9),dpi=90,layout='constrained')
            psf, residual = figure.subplots(1,2)
            stamp = row.stamp.astype(float)
            edge = np.concatenate((stamp[0],stamp[-1],stamp[:,0],stamp[:,-1]))
            stamp = stamp-np.nanmedian(edge)
            peak = np.nanmax(stamp)
            psf.imshow(np.ma.masked_invalid(stamp/max(peak,1e-12)),origin='lower',cmap='gray',
                       norm=ImageNormalize(vmin=0,vmax=1,stretch=AsinhStretch()))
            psf.set_title('Reference PSF',fontsize=9)
            if fit is not None:
                row._residual_artist = residual.imshow(np.ma.masked_invalid(fit.residual),origin='lower',cmap='RdBu_r')
                residual.set_title('Signed residual',fontsize=9)
            else:
                residual.text(.5,.5,'Mark target stars\nto compare fits',ha='center',va='center',transform=residual.transAxes,fontsize=9)
                residual.set_axis_off()
            for label,point in zip(('A','B','C'),fit.positions if fit is not None else []):
                x,y = point-np.array(fit.origin)
                residual.plot(x,y,'+',color='#00a6c8',markersize=7)
                residual.annotate(label,(x,y),xytext=(4,4),textcoords='offset points',fontsize=7,
                                  bbox=dict(facecolor='#222832',edgecolor='none',alpha=.85,pad=1))
            for ax in (psf,residual): ax.set_xticks([]); ax.set_yticks([])
            if self.mirrored:
                for ax in (psf,residual): ax.invert_xaxis()
            canvas = FigureCanvasTkAgg(figure,master=card)
            canvas.get_tk_widget().configure(width=240,height=190)
            canvas.get_tk_widget().grid(row=2,column=0,sticky='ew')
            self.figures.append(figure); self.canvases.append(canvas)
            ratios = 'Reference preview · no target measurement yet'
            if fit is not None:
                ratio = fit.amplitudes[1]/fit.amplitudes[0]
                ratios = f'B/A {ratio:.6g}'
                if len(fit.amplitudes)>2: ratios += f' · C/A {fit.amplitudes[2]/fit.amplitudes[0]:.6g}'
            row._metrics = ttk.Label(card,text=ratios,wraplength=325)
            row._ratio_text = ratios
            row._metrics.grid(row=3,column=0,sticky='w',pady=(6,0))
            row._use = ttk.Button(card,text='Use this reference',command=lambda:self.use(row),state='disabled')
            row._use.grid(row=5,column=0,sticky='ew',pady=(8,0))
            self.workspace.app.theme.figure(figure)
            canvas.draw_idle()
        details = '\n'.join(row.notes)
        if row.point is not None: details += f'\nStar at x={row.point[0]:.1f}, y={row.point[1]:.1f}'
        ttk.Label(card,text=details,wraplength=325,style='Small.TLabel').grid(row=4,column=0,sticky='nw',pady=(4,0))
        self.cards.append(card)
        def resize(event):
            for child in card.winfo_children():
                if isinstance(child,ttk.Label): child.configure(wraplength=max(180,event.width-24))
        card.bind('<Configure>',resize)
        self.layout()
        self.workspace.app.theme.apply_widgets(card)

    def finish(self):
        self.spread = None
        ordered = sorted(zip(self.rows,self.cards),key=lambda pair:(bool(pair[0].error),not pair[0].current))
        self.rows = [r for r,c in ordered]
        self.cards = [c for r,c in ordered]
        self.layout()
        best = score_comparison(self.rows)
        good = [r for r in self.rows if r.fit is not None]
        self.stop_button.configure(state='disabled')
        self.folder_button.configure(state='normal')
        self.file_button.configure(state='normal')
        self.selection_changed()
        if self.cancel_event.is_set():
            self.cache_key = None
        state = 'Stopped' if self.cancel_event.is_set() else 'Complete'
        self.status.set(f'{state}: {len(good)} fitted, {sum(bool(r.error) for r in self.rows)} rejected; {len(self.rows)}/{self.total} examined.')
        if not self.rows:
            self.summary.set('Choose a reference folder or open one FITS file to begin.' if not self.cancel_event.is_set() else 'Loading cancelled.')
            return
        if self.preview_only:
            self.status.set(f'{state}: {sum(not r.error for r in self.rows)} previews, {sum(bool(r.error) for r in self.rows)} rejected.')
            for row in self.rows:
                if not row.error and hasattr(row,'_use'): row._use.configure(state='normal')
            return
        if not good:
            self.summary.set('No reference produced a valid fit. Review the reasons below.')
            return
        if self.cancel_event.is_set() or len(self.rows) != self.total:
            summary = 'Incomplete comparison. Reference agreement was not assessed.'
        elif best is None:
            summary = 'Fitting regions or filters differ. Reference agreement and ranking unavailable.'
        elif len(good) == 1:
            summary = 'Only one successful reference. Agreement cannot be checked.'
        else:
            spread = self.spread = reference_spread(good)
            summary = (f'{spread.pair} {spread.low:.6g}–{spread.high:.6g} · Spread {spread.fraction:.1%} of median. '
                       + ('No clear winner. References disagree (>5%). Fit confidence reduced.'
                          if spread.disagrees else 'Agreement does not establish accuracy.'))
            w = self.workspace
            if any(r.current and np.array_equal(r.point, w.points.get('PSF reference')) for r in good):
                if w.result is None:
                    w.reference_spread = spread
                else:
                    w.set_fit_result(w.single_reference_fit or w.result, spread)
        self.summary.set(summary)
        limit = max(float(np.nanmax(abs(r.fit.residual))) for r in good)
        limit = max(limit,1e-12)
        for row in good:
            row._residual_artist.set_clim(-limit,limit)
            score = 'not comparable' if row.score is None else f'{row.score:.5g}'
            row._metrics.configure(text=row._ratio_text+f'\nCommon-pixel RMS {score}\nResidual colours ±{limit:.4g}')
            row._badge.configure(text=('Current · ' if row.current else '')+('Lowest residual · inspect before use' if row is best else ''))
            row._use.configure(state='normal')
        for canvas in self.canvases: canvas.draw_idle()

    def use(self,row):
        w = self.workspace
        if self.running or w.busy: return
        components = {k:tuple(w.points[k]) for k in ('A','B','C') if k in w.points}
        if w.current_path != self.source or w.data is not self.data_identity or components != self.components or w.measurement_type.get() != self.kind:
            messagebox.showerror('Comparison is out of date','The target, system type or markers changed. Run a new comparison.',parent=self.window)
            return
        try:
            from .measurement_batch import file_stamp
            if (file_stamp(row.path) != row.source_stamp or file_stamp(self.source) != self.target_stamp
                    or (self.spread and any(file_stamp(r.path) != r.source_stamp
                                            for r in self.rows if r.fit is not None))):
                raise ValueError('A source file changed. Run a new comparison.')
            data,header = w.read_image(row.path)
        except (OSError,ValueError) as exc:
            messagebox.showerror('Cannot apply reference',str(exc),parent=self.window)
            return
        w.invalidate()
        if Path(row.path).resolve() == Path(self.source).resolve():
            # Keep same-image sampling and overlap checks in the automatic fitter.
            w.psf_data = w.psf_header = w.psf_path = None
        else:
            w.psf_data,w.psf_header,w.psf_path = data,header,row.path
            w.app.history.remember('psf',Path(row.path).parent)
        w.points['PSF reference'] = row.point
        if row.fit is None:
            w.scale_ratio.set('Auto')
            w.advance_marker()
            w.set_busy(False); w.draw()
            if w.psf_data is not None:
                w.reference_picker.show(row.path,data,expand=True)
            w.status.set('Reference selected. Mark the target components, then reopen Choose PSF to compare fits or press Measure system.')
            self.close()
            return
        if w.automatic.get():
            # The grid uses fixed settings for comparability. Only a fresh
            # automatic measurement has the trials and quality checks to export.
            w.reference_spread = self.spread
            self.close()
            w.fit()
            return
        # Advanced mode can reproduce the cached result with its exact settings.
        for variable,key in ((w.radius,'psf_radius'),(w.fit_radius,'fit_radius'),(w.search,'search_radius'),
                             (w.smoothing,'highpass_fwhm'),(w.scale_ratio,'psf_scale_ratio')):
            variable.set(str(row.options[key]))
        w.fit_width.set(row.options['fit_psf_width'])
        w.set_fit_result(row.fit, self.spread)
        w.preview = dict(data=row.fit.data,model=row.fit.model,residual=row.fit.residual,
                         unfiltered_model=row.fit.unfiltered_model,
                         rms=row.fit.rms,evaluation=row.fit.evaluations,psf_width_scale=row.fit.psf_width_scale,
                         origin=row.fit.origin,highpass_fwhm=row.fit.highpass_fwhm)
        w.set_busy(False); w.draw(); w.show_measurements()
        w.status.set('Applied comparison reference '+Path(row.path).name+'. A/B/C markers retained. Reference spread is not an accuracy guarantee.')
        for i, path in enumerate(self.paths):
            self.files.set(str(i), 'state', 'Current' if str(path) == w.psf_path else '')
            if str(path) == w.psf_path:
                self.files.selection_set(str(i))
                self.files.focus(str(i))
                self.files.see(str(i))
        for other in self.rows:
            if hasattr(other,'_use'): other._use.configure(text='Applied' if other is row else 'Use this reference')

    def apply_theme(self):
        self.workspace.app.theme.apply_widgets(self.window)
        self.scroll.configure(background=self.workspace.app.theme.colors['bg'])
        for figure,canvas in zip(self.figures,self.canvases):
            self.workspace.app.theme.figure(figure); canvas.draw_idle()

    def toggle_mirror(self):
        from .gui_theme import set_button_active
        self.mirrored = not self.mirrored
        self.mirror_button.configure(text='Mirror: on' if self.mirrored else 'Mirror: off')
        set_button_active(self.mirror_button,self.mirrored)
        for figure,canvas in zip(self.figures,self.canvases):
            for ax in figure.axes: ax.invert_xaxis()
            canvas.draw_idle()

    def close(self):
        if self.running:
            self.closing = True
            self.cancel_event.set()
            self.window.withdraw()
        else:
            self.destroy()

    def destroy(self):
        self.window.destroy()
        # Release Tk images on the UI thread before a new fit starts.
        for figure in self.figures:
            figure.set_canvas(None)
        self.canvases.clear()
        self.figures.clear()
        if getattr(self.workspace,'comparison',None) is self:
            self.workspace.comparison = None
