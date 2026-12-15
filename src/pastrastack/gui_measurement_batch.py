"""Persistent session queue for classified systems, with explicit row statuses."""
from pathlib import Path
import queue
import threading
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np

from .gui_tooltips import help_tip
from .gui_worker import stack_display_label
from .gui_plot_controls import plot_residual_surface
from .measurement_batch import read_jobs, save_jobs, run_measurements, update_queue, TYPES


class MeasurementBatchWindow:
    def __init__(self, owner):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        self.owner = owner
        self.window = tk.Toplevel(owner.app.root)
        self.window.title('Classified systems · Batch measurements')
        self.window.geometry('1000x720')
        self.window.columnconfigure(0, weight=1); self.window.rowconfigure(2, weight=1)
        self.window.protocol('WM_DELETE_WINDOW', self.window.withdraw)
        self.jobs, self.result = [], None
        self.events = queue.Queue()
        self.preview_lock = threading.Lock()
        self.latest_preview = None
        self.busy = False
        self.buttons = []
        controls = ttk.Frame(self.window, padding=8); controls.grid(row=0, column=0, sticky='ew')
        add_button = help_tip(ttk.Button(controls, text='Add/update current', command=self.add_current),
            'Add a completed measurement or queue inputs. Replaces the row with the same system ID.')
        add_button.pack(side='left', padx=3)
        self.buttons.append(add_button)
        self.csv_button = help_tip(ttk.Button(controls, style='Primary.TButton', text='Export results CSV', command=self.export_csv,
                                              state='disabled'),
            'Save separation, brightness ratio, uncertainties and fit quality. Queued or failed systems have status only.')
        self.csv_button.pack(side='left', padx=5)
        for label, fn, tip in [
            ('Edit selected', self.edit, 'Load the selected system into the main fitting tab. After editing, Add/update current replaces this system.'),
            ('Remove selected', self.remove, 'Remove selected jobs from this session queue.'),
            ('Load jobs CSV', self.load, 'Replace the queue with a saved headered batch CSV. Relative image paths are resolved beside that CSV.')]:
            button = help_tip(ttk.Button(controls, text=label, command=fn), tip)
            button.pack(side='left', padx=3); self.buttons.append(button)
        frame = ttk.Frame(self.window, padding=(8, 0)); frame.grid(row=1, column=0, sticky='ew')
        self.tree = ttk.Treeview(frame, columns=('id', 'type', 'image', 'sep', 'ratio', 'status'), show='headings', height=6, selectmode='extended')
        for key, title, width in [('id', 'System', 266), ('type', 'Classification', 122),
                                  ('image', 'Stacked FITS', 190), ('sep', 'Separation (px)', 125),
                                  ('ratio', 'Brightness ratio', 130), ('status', 'Status', 90)]:
            self.tree.heading(key, text=title); self.tree.column(key, width=width)
        self.tree.pack(side='left', fill='both', expand=True)
        scroll = ttk.Scrollbar(frame, orient='vertical', command=self.tree.yview)
        scroll.pack(side='right', fill='y'); self.tree.configure(yscrollcommand=scroll.set)
        self.tree.bind('<<TreeviewSelect>>', self.show_status)
        self.figure = Figure(figsize=(9, 3), dpi=100, layout='constrained')
        self.data_ax = self.figure.add_subplot(121)
        self.residual_ax = self.figure.add_subplot(122, projection='3d')
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.window)
        self.canvas.get_tk_widget().grid(row=2, column=0, sticky='nsew')
        actions = ttk.Frame(self.window, padding=8); actions.grid(row=3, column=0, sticky='ew')
        self.run_button = ttk.Button(actions, text='Run all systems', command=self.run)
        self.run_button.pack(side='left'); self.buttons.append(self.run_button)
        self.cancel_button = ttk.Button(actions, text='Cancel batch', command=owner.cancel, state='disabled')
        self.cancel_button.pack(side='left', padx=5)
        self.inputs_button = help_tip(ttk.Button(actions, text='Save inputs only…', command=self.save),
            'Save jobs for another session. Use Export results CSV for separation and brightness ratio.')
        self.inputs_button.pack(side='left', padx=5)
        self.buttons.append(self.inputs_button)
        self.export_button = help_tip(ttk.Button(actions, text='Export both CSVs', command=self.export, state='disabled'),
            'Save measurements and reference stars together in a new folder.')
        self.export_button.pack(side='left', padx=5)
        self.bar = ttk.Progressbar(actions, maximum=100)
        self.bar.pack(side='left', fill='x', expand=True, padx=10)
        self.status = tk.StringVar(value='Add a completed fit to export results immediately, or load jobs and run all systems.')
        ttk.Label(self.window, textvariable=self.status, wraplength=950, padding=8).grid(row=4, column=0, sticky='ew')
        self.window.after(150, self.poll)
        self.apply_theme()

    def apply_theme(self):
        self.owner.app.theme.apply_widgets(self.window)
        self.owner.app.theme.figure(self.figure); self.canvas.draw_idle()

    def refresh(self):
        self.tree.delete(*self.tree.get_children())
        measured = 0
        by_system = {}
        if self.result is not None:
            for row in self.result.measurements:
                if row['status'] in ('ok', 'review'):
                    by_system.setdefault(row['system_id'], []).append(row)
        for i, job in enumerate(self.jobs):
            key = job['system_id']
            status = self.result.statuses[i]['status'] if self.result is not None else 'queued'
            pairs = by_system.get(key, [])
            sep = ratio = '—'
            if pairs:
                measured += 1
                if len(pairs) == 1:
                    sep = f"{pairs[0]['separation_pixel']:.4f}"
                    ratio = f"{pairs[0]['brightness_ratio']:.4f}"
                else:
                    sep = ratio = f'{len(pairs)} pairs'
            self.tree.insert('', 'end', iid=str(i), values=(
                key, job['system_type'], Path(job['source_file']).name, sep, ratio, status))
        self.csv_button.configure(state='normal' if measured else 'disabled')
        self.export_button.configure(state='normal' if self.result is not None else 'disabled')
        self.bar['value'] = 0
        self.status.set(f'{measured}/{len(self.jobs)} measured. Use Export results CSV for separation and '
                        'brightness ratio. Run all systems to recalculate the entire list.')

    def add_current(self):
        if self.owner.busy: return
        try:
            job, measured = self.owner.capture_job(include_result=True)
            jobs = list(self.jobs)
            index = next((i for i, j in enumerate(jobs) if j['system_id'] == job['system_id']), None)
            if index is None: jobs.append(job)
            else: jobs[index] = job
            self.result = update_queue(jobs, self.result, changed_id=job['system_id'], measured=measured)
        except (ValueError, KeyError, OSError, TypeError) as exc:
            messagebox.showerror('Cannot add system', str(exc), parent=self.window); return
        self.jobs = jobs
        self.refresh()
        self.tree.see(str(index if index is not None else len(jobs)-1))

    def remove(self):
        if self.owner.busy: return
        selected = {int(i) for i in self.tree.selection()}
        self.jobs = [job for i, job in enumerate(self.jobs) if i not in selected]
        self.result = update_queue(self.jobs, self.result)
        self.refresh()

    def edit(self):
        if self.owner.busy or not self.tree.selection(): return
        job = self.jobs[int(self.tree.selection()[0])]
        b = self.owner
        from .measurement_batch import system_type, file_stamp, psf_filter, check_psf_filters, TRIPLES
        try:
            kind = system_type(job['system_type'])
            data, header = b.read_image(job['source_file'])
            band = psf_filter(job['source_file'], header)
            psf_path = job.get('psf_source_file') if kind != 'wide_binary' else None
            if psf_path and Path(psf_path).resolve() == Path(job['source_file']).resolve():
                psf_path = None
            psf, psf_header = b.read_image(psf_path) if psf_path else (None, None)
            if psf_path:
                check_psf_filters(band, psf_filter(psf_path, psf_header))
            if job.get('source_stamp') and list(job['source_stamp']) != file_stamp(job['source_file']):
                raise ValueError('This source changed on disk. Open it again and create a fresh job.')
        except (ValueError, OSError) as exc:
            messagebox.showerror('Cannot edit job', str(exc), parent=self.window); return
        b.current_path = job['source_file']; b.data, b.header = data, header
        b.set_target_filter(band)
        b.images.setdefault(b.current_path, stack_display_label(b.current_path))
        b.update_selector()
        b.selected.set(next(k for k, v in b.labels.items() if v == b.current_path))
        b.psf_path, b.psf_data, b.psf_header = psf_path, psf, psf_header
        b.scale_ratio.set('Auto' if job.get('psf_scale_ratio') is None else str(job['psf_scale_ratio']))
        b.fit_radius.set(str(job.get('fit_radius', 20)))
        b.measurement_type.set(next(k for k, v in TYPES.items() if v == kind))
        b.system_id.set(job['system_id'])
        b.automatic.set(job.get('automatic', False))
        b.fit_width.set(job.get('fit_psf_width', False))
        for key, var in [('psf_radius', b.radius), ('highpass_fwhm', b.smoothing), ('search_radius', b.search),
                         ('aperture_radius', b.aperture), ('sky_inner', b.sky_inner), ('sky_outer', b.sky_outer)]:
            var.set(str(job[key]))
        b.points = {chr(64+i): (float(job[f'x{i}']), float(job[f'y{i}'])) for i in range(1, 4 if kind in TRIPLES else 3)}
        if kind != 'wide_binary': b.points['PSF reference'] = (float(job['psf_x']), float(job['psf_y']))
        b.captured_calibration = dict(source=b.current_path, header=job.get('calibration_header'), refs=job.get('calibration_references'))
        b.invalidate(); b.set_busy(False); b.draw()
        self.window.withdraw()
        b.app.workspaces.select(b.app.binary_workspace)

    def load(self):
        if self.owner.busy: return
        path = filedialog.askopenfilename(parent=self.window, title='Load classified batch CSV',
            initialdir=self.owner.app.history.start('measurements'), filetypes=[('CSV', '*.csv')])
        if not path: return
        try: jobs = read_jobs(path)
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot load batch', str(exc), parent=self.window); return
        self.jobs = jobs
        self.result = None
        self.refresh()
        self.owner.app.history.remember('measurements', Path(path).parent)

    def save(self):
        if self.owner.busy or not self.jobs: return
        path = filedialog.asksaveasfilename(parent=self.window, title='Save classification/input CSV',
            initialdir=self.owner.app.history.start('measurements'), initialfile='measurement_jobs.csv', defaultextension='.csv')
        if not path: return
        try:
            save_jobs(path, self.jobs)
            self.status.set('Saved inputs only. Use Export results CSV to save measurements.')
            self.owner.app.history.remember('measurements', Path(path).parent)
        except (OSError, ValueError) as exc: messagebox.showerror('Cannot save batch', str(exc), parent=self.window)

    def run(self):
        if self.owner.busy or not self.jobs: return
        self.busy = True
        self.csv_button.configure(state='disabled')
        self.export_button.configure(state='disabled')
        self.bar['value'] = 0
        for item in self.tree.get_children():
            self.tree.set(item, 'status', 'queued')
            for column in ('sep', 'ratio'):
                self.tree.set(item, column, '—')
        self.owner.cancel_event = threading.Event(); self.owner.set_busy(True)
        for button in self.buttons: button.configure(state='disabled')
        self.cancel_button.configure(state='normal')
        jobs = list(self.jobs)
        def progress(value):
            if 'preview' in value:
                # Large image snapshots must not accumulate when fitting is
                # faster than Tk rendering. Row statuses are small and retained.
                with self.preview_lock: self.latest_preview = value
            else: self.events.put(('progress', value))
        def work():
            try: self.events.put(('done', run_measurements(jobs, cancel=self.owner.cancel_event,
                                                         progress=progress)))
            except Exception as exc: self.events.put(('error', str(exc)))
        threading.Thread(target=work, daemon=True).start()

    def show_status(self, _=None):
        if not self.busy and self.result is not None and self.tree.selection():
            row = self.result.statuses[int(self.tree.selection()[0])]
            self.status.set(f"{row['system_id']}: {row['status']} — {row['message']}")

    def poll(self):
        with self.preview_lock:
            preview, self.latest_preview = self.latest_preview, None
        try:
            while True:
                kind, value = self.events.get_nowait()
                if kind == 'progress':
                    i = value['index']
                    self.tree.set(str(i), 'status', value['status'])
                    self.status.set(f"System {i+1}/{value['total']}: {value['system_id']} · {value['status']}")
                    self.bar['value'] = 100*(i+(value['status'] != 'running'))/value['total']
                    if 'preview' in value: preview = value
                else:
                    self.busy = False; self.owner.set_busy(False)
                    for button in self.buttons: button.configure(state='normal')
                    self.cancel_button.configure(state='disabled')
                    if kind == 'error':
                        self.refresh()
                        self.status.set(value)
                    else:
                        self.result = value
                        self.refresh()
                        self.bar['value'] = 100
                        count = sum(r['status'] in ('ok', 'review') for r in value.statuses)
                        review = sum(r['status'] == 'review' for r in value.statuses)
                        self.status.set(f'{count}/{len(value.statuses)} systems measured. {review} require review. Select a row for details.')
        except queue.Empty: pass
        if preview is not None: self.draw_preview(preview)
        self.window.after(150, self.poll)

    def draw_preview(self, event):
        value = event['preview']
        if 'stage' in value:
            if self.busy:
                self.status.set(f"{event['system_id']} · {value['stage']}")
            return
        self.data_ax.clear(); self.residual_ax.clear()
        if 'residual' in value:
            low, high = np.nanpercentile(value['data'], [1, 99.8])
            self.data_ax.imshow(value['data'], origin='lower', cmap='gray', vmin=low, vmax=max(low+1e-8, high))
            z = value['residual']
            plot_residual_surface(self.residual_ax, z, max(float(np.nanmax(abs(z))), 1e-8))
            self.residual_ax.set_title(f"Residual · RMS {value['rms']:.4g}")
        else:
            self.data_ax.text(.5, .5, f"Aperture photometry\nComponent {value['component']}/2", ha='center', transform=self.data_ax.transAxes)
            self.residual_ax.set_title('No PSF residual for aperture photometry')
        self.data_ax.set_title(event['system_id'])
        self.apply_theme()

    def export_csv(self):
        if self.busy or self.result is None: return
        from .binary_psf import write_measurement_csv
        path = filedialog.asksaveasfilename(parent=self.window, title='Export results CSV',
            initialdir=self.owner.app.history.start('measurements'), initialfile='binary_measurements.csv',
            defaultextension='.csv', filetypes=[('CSV files', '*.csv')])
        if not path: return
        try:
            write_measurement_csv(path, self.result.measurements)
            self.status.set(f'Saved measurements and system statuses in {path}')
            self.owner.app.history.remember('measurements', Path(path).parent)
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot export results', str(exc), parent=self.window)

    def export(self):
        if self.busy or self.result is None: return
        path = filedialog.asksaveasfilename(parent=self.window, title='Name a NEW combined-results folder',
            initialdir=self.owner.app.history.start('measurements'), initialfile='binary_measurements')
        if not path: return
        try:
            self.result.save(path)
            self.status.set(f'Saved combined reference_stars.csv and binary_measurements.csv in {path}')
            self.owner.app.history.remember('measurements', Path(path).parent)
        except (OSError, ValueError) as exc: messagebox.showerror('Cannot export batch', str(exc), parent=self.window)
