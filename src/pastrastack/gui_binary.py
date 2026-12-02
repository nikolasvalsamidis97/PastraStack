"""Interactive binary/triple measurements, independent of stack processing."""
from pathlib import Path
import queue
import threading
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np

from .gui_tooltips import help_tip


class BinaryWorkspace:
    def __init__(self, parent, app):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from .gui import entry
        self.app = app
        self.images = {}
        self.current_path = None
        self.data = self.header = self.psf_data = self.psf_path = None
        self.points = {}
        self.result = None
        self.busy = False
        self.cancel_event = threading.Event()
        self.events = queue.Queue()
        self.preview = None
        self.widgets = []
        parent.columnconfigure(0, weight=1); parent.rowconfigure(1, weight=1)
        controls = ttk.Frame(parent, padding=10)
        controls.grid(row=0, column=0, sticky='ew'); controls.columnconfigure(1, weight=1)
        ttk.Label(controls, text='Stacked image').grid(row=0, column=0, padx=4)
        self.selected = tk.StringVar()
        self.selector = ttk.Combobox(controls, textvariable=self.selected, state='readonly')
        self.selector.grid(row=0, column=1, sticky='ew')
        self.selector.bind('<<ComboboxSelected>>', self.show_selected)
        open_button = ttk.Button(controls, text='Open stacked FITS', command=self.open_image)
        open_button.grid(row=0, column=2, padx=4)
        reference_button = help_tip(ttk.Button(controls, text='Load PSF FITS', command=self.open_psf),
            'Choose a stacked reference-star image with the same pixel sampling, filter and similar observing conditions. Then click its isolated star in the lower-left panel.')
        reference_button.grid(row=0, column=3, padx=4)
        same_button = ttk.Button(controls, text='PSF from this image', command=self.same_psf)
        same_button.grid(row=0, column=4, padx=4)
        fields = ttk.Frame(controls); fields.grid(row=1, column=0, columnspan=5, sticky='ew', pady=5)
        self.role = tk.StringVar(value='A')
        ttk.Label(fields, text='Click to select').pack(side='left')
        self.role_selector = help_tip(ttk.Combobox(fields, textvariable=self.role,
            values=('A', 'B', 'C', 'PSF reference'), state='readonly', width=14),
            'Click A then B in the target image. C is optional for a triple. Select an isolated PSF reference in the lower-left panel. Labels retain click order; brightness ratio is second / first.')
        self.role_selector.pack(side='left', padx=4)
        self.radius = tk.StringVar(value='20')
        self.smoothing = tk.StringVar(value='10')
        self.search = tk.StringVar(value='4')
        for label, variable, tip in [
            ('PSF radius', self.radius, 'Radius of the empirical PSF stamp, in output pixels. Include the stellar wings but exclude nearby sources.'),
            ('High-pass FWHM', self.smoothing, 'Subtract a Gaussian-smoothed image from both data and model, following the supplied fitting method. FWHM in pixels; 0 disables filtering and fits a constant background. Flux ratios assume a shared PSF.'),
            ('Search radius', self.search, 'Maximum x/y movement from each component click, in output pixels.')]:
            help_tip(ttk.Label(fields, text=label), tip).pack(side='left', padx=(12, 4))
            widget = help_tip(entry(fields, textvariable=variable, width=5), tip)
            widget.pack(side='left'); self.widgets.append(widget)
            variable.trace_add('write', self.invalidate)
        clear_button = ttk.Button(fields, text='Clear selections', command=self.clear)
        clear_button.pack(side='left', padx=12)
        actions = ttk.Frame(controls); actions.grid(row=2, column=0, columnspan=5, sticky='ew')
        self.fit_button = ttk.Button(actions, text='Fit PSFs', command=self.fit, state='disabled')
        self.fit_button.pack(side='left')
        self.cancel_button = ttk.Button(actions, text='Cancel fit', command=self.cancel, state='disabled')
        self.cancel_button.pack(side='left', padx=4)
        self.export_button = help_tip(ttk.Button(actions, text='Export two CSVs', command=self.export, state='disabled'),
            'Creates a new folder containing reference_stars.csv and binary_measurements.csv. Requires celestial calibration for this exact stack. Pixel coordinates are zero-based; position angle is east of north; brightness ratio is second component / first.')
        self.export_button.pack(side='left', padx=4)
        self.report = tk.StringVar()
        ttk.Label(actions, textvariable=self.report).pack(side='left', padx=12)
        self.widgets += [self.selector, self.role_selector, open_button, reference_button,
                         same_button, clear_button, self.fit_button]
        self.figure = Figure(figsize=(12, 7), dpi=100, layout='constrained')
        self.canvas = FigureCanvasTkAgg(self.figure, master=parent)
        self.canvas.get_tk_widget().grid(row=1, column=0, sticky='nsew')
        toolbar_frame = ttk.Frame(parent); toolbar_frame.grid(row=2, column=0, sticky='ew')
        self.toolbar = NavigationToolbar2Tk(self.canvas, toolbar_frame)
        self.canvas.mpl_connect('button_press_event', self.select_star)
        self.measurements = ttk.Treeview(parent, columns=('pair', 'sep', 'pa', 'ratio'), show='headings', height=3)
        for key, title in [('pair', 'Pair'), ('sep', 'Separation (arcsec)'), ('pa', 'Position angle (deg E of N)'), ('ratio', 'Brightness ratio (second / first)')]:
            self.measurements.heading(key, text=title)
            self.measurements.column(key, width=200, anchor='center')
        self.measurements.grid(row=3, column=0, sticky='ew', padx=10)
        self.status = tk.StringVar(value='Produce or open a stack to start.')
        ttk.Label(parent, textvariable=self.status, padding=10, wraplength=1150).grid(row=4, column=0, sticky='w')
        self.app.root.after(150, self.poll)

    def add_result(self, result):
        for info in result['images']:
            path = str(Path(info['path']).resolve())
            self.images[path] = f'{Path(path).parent.parent.name} · {info["title"]}'
        for folder in result['jobs'].values():
            for path in sorted((Path(folder)/'data').glob('stack_*.fits')):
                self.images.setdefault(str(path.resolve()), f'{Path(folder).name} · {path.stem}')
        self.update_selector()
        if self.current_path is None and self.images:
            self.selected.set(next(iter(self.labels)))
            self.show_selected()

    def update_selector(self):
        self.labels = {f'{i}. {label}': path for i, (path, label) in enumerate(self.images.items(), 1)}
        self.selector.configure(values=list(self.labels))

    def show_selected(self, _=None):
        if not self.busy:
            path = self.labels.get(self.selected.get())
            if path: self.load(path)

    @staticmethod
    def read_image(path):
        from astropy.io import fits
        data, header = fits.getdata(path, header=True, memmap=False)
        if data.ndim != 2 or not np.isfinite(data).any():
            raise ValueError('Choose a two-dimensional stacked FITS image.')
        return data, header

    def load(self, path):
        try:
            data, header = self.read_image(path)
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot load image', str(exc), parent=self.app.root); return
        self.current_path = str(Path(path).resolve())
        self.data, self.header = data, header
        self.psf_data = self.psf_path = None
        self.clear()
        self.fit_button.configure(state='normal')

    def open_image(self):
        path = filedialog.askopenfilename(parent=self.app.root, title='Open stacked FITS',
            initialdir=self.app.history.start('result'), filetypes=[('FITS', '*.fits *.fit *.fts *.fits.gz')])
        if path:
            self.app.history.remember('result', Path(path).parent)
            self.images[str(Path(path).resolve())] = Path(path).name
            self.update_selector()
            self.selected.set(next(k for k, v in self.labels.items() if v == str(Path(path).resolve())))
            self.load(path)

    def open_psf(self):
        if self.data is None: return
        path = filedialog.askopenfilename(parent=self.app.root, title='Choose empirical PSF reference',
            initialdir=self.app.history.start('psf'), filetypes=[('FITS', '*.fits *.fit *.fts *.fits.gz')])
        if not path: return
        if str(Path(path).resolve()) == self.current_path:
            self.same_psf()
            return
        try:
            data, header = self.read_image(path)
            from .single_image import header_pixel_scale
            a, b = header_pixel_scale(self.header), header_pixel_scale(header)
            if a and b and not np.isclose(a, b, rtol=.02):
                raise ValueError('The reference and target have different pixel scales. Supply a PSF with matching sampling.')
            f1, f2 = self.header.get('FILTER'), header.get('FILTER')
            if f1 and f2 and str(f1).strip().lower() != str(f2).strip().lower():
                raise ValueError('Reference and target FILTER values differ; use the same filter.')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot load PSF', str(exc), parent=self.app.root); return
        self.psf_data, self.psf_path = data, str(Path(path).resolve())
        self.points.pop('PSF reference', None)
        self.role.set('PSF reference'); self.invalidate(); self.draw()
        self.app.history.remember('psf', Path(path).parent)
        self.status.set('Click an isolated reference in the lower-left panel. Verify matching sampling, filter and observing conditions.')

    def same_psf(self):
        if self.data is None: return
        self.psf_data = self.psf_path = None
        self.points.pop('PSF reference', None)
        self.role.set('PSF reference'); self.invalidate(); self.draw()

    def invalidate(self, *_):
        self.result = None
        self.preview = None
        if hasattr(self, 'export_button'): self.export_button.configure(state='disabled')
        if hasattr(self, 'report'): self.report.set('')
        if hasattr(self, 'measurements'): self.measurements.delete(*self.measurements.get_children())
        if hasattr(self, 'surface_ax'):
            for ax in (self.data_ax, self.model_ax, self.residual_ax, self.surface_ax): ax.clear()
            self.apply_theme()

    def clear(self):
        self.points = {}; self.role.set('A'); self.invalidate()
        if self.data is not None: self.draw()

    def select_star(self, event):
        if self.busy or self.data is None or self.toolbar.mode or event.button != 1: return
        role = self.role.get()
        axis = self.psf_ax if role == 'PSF reference' else self.target_ax
        if event.inaxes is not axis or event.xdata is None: return
        xy = (event.xdata, event.ydata)
        if role == 'PSF reference':
            from .astrometry import centroid, CalibrationError
            try:
                p = centroid(self.data if self.psf_data is None else self.psf_data, xy)
                xy = (p['x'], p['y'])
            except CalibrationError as exc:
                self.status.set(str(exc)); return
        self.points[role] = xy
        if role == 'A': self.role.set('B')
        elif role == 'B': self.role.set('PSF reference')
        self.invalidate(); self.draw()
        self.status.set('Selected: '+', '.join(self.points)+'. Optional C adds a third component; click Fit PSFs when ready.')

    def draw(self):
        from astropy.visualization import ImageNormalize, AsinhStretch
        from matplotlib.patches import Circle
        self.figure.clear()
        self.target_ax = self.figure.add_subplot(231)
        self.psf_ax = self.figure.add_subplot(234)
        for ax, data, title in [(self.target_ax, self.data, 'Target: select A, B (optional C)'),
                               (self.psf_ax, self.data if self.psf_data is None else self.psf_data, 'Empirical PSF reference')]:
            finite = data[np.isfinite(data)]
            low, high = np.percentile(finite, [5, 99.9]); high = max(high, low+1e-8)
            ax.imshow(data, origin='lower', cmap='gray', norm=ImageNormalize(vmin=low, vmax=high, stretch=AsinhStretch()))
            ax.set_title(title, fontsize=10)
            ax.set_xlabel('x (output pixels)', fontsize=8); ax.set_ylabel('y (output pixels)', fontsize=8)
            ax.tick_params(labelsize=8)
        for role, xy in self.points.items():
            ax = self.psf_ax if role == 'PSF reference' else self.target_ax
            ax.plot(*xy, '+', color='#00a6c8', ms=12)
            offset = (6, -12) if role == 'B' else (6, 6)
            ax.annotate(role, xy, xytext=offset, textcoords='offset points', color='#00a6c8', fontsize=8)
            if role == 'PSF reference':
                try: ax.add_patch(Circle(xy, float(self.radius.get()), fill=False, edgecolor='#00a6c8'))
                except ValueError: pass
        self.data_ax = self.figure.add_subplot(232)
        self.model_ax = self.figure.add_subplot(233)
        self.residual_ax = self.figure.add_subplot(235)
        self.surface_ax = self.figure.add_subplot(236, projection='3d')
        self.toolbar.update()
        if self.preview is not None: self.draw_residual(self.preview)
        else: self.apply_theme()

    def draw_residual(self, values):
        self.preview = values
        low, high = np.percentile(values['data'], [1, 99.8])
        high = max(high, low+1e-8)
        label = 'Fit data (high-pass)' if float(self.smoothing.get()) else 'Fit data (unfiltered)'
        for ax, key, title in [(self.data_ax, 'data', label), (self.model_ax, 'model', 'PSF model'),
                               (self.residual_ax, 'residual', 'Residual: data − model')]:
            ax.clear()
            if key == 'residual':
                limit = max(float(np.max(abs(values[key]))), 1e-8)
                ax.imshow(values[key], origin='lower', cmap='RdBu_r', vmin=-limit, vmax=limit)
            else: ax.imshow(values[key], origin='lower', cmap='gray', vmin=low, vmax=high)
            ax.set_title(title, fontsize=10); ax.set_xlabel('Cutout x (pixels)', fontsize=8)
            ax.tick_params(labelsize=8)
        ax = self.surface_ax
        elev, azim = ax.elev, ax.azim
        ax.clear()
        residual = values['residual']
        yy, xx = np.indices(residual.shape)
        stride = max(1, int(np.ceil(max(residual.shape)/45)))
        ax.plot_surface(xx[::stride, ::stride], yy[::stride, ::stride], residual[::stride, ::stride],
                        cmap='RdBu_r', vmin=-limit, vmax=limit, linewidth=0)
        ax.set_zlim(-limit, limit)
        ax.view_init(elev=elev, azim=azim)
        ax.set_title('3D residual (drag to rotate)', fontsize=10)
        ax.set_xlabel('x', fontsize=8); ax.set_ylabel('y', fontsize=8); ax.set_zlabel('Residual', fontsize=8)
        ax.tick_params(labelsize=7)
        self.report.set(f"Evaluation {values['evaluation']} · RMS {values['rms']:.4g}")
        self.apply_theme()

    def apply_theme(self):
        self.app.theme.figure(self.figure); self.canvas.draw_idle()

    def set_busy(self, busy):
        self.busy = busy
        for widget in self.widgets:
            widget.configure(state='disabled' if busy else ('readonly' if widget in (self.selector, self.role_selector) else 'normal'))
        self.cancel_button.configure(state='normal' if busy else 'disabled')
        self.export_button.configure(state='normal' if not busy and self.result is not None else 'disabled')

    def fit(self):
        if self.busy or self.data is None: return
        try:
            if not all(key in self.points for key in ('A', 'B', 'PSF reference')):
                raise ValueError('Select A, B and an isolated PSF reference first.')
            options = dict(radius=float(self.radius.get()), highpass_fwhm=float(self.smoothing.get()),
                           search_radius=float(self.search.get()))
        except ValueError as exc:
            messagebox.showerror('Cannot fit PSFs', str(exc), parent=self.app.root); return
        components = [self.points[k] for k in ('A', 'B', 'C') if k in self.points]
        reference = self.points['PSF reference']
        self.invalidate(); self.draw(); self.cancel_event = threading.Event(); self.set_busy(True)
        self.status.set('Fitting common empirical PSFs… residuals update as the fit improves.')
        def work():
            from .binary_psf import fit_binary
            try:
                result = fit_binary(self.data, components, reference, psf_image=self.psf_data,
                    progress=lambda value: self.events.put(('preview', value)), cancel=self.cancel_event, **options)
                self.events.put(('done', result))
            except Exception as exc: self.events.put(('error', str(exc)))
        threading.Thread(target=work, daemon=True).start()

    def cancel(self):
        self.cancel_event.set()

    def poll(self):
        preview = None
        try:
            while True:
                kind, value = self.events.get_nowait()
                if self.cancel_event.is_set():
                    if kind != 'preview': self.set_busy(False); self.status.set('Cancelled.')
                    continue
                if kind == 'preview': preview = value
                elif kind == 'error':
                    self.set_busy(False); self.status.set(value)
                    messagebox.showerror('PSF fitting', value, parent=self.app.root)
                else:
                    self.result = value; self.set_busy(False)
                    self.status.set('Fit complete. '+ ' '.join(value.warnings))
                    self.show_measurements()
        except queue.Empty: pass
        if preview is not None: self.draw_residual(preview)
        self.app.root.after(150, self.poll)

    def show_measurements(self):
        from .binary_psf import pair_measurements
        self.measurements.delete(*self.measurements.get_children())
        if self.result is None: return
        try:
            wcs, _, errors = self.calibration()
            rows = pair_measurements(self.result, wcs, **errors)
        except (OSError, ValueError):
            self.status.set('Fit complete; calibrate this same stack against Gaia to display/export sky separation and angle. '+self.result.warnings[0])
            return
        for row in rows:
            self.measurements.insert('', 'end', values=(row['component_1']+'–'+row['component_2'],
                f"{row['separation_arcsec']:.5f} ± {row['separation_std_arcsec']:.5f}",
                f"{row['position_angle_deg']:.3f} ± {row['position_angle_std_deg']:.3f}",
                f"{row['brightness_ratio']:.4f} ± {row['brightness_ratio_std']:.4f}"))

    def calibration(self):
        from astropy.io import fits
        from astropy.table import Table, vstack
        from astropy.wcs import WCS
        from .binary_psf import reference_stars
        a = self.app.astrometry
        if a.current_path == self.current_path and a.solution is not None:
            solution = a.solution
            wcs = solution.wcs
            refs = reference_stars(a.points, source=self.current_path, matches=solution.matches)
            errors = dict(scale_std=solution.scale_std, north_std=solution.north_std, calibration_scale=solution.scale_arcsec)
        else:
            wcs = WCS(self.header).celestial
            errors = dict(scale_std=float(self.header.get('ASTSERR', 0)), north_std=float(self.header.get('ASTNERR', 0)),
                          calibration_scale=self.header.get('ASTSCALE'))
            refs = None
            with fits.open(self.current_path) as hdus:
                if 'ASTROMETRY' in hdus:
                    matches = Table(hdus['ASTROMETRY'].data)
                    points = [dict(x=r['x'], y=r['y'], sigma_px=r['sigma_px']) for r in matches]
                    matches['image_index'] = np.arange(len(matches))+1
                    refs = reference_stars(points, source=self.current_path, matches=matches)
        psf = reference_stars([dict(x=self.result.psf_position[0], y=self.result.psf_position[1])], source=self.psf_path or self.current_path)
        psf['role'] = ['empirical_psf']; psf['reference'] = ['PSF']
        refs = psf if refs is None else vstack([refs, psf])
        return wcs, refs, errors

    def export(self):
        if self.busy or self.result is None: return
        from .binary_psf import export_measurements, pair_measurements
        try:
            wcs, refs, errors = self.calibration()
            pair_measurements(self.result, wcs, **errors)
        except (OSError, ValueError) as exc:
            messagebox.showerror('Calibration required', str(exc), parent=self.app.root); return
        target = filedialog.asksaveasfilename(parent=self.app.root, title='Name a NEW measurement folder (contains two CSVs)',
            initialdir=Path(self.current_path).parent, initialfile=Path(self.current_path).stem+'_measurements')
        if not target: return
        try:
            folder = export_measurements(target, self.result, wcs, refs, source=self.current_path,
                                         psf_source=self.psf_path, **errors)
            self.status.set(f'Saved reference_stars.csv and binary_measurements.csv in {folder}')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cannot export measurements', str(exc), parent=self.app.root)
