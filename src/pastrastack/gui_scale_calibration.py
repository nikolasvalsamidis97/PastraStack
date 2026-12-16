"""Cluster-to-target scale workflow using the existing Gaia selection viewer."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from .gui_shell import Card
from .gui_tooltips import help_tip
from . import scale_calibration as scales


class ClusterCalibration:
    def __init__(self, owner, parent):
        self.owner, self.target = owner, None
        self.cluster_path = None
        self.applied = {}
        panel = Card(parent, padding=16)
        panel.grid(row=2, column=0, sticky='ew', pady=(24, 0))
        panel.columnconfigure((0, 1), weight=1)
        ttk.Label(panel, text='Cluster pixel scale', style='Section.TLabel').grid(row=0, column=0, columnspan=2, sticky='w')
        for row, col, text, action, tip in [
            (1,0,'Open cluster…',self.open_cluster,'Open a stacked cluster FITS, select stars and Match Gaia. The current target is remembered.'),
            (1,1,'Return to target',self.return_target,'Return to the target without transferring calibration.'),
            (2,0,'Apply to target',self.transfer,'Transfer the measured cluster pixel scale and its uncertainty to the remembered target. North and sky position are not transferred.'),
            (2,1,'Save calibration…',self.save,'Save a reusable .pastracal.json beside the observation folder for same-night discovery.'),
            (3,0,'Import calibration…',self.load,'Import a saved cluster pixel scale into the currently selected target.'),
            (3,1,'Find same-night',self.discover,'Look beside this image and in its parent folders for compatible saved cluster calibrations.')]:
            button = help_tip(ttk.Button(panel, text=text, command=action), tip)
            button.grid(row=row, column=col, sticky='ew', padx=3, pady=4)
            owner.widgets.append(button)
        self.summary = tk.StringVar(value='Scale only · no pointing or north transfer')
        ttk.Label(panel, textvariable=self.summary, wraplength=340).grid(row=4, column=0, columnspan=2, sticky='w', pady=4)

    def header(self):
        h = scales.observation_header(self.owner.current_path, self.owner.header)
        if self.owner.date.get().strip():
            h['DATE-OBS'] = self.owner.date.get().strip()
        return h

    def select(self, path):
        o = self.owner
        path = str(Path(path).resolve())
        o.images.setdefault(path, Path(path).stem)
        o.labels = {f'{i}. {label}': p for i, (p, label) in enumerate(o.images.items(), 1)}
        o.selector.configure(values=list(o.labels))
        o.selected.set(next(k for k, v in o.labels.items() if v == path))
        o.show_selected()
        return o.current_path == path

    def open_cluster(self):
        o = self.owner
        if o.busy:
            return
        from .gui_preferences import observation_directory
        target = self.target if o.current_path == self.cluster_path else o.current_path
        path = filedialog.askopenfilename(parent=o.root, title='Open stacked cluster FITS',
            initialdir=observation_directory(target, o.app.history.start('input')),
            filetypes=[('FITS images', '*.fits *.fit *.fts')])
        if path:
            target = self.target if o.current_path == self.cluster_path else o.current_path
            if self.select(path):
                self.target, self.cluster_path = target, o.current_path
                self.summary.set('Select cluster stars, then Match Gaia; apply or save the resulting scale.')

    def return_target(self):
        if self.target and not self.owner.busy:
            self.select(self.target)

    def profile(self):
        o = self.owner
        if o.solution is None:
            raise ValueError('Match at least three cluster stars with Gaia first.')
        return self.confirm_sampling(scales.create_profile(o.solution, self.header(), o.current_path, o.points))

    def confirm_sampling(self, profile):
        ctx = profile['context']
        if ctx.get('output_scale_known') or not Path(profile['source']).name.upper().startswith('TDRIZZLE_'):
            return profile
        half = messagebox.askyesnocancel(
            'Confirm cluster sampling',
            'This TDRIZZLE cluster image has no OUTSCALE. Was it drizzled to twice the resolution '
            'along each axis?\n\nYes — half-width pixels (standard AstraLux drizzle).\n'
            'No — native pixels.\nCancel — unknown or another sampling.\n\n'
            'Choosing half-width pixels doubles the scale transferred to a native grid.',
            parent=self.owner.root)
        if half is None:
            return None
        # Older profiles with missing OUTSCALE assumed native pixels. Preserve binning.
        factor = 0.5 if half else 1.0
        return dict(profile, context=dict(ctx, output_scale_known=True, confirmed_output_scale=factor,
                                         pixel_factor=ctx['pixel_factor']*factor),
                    detector_scale=profile['detector_scale']/factor,
                    detector_scale_std=profile['detector_scale_std']/factor)

    def review(self, profile):
        issues = scales.compatibility(profile, self.header())
        if issues:
            scale = scales.apply_profile(profile, self.header())['calibration_scale']
            return messagebox.askyesno('Check observing setup', f'Target scale {scale:.8g} arcsec/pixel\n\n' + '\n'.join(issues) +
                '\n\nTransfer only if these images use the same optical setup and the scale is stable. Apply this scale?', parent=self.owner.root)
        return True

    def apply(self, profile):
        if not self.review(profile):
            return
        o = self.owner
        errors = scales.apply_profile(profile, self.header())
        self.applied[o.current_path] = (profile, errors)
        if o.solution is None and o._orientation_hint is None:
            o.scale_hint.set(f"{errors['calibration_scale']:.8g}")
        o.refresh_measurement()
        self.selected()
        o.status.set(o._pair_guidance() if len(o.points) == 2 and o._orientation_hint is None else
                     'Cluster scale applied. Use Measure or PSF fit for angular separation without another Gaia match. Sky position and north are not transferred.')
        binary = getattr(o.app, 'binary', None)
        if binary is not None and binary.current_path == o.current_path:
            binary.show_measurements()

    def selected(self):
        entry = self.applied.get(self.owner.current_path)
        if entry:
            _, errors = entry
            text = f"Cluster scale: {errors['calibration_scale']:.8g} ± {errors['scale_std']:.3g} arcsec/output pixel · scale only"
            self.summary.set(text)
            if self.owner.solution is None:
                self.owner.report.set(text)
            self.owner.save_button.configure(state='normal')
        else:
            self.summary.set('Scale only · no pointing or north transfer')

    def transfer(self):
        try:
            profile = self.profile()
            if profile is None:
                return
            if self.target is None or self.target == self.owner.current_path:
                raise ValueError('Select the target first, then use Open cluster to calibrate a separate image.')
            if self.select(self.target):
                self.apply(profile)
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cluster calibration', str(exc), parent=self.owner.root)

    def save(self):
        try:
            profile = self.profile()
            if profile is None:
                return
            path = filedialog.asksaveasfilename(parent=self.owner.root, title='Save reusable cluster scale',
                initialdir=Path(self.owner.current_path).parent,
                initialfile='cluster_'+profile['context']['date'][:10]+'.pastracal.json',
                defaultextension='.pastracal.json', filetypes=[('PastraStack scale', '*.pastracal.json')])
            if path:
                scales.save_profile(profile, path)
                self.summary.set(f'Saved {Path(path).name}')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cluster calibration', str(exc), parent=self.owner.root)

    def load(self, path=None):
        if self.owner.current_path is None:
            return
        path = path or filedialog.askopenfilename(parent=self.owner.root, title='Import cluster pixel scale',
            initialdir=Path(self.owner.current_path).parent, filetypes=[('PastraStack scale', '*.pastracal.json')])
        if path:
            try:
                profile = self.confirm_sampling(scales.load_profile(path))
                if profile is not None:
                    self.apply(profile)
            except (OSError, ValueError) as exc:
                messagebox.showerror('Cluster calibration', str(exc), parent=self.owner.root)

    def discover(self):
        if self.owner.current_path is None:
            return
        try:
            paths = scales.discover(Path(self.owner.current_path).parent, self.header())
            if len(paths) == 1:
                self.load(paths[0])
            elif paths:
                path = filedialog.askopenfilename(parent=self.owner.root, title='Choose same-night scale calibration',
                    initialdir=paths[0].parent, filetypes=[('PastraStack scale', '*.pastracal.json')])
                if path:
                    self.load(path)
            else:
                self.summary.set('No same-night calibration found nearby. Use Import calibration to browse elsewhere.')
        except (OSError, ValueError) as exc:
            messagebox.showerror('Cluster calibration', str(exc), parent=self.owner.root)

    def save_fits(self, destination):
        profile, _ = self.applied[self.owner.current_path]
        return scales.save_scaled_fits(self.owner.current_path, profile, self.header(), destination)
