"""Display-only mirroring and bounded image viewports for embedded figures."""
import numpy as np


MAX_VIEW_FACTOR = 5.


def image_bounds(ax):
    """Image footprint in axes coordinates, including a north-up artist transform."""
    boxes = []
    for artist in ax.images:
        if not artist.get_visible():
            continue
        left, right, bottom, top = artist.get_extent()
        corners = np.array([[left, bottom], [left, top], [right, bottom], [right, top]])
        corners = (artist.get_transform() - ax.transData).transform(corners)
        if np.isfinite(corners).all():
            boxes.append([corners.min(axis=0), corners.max(axis=0)])
    if boxes:
        return np.array([np.min(boxes, axis=(0, 1)), np.max(boxes, axis=(0, 1))]).T
    if ax.name == '3d' and ax.collections:
        # Surface data bounds stay fixed while Axes3D's view limits pan/zoom.
        xy = ax.xy_dataLim.get_points()
        z = ax.zz_dataLim.intervalx
        return np.array([[xy[0, 0], xy[1, 0]], [xy[0, 1], xy[1, 1]], z])
    return None


class PlotView:
    def __init__(self, canvas, widget=None, mirror_parent=None, mirror_grid=None):
        self.canvas = canvas
        self.mirrored = False
        self.on_mirror = None
        self.show_axes = None
        self.button = None
        if widget is not None:
            from tkinter import ttk
            from .gui_tooltips import help_tip
            if mirror_parent is None:
                # This footer shares scarce height with the image on small
                # displays. Keep it as compact as a native plot toolbar.
                mirror_parent = ttk.Frame(widget.master, padding=(4, 0), style='Panel.TFrame')
                mirror_parent.pack(side='bottom', fill='x',
                                   **({'before': widget} if widget.winfo_manager() == 'pack' else {}))
            self.button = help_tip(ttk.Button(mirror_parent, text='Mirror', style='Panel.TButton', padding=(10, 0),
                                              command=self.toggle_mirror),
                'Mirror the image x axis for display only. Markers follow the image; '
                'saved pixels, fitted positions and sky calibration stay unchanged.')
            if mirror_grid is not None:
                self.button.grid(**mirror_grid)
            else:
                self.button.pack(side='right')

    def axes(self):
        return [ax for ax in self.canvas.figure.axes if image_bounds(ax) is not None]

    def toggle_mirror(self):
        self.mirrored = not self.mirrored
        self.sync()
        if self.on_mirror is not None:
            self.on_mirror()
        # History from the opposite display direction must not undo the toggle.
        toolbar = getattr(self.canvas, 'toolbar', None)
        if toolbar is not None:
            toolbar.update()
            toolbar.push_current()
        self.canvas.draw_idle()

    def sync(self):
        """Reapply display state after clearing axes, loading an image or Home."""
        changed = False
        axes = self.axes()
        for ax in axes:
            if self.show_axes is not None and ax.name != '3d' and ax.axison != self.show_axes():
                ax.set_axis_on() if self.show_axes() else ax.set_axis_off()
                changed = True
            if ax.xaxis_inverted() != self.mirrored:
                ax.invert_xaxis()
                changed = True
            changed |= self.clamp(ax)
        if self.button is not None:
            from .gui_theme import set_button_active
            self.button.configure(text='Mirror: on' if self.mirrored else 'Mirror')
            set_button_active(self.button, self.mirrored)
            self.button.configure(state='normal' if axes else 'disabled')
        return changed

    @staticmethod
    def clamp(ax):
        bounds = image_bounds(ax)
        if bounds is None:
            return False
        getters = [ax.get_xlim, ax.get_ylim]
        setters = [ax.set_xlim, ax.set_ylim]
        if len(bounds) == 3:
            getters.append(ax.get_zlim3d)
            setters.append(ax.set_zlim3d)
        changed = False
        for interval, get, set_ in zip(bounds, getters, setters):
            extent = abs(interval[1]-interval[0])
            limits = np.array(get())
            span = abs(limits[1]-limits[0])
            maximum = MAX_VIEW_FACTOR*extent
            if np.isfinite(maximum) and maximum > 0 and span > maximum*(1+1e-12):
                centre = np.mean(limits)
                set_(centre + (limits-centre)*(maximum/span))
                changed = True
        return changed

    @staticmethod
    def zoom_factor(ax, requested):
        """Clamp before zooming so the pointer stays anchored at the limit."""
        bounds = image_bounds(ax)
        if bounds is None or requested <= 1:
            return requested
        limits = [ax.get_xlim(), ax.get_ylim()]
        if len(bounds) == 3:
            limits.append(ax.get_zlim3d())
        ratios = [MAX_VIEW_FACTOR*abs(b[1]-b[0])/abs(v[1]-v[0])
                  for b, v in zip(bounds, limits) if b[1] != b[0] and v[1] != v[0]]
        return min(requested, max(1., min(ratios))) if ratios else requested
