"""Mouse navigation shared by every embedded plot, independent of star selection."""
import sys
import numpy as np


class PlotGestures:
    def __init__(self, canvas, mirror_parent=None, mirror_grid=None):
        from .gui_navigation_raster import NavigationRaster
        self.canvas = canvas
        self._raster = NavigationRaster()
        self.drag_axis = None
        self._widget = getattr(canvas, 'get_tk_widget', lambda: None)()
        self._tk9 = self._widget is not None and int(str(self._widget.tk.call('package', 'present', 'Tk')).split('.')[0]) >= 9
        self._touchpad_binding = (self._widget.bind('<TouchpadScroll>', self._touchpad, add='+')
                                  if self._tk9 and not self._widget.bind('<TouchpadScroll>') else None)
        from .gui_plot_view import PlotView
        self.view = PlotView(canvas, self._widget, mirror_parent, mirror_grid)
        self._draw_timer = self._finish_timer = self._view_draw_timer = None
        self._pending_axes = set()
        self.connections = [canvas.mpl_connect(name, callback) for name, callback in (
            ('button_press_event', self.press), ('button_release_event', self.release),
            ('motion_notify_event', self.motion), ('scroll_event', self.scroll),
            ('close_event', self.close), ('draw_event', self._drawn))]

    def _drawn(self, event):
        if event.canvas is self.canvas:
            if self.view.sync():
                # Tk's current idle draw still owns its pending-draw token.
                # Schedule after it returns, or a rebuilt mirrored image can
                # retain the old visible pixels until the next interaction.
                if self._widget is None:
                    self.canvas.draw_idle()
                elif self._view_draw_timer is None:
                    self._view_draw_timer = self._widget.after_idle(self._redraw_view)
            self._raster.prepare(self.canvas.figure)

    def _redraw_view(self):
        self._view_draw_timer = None
        self.canvas.draw_idle()

    def _touchpad(self, event):
        # Tk 9 sends precise devices (trackpads/Magic Mouse) as a separate
        # event, which older Matplotlib Tk backends do not forward.
        from matplotlib.backend_bases import MouseEvent
        _, dy = self._widget.tk.call('tk::PreciseScrollDeltas', event.delta)
        x = self._widget.canvasx(event.x)
        y = self.canvas.figure.bbox.height - self._widget.canvasy(event.y)
        if dy:
            MouseEvent('scroll_event', self.canvas, x, y, step=float(dy)/20)._process()
        return 'break'

    def _request_draw(self, ax):
        """Coalesce pointer events and paint only the plot being navigated.

        Repainting an opaque axes interior avoids rerendering neighbouring
        images and recomputing constrained layout for every mouse movement.
        A normal full draw refreshes ticks/layout when the gesture ends.
        A cached colour texture makes image navigation independent of repeated
        stretch calculations. Scientific arrays/normalization are unchanged;
        normal image interpolation and ticks return on the final full draw.
        """
        self._pending_axes.add(ax)
        if self._widget is None:
            self._draw_pending()
            return
        if self._draw_timer is None:
            self._draw_timer = self._widget.after(1, self._draw_pending)
        if self._finish_timer is not None:
            self._widget.after_cancel(self._finish_timer)
        self._finish_timer = self._widget.after(250, self._finish)

    def _draw_pending(self):
        self._draw_timer = None
        axes, self._pending_axes = self._pending_axes, set()
        renderer = getattr(self.canvas, 'renderer', None)
        figure = self.canvas.figure
        # Shared axes can change other panels too. Keep their usual full draw,
        # as well as transparent axes and the built-in 3-D navigation.
        fast = renderer is not None and self.canvas.supports_blit and all(
            ax in figure.axes and ax.get_visible() and ax.name != '3d'
            and ax.axison and ax.get_frame_on() and ax.patch.get_visible()
            and ax.patch.get_facecolor()[3] == 1
            and len(ax.get_shared_x_axes().get_siblings(ax)) == 1
            and len(ax.get_shared_y_axes().get_siblings(ax)) == 1
            for ax in axes)
        if not fast:
            self.canvas.draw_idle()
            return
        for ax in axes:
            bounds = ax.bbox.frozen()
            # Paint the cached image and live overlays, then transfer only this
            # interior. Other plots use the ordinary Matplotlib artist draw.
            if not self._raster.draw(ax, renderer):
                ax.draw(renderer)
            if not np.allclose(bounds.bounds, ax.bbox.bounds, rtol=0, atol=1e-7):
                self.canvas.draw_idle()
                return
            self.canvas.blit(bounds)

    def _finish(self):
        if self._finish_timer is not None:
            self._widget.after_cancel(self._finish_timer)
        self._finish_timer = None
        if self._draw_timer is not None:
            self._widget.after_cancel(self._draw_timer)
            self._draw_timer = None
        self._pending_axes.clear()
        self.canvas.draw_idle()

    def close(self, _=None):
        self._raster.clear()
        if self._widget is not None:
            if self._touchpad_binding is not None:
                from tkinter import TclError
                try:
                    self._widget.unbind('<TouchpadScroll>', self._touchpad_binding)
                except TclError:
                    pass  # The canvas may already be inside its Destroy event.
                self._touchpad_binding = None
            for timer in (self._draw_timer, self._finish_timer, self._view_draw_timer):
                if timer is not None:
                    self._widget.after_cancel(timer)
        self._draw_timer = self._finish_timer = self._view_draw_timer = None
        self._pending_axes.clear()

    def press(self, event):
        if event.inaxes is None:
            return
        widget = getattr(self.canvas, 'get_tk_widget', lambda: None)()
        if widget is not None:
            widget.focus_set()
        # Aqua Tk versions differ in native buttons 2/3, and Matplotlib swaps
        # them on every Mac. Accept both secondary buttons (also middle-drag).
        if event.button in (2, 3) and event.inaxes.name != '3d':
            self._remember_home()
            self.drag_axis = event.inaxes
            self.drag_axis.start_pan(event.x, event.y, 1)

    def _remember_home(self):
        toolbar = getattr(self.canvas, 'toolbar', None)
        if toolbar is not None and toolbar._nav_stack() is None:
            toolbar.push_current()

    def motion(self, event):
        if self.drag_axis is not None and self.drag_axis in self.canvas.figure.axes:
            self.drag_axis.drag_pan(1, None, event.x, event.y)
            self._request_draw(self.drag_axis)

    def release(self, event):
        if self.drag_axis is not None:
            self.drag_axis.end_pan()
            self.drag_axis = None
            if self._finish_timer is not None:
                self._widget.after_cancel(self._finish_timer)
            self._finish()

    def scroll(self, event):
        ax = event.inaxes
        if ax is None or not event.step:
            return
        self._remember_home()
        step = event.step
        if sys.platform == 'darwin' and self._widget is not None and not self._tk9:
            # Aqua Tk 8 reports one unit per notch, whereas Matplotlib divides
            # by Windows' 120. Correct real Tk wheel events, not synthetic steps.
            native = getattr(event, 'guiEvent', None)
            if native is not None and hasattr(native, 'delta'):
                step = native.delta
        self.view.clamp(ax)
        factor = self.view.zoom_factor(ax, 1.2 ** -np.clip(step, -10, 10))
        if ax.name == '3d':
            for get, set_ in ((ax.get_xlim3d, ax.set_xlim3d), (ax.get_ylim3d, ax.set_ylim3d),
                              (ax.get_zlim3d, ax.set_zlim3d)):
                lo, hi = get(); centre = (lo + hi) / 2
                set_(centre + (lo-centre)*factor, centre + (hi-centre)*factor)
        elif event.xdata is not None and event.ydata is not None:
            # Transform into axis coordinates so logarithmic and inverted axes
            # retain the cursor position just as linear images do.
            for axis, limits, setter, centre in (
                    (ax.xaxis, ax.get_xlim(), ax.set_xlim, event.xdata),
                    (ax.yaxis, ax.get_ylim(), ax.set_ylim, event.ydata)):
                transform = axis.get_transform()
                values = transform.transform(np.asarray([*limits, centre]))
                result = transform.inverted().transform(values[2] + (values[:2]-values[2])*factor)
                if np.isfinite(result).all() and result[0] != result[1]:
                    setter(result)
        self._request_draw(ax)


def install_plot_gestures(canvas, *, mirror_parent=None, mirror_grid=None):
    if not hasattr(canvas, '_pastra_gestures'):
        canvas._pastra_gestures = PlotGestures(canvas, mirror_parent, mirror_grid)
    return canvas._pastra_gestures
