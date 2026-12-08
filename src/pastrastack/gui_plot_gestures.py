"""Mouse navigation shared by every embedded plot, independent of star selection."""
import numpy as np


class PlotGestures:
    def __init__(self, canvas):
        self.canvas = canvas
        self.drag_axis = None
        self._widget = getattr(canvas, 'get_tk_widget', lambda: None)()
        self._draw_timer = self._finish_timer = None
        self._pending_axes = set()
        self.connections = [canvas.mpl_connect(name, callback) for name, callback in (
            ('button_press_event', self.press), ('button_release_event', self.release),
            ('motion_notify_event', self.motion), ('scroll_event', self.scroll),
            ('close_event', self.close))]

    def _request_draw(self, ax):
        """Coalesce pointer events and paint only the plot being navigated.

        Repainting an opaque axes interior avoids rerendering neighbouring
        images and recomputing constrained layout for every mouse movement.
        A normal full draw refreshes ticks/layout when the gesture ends.
        Scientific arrays, image resolution and normalization are unchanged.
        """
        self._pending_axes.add(ax)
        if self._widget is None:
            self._draw_pending()
            return
        if self._draw_timer is None:
            self._draw_timer = self._widget.after(16, self._draw_pending)
        if self._finish_timer is not None:
            self._widget.after_cancel(self._finish_timer)
        self._finish_timer = self._widget.after(150, self._finish)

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
            # The opaque axes patch clears the previous image. Draw all its
            # artists at full resolution, then transfer just its interior.
            ax.draw(renderer)
            if not np.allclose(bounds.bounds, ax.bbox.bounds, rtol=0, atol=1e-7):
                self.canvas.draw_idle()
                return
            self.canvas.blit(bounds)

    def _finish(self):
        self._finish_timer = None
        if self._draw_timer is not None:
            self._widget.after_cancel(self._draw_timer)
            self._draw_timer = None
        self._pending_axes.clear()
        self.canvas.draw_idle()

    def close(self, _=None):
        if self._widget is not None:
            for timer in (self._draw_timer, self._finish_timer):
                if timer is not None:
                    self._widget.after_cancel(timer)
        self._draw_timer = self._finish_timer = None
        self._pending_axes.clear()

    def press(self, event):
        if event.inaxes is None:
            return
        widget = getattr(self.canvas, 'get_tk_widget', lambda: None)()
        if widget is not None:
            widget.focus_set()
        if event.button == 3 and event.inaxes.name != '3d':
            self.drag_axis = event.inaxes
            self.drag_axis.start_pan(event.x, event.y, 1)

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
        factor = 1.2 ** -np.clip(event.step, -10, 10)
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


def install_plot_gestures(canvas):
    if not hasattr(canvas, '_pastra_gestures'):
        canvas._pastra_gestures = PlotGestures(canvas)
    return canvas._pastra_gestures
