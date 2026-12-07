"""Mouse navigation shared by every embedded plot, independent of star selection."""
import numpy as np


class PlotGestures:
    def __init__(self, canvas):
        self.canvas = canvas
        self.drag_axis = None
        self.connections = [canvas.mpl_connect(name, callback) for name, callback in (
            ('button_press_event', self.press), ('button_release_event', self.release),
            ('motion_notify_event', self.motion), ('scroll_event', self.scroll))]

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
            self.canvas.draw_idle()

    def release(self, event):
        if self.drag_axis is not None:
            self.drag_axis.end_pan()
            self.drag_axis = None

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
        self.canvas.draw_idle()


def install_plot_gestures(canvas):
    if not hasattr(canvas, '_pastra_gestures'):
        canvas._pastra_gestures = PlotGestures(canvas)
    return canvas._pastra_gestures
