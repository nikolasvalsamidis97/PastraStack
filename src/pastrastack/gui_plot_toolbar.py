"""Figure export/history without computing an invisible mouse-status label."""
from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk


class PlotToolbar(NavigationToolbar2Tk):
    def reset_view(self):
        gestures = getattr(self.canvas, '_pastra_gestures', None)
        if gestures is not None:
            gestures.release(None)
            gestures._finish()
        self.home()

    def save_figure(self, *args):
        # Complete the cached preview before export, without calling Home or
        # autoscaling. Matplotlib then saves the current axis limits/stretch.
        gestures = getattr(self.canvas, '_pastra_gestures', None)
        if gestures is not None:
            gestures.release(None)
            gestures._finish()
        self.canvas.draw()
        return super().save_figure(*args)

    def mouse_move(self, event):
        # These toolbars are hidden; the workspaces supply their own visible
        # controls and Astrometry's ICRS readout. Matplotlib's default handler
        # otherwise formats coordinates and normalizes image values on every
        # pointer event for a label that is never displayed.
        self._update_cursor(event)
