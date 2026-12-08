"""Figure export/history without computing an invisible mouse-status label."""
from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk


class PlotToolbar(NavigationToolbar2Tk):
    def mouse_move(self, event):
        # These toolbars are hidden; the workspaces supply their own visible
        # controls and Astrometry's ICRS readout. Matplotlib's default handler
        # otherwise formats coordinates and normalizes image values on every
        # pointer event for a label that is never displayed.
        self._update_cursor(event)
