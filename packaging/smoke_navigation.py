"""Exercise actual Tk wheel/trackpad/right-drag bindings without observation files."""
import sys
import tkinter as tk
from types import SimpleNamespace

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from pastrastack.gui import PastraStackApp
from pastrastack.gui_plot_gestures import install_plot_gestures


def main():
    root = tk.Tk()
    root.geometry('1000x700')
    errors = []
    root.report_callback_exception = lambda t, v, tb: errors.append(repr(v))
    try:
        sidebar = tk.Canvas(root, width=100, yscrollincrement=20)
        sidebar.pack(side='left', fill='y')
        sidebar.create_rectangle(0, 0, 80, 3000)
        sidebar.configure(scrollregion=sidebar.bbox('all'))
        PastraStackApp.bind_sidebar_wheel(SimpleNamespace(root=root), sidebar)
        fig = Figure(figsize=(8, 6), dpi=100)
        canvas = FigureCanvasTkAgg(fig, master=root)
        widget = canvas.get_tk_widget()
        widget.pack(side='right', fill='both', expand=True)
        ax = fig.subplots()
        data = np.arange(1024.).reshape(32, 32)
        im = ax.imshow(data, origin='lower', interpolation='nearest')
        gestures = install_plot_gestures(canvas)
        root.update(); canvas.draw()
        x, y = ax.transData.transform([16, 16])
        tx, ty = round(x), round(fig.bbox.height-y)
        before = ax.get_xlim()
        delta = 1 if sys.platform == 'darwin' and not gestures._tk9 else 120
        widget.event_generate('<MouseWheel>', x=tx, y=ty, delta=delta)
        root.update()
        assert np.isclose(np.diff(ax.get_xlim())[0], np.diff(before)[0]/1.2)
        if gestures._tk9:
            before = ax.get_xlim()
            widget.event_generate('<TouchpadScroll>', x=tx, y=ty, delta=20)
            root.update()
            assert np.isclose(np.diff(ax.get_xlim())[0], np.diff(before)[0]/1.2)
            # Horizontal-only precision events must not change zoom.
            before = ax.get_xlim()
            widget.event_generate('<TouchpadScroll>', x=tx, y=ty, delta=20 << 16)
            root.update()
            np.testing.assert_array_equal(ax.get_xlim(), before)
            sidebar.yview_moveto(.3)
            before = sidebar.yview()[0]
            sidebar.event_generate('<TouchpadScroll>', x=20, y=100, delta=0x10000-20)
            root.update()
            assert sidebar.yview()[0] > before
            assert sidebar.yview()[0]-before < .02
        before = ax.get_xlim()
        # Aqua's native button numbering is swapped by Matplotlib.
        right = 2 if sys.platform == 'darwin' else 3
        widget.event_generate(f'<ButtonPress-{right}>', x=tx, y=ty)
        widget.event_generate(f'<B{right}-Motion>', x=tx+25, y=ty+15)
        widget.event_generate(f'<ButtonRelease-{right}>', x=tx+25, y=ty+15)
        root.update()
        assert not np.allclose(ax.get_xlim(), before)
        np.testing.assert_allclose(np.diff(ax.get_xlim()), np.diff(before))
        np.testing.assert_array_equal(im.get_array(), data)
        gestures.close()
        assert not errors, errors
        print(f'Tk {root.tk.call("package", "present", "Tk")}: wheel zoom, precision scroll, '
              'right-drag, sidebar scrolling, and unchanged pixels passed.')
    finally:
        root.destroy()


if __name__ == '__main__':
    main()
