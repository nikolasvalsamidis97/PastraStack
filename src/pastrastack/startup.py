"""Lightweight, responsive desktop startup. All Tk work stays on the main thread."""
from pathlib import Path
import queue
import threading
import time
import sys
import tkinter as tk
from tkinter import messagebox


def _load_interface():
    # Imports/font discovery can be slow on a first launch. Do them while Tk's
    # main loop animates the splash. No figures or widgets are created here.
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from astropy.visualization import ImageNormalize
    from .gui import PastraStackApp
    return PastraStackApp


class _StartupClosed(Exception):
    pass


def open_window(initial_result=None, *, _on_ready=None):
    """Show a loading window immediately, then replace it with the workbench."""
    started = time.perf_counter()
    events = queue.Queue()

    def load():
        try:
            events.put((_load_interface(), None))
        except Exception as exc:
            events.put((None, exc))

    # Native Tk startup also takes time on macOS. Overlap it with imports rather
    # than waiting until the splash is painted before starting either task.
    threading.Thread(target=load, daemon=True, name='pastrastack-startup').start()
    root = tk.Tk()
    root.withdraw()
    splash = tk.Toplevel(root)
    splash.title('Starting PastraStack')
    splash.overrideredirect(True)
    splash.resizable(False, False)
    background = '#10151c'
    splash.configure(background=background, padx=30, pady=20)
    if sys.platform == 'darwin':
        # A borderless splash loses the native window's rounded corners.
        # Keep a lightweight rounded backdrop on a transparent Mac window.
        splash.wm_attributes('-transparent', True)
        splash.configure(background='systemTransparent')
        backdrop = tk.Canvas(splash, background='systemTransparent', highlightthickness=0)
        backdrop.place(x=0, y=0, relwidth=1, relheight=1)
        def rounded_backdrop(event):
            if event.widget is not splash:
                return
            w, h, r = event.width, event.height, 18
            backdrop.delete('all')
            backdrop.create_polygon(r,0,w-r,0,w,0,w,r,w,h-r,w,h,w-r,h,r,h,0,h,0,h-r,0,r,0,0,
                                    smooth=True, splinesteps=20, fill=background, outline='')
        splash.bind('<Configure>', rounded_backdrop)
    icon = None
    try:
        icon = tk.PhotoImage(master=root, file=str(Path(__file__).with_name('assets')/'icon.png'))
        root.iconphoto(True, icon)
        tk.Label(splash, image=icon, background=background).pack()
    except tk.TclError:
        pass  # A missing optional icon must never prevent access to data.
    tk.Label(splash, text='PastraStack', font=('Helvetica', 23, 'bold'),
             foreground='#e6edf5', background=background).pack(pady=(0, 10))
    status = tk.StringVar(value='Loading imaging tools…')
    tk.Label(splash, textvariable=status, font=('Helvetica', 11),
             foreground='#aab8ca', background=background, width=38).pack()
    animation = tk.Canvas(splash, width=120, height=28, background=background,
                          highlightthickness=0)
    animation.pack(pady=(12, 0))
    dots = [animation.create_oval(28+i*24, 10, 36+i*24, 18, fill='#334256', outline='')
            for i in range(3)]
    closed = False
    ticks = 0

    def close():
        nonlocal closed
        closed = True
        root.destroy()

    def animate():
        nonlocal ticks
        if closed or not splash.winfo_exists():
            return
        for i, dot in enumerate(dots):
            animation.itemconfigure(dot, fill='#a1c9f4' if i == ticks % 3 else '#334256')
        ticks += 1
        root.after(160, animate)

    def message(text):
        if closed:
            raise _StartupClosed()
        status.set(text)
        root.update()  # Short main-thread construction phases also repaint.
        if closed:
            raise _StartupClosed()

    def poll():
        if closed:
            return
        try:
            app_type, error = events.get_nowait()
        except queue.Empty:
            root.after(30, poll)
            return
        try:
            if error is not None:
                raise error
            message('Preparing workbench…')
            app = app_type(root, initial_result=initial_result, startup_progress=message)
            root.update_idletasks()
            splash.destroy()
            root.deiconify()
            root.lift()
            root.update_idletasks()
        except _StartupClosed:
            return
        except Exception as exc:
            if not closed:
                messagebox.showerror('Cannot start PastraStack', str(exc), parent=splash)
                close()
            return
        if _on_ready:
            _on_ready(root, app, {'splash_seconds': shown-started,
                                 'ready_seconds': time.perf_counter()-started,
                                 'animation_ticks': ticks})

    splash.protocol('WM_DELETE_WINDOW', close)
    root.protocol('WM_DELETE_WINDOW', close)
    splash.update_idletasks()
    width, height = splash.winfo_reqwidth(), splash.winfo_reqheight()
    splash.geometry(f'+{max(0,(root.winfo_screenwidth()-width)//2)}+'
                    f'{max(0,(root.winfo_screenheight()-height)//2)}')
    splash.update()
    shown = time.perf_counter()
    animate()
    root.after(30, poll)
    root.mainloop()
