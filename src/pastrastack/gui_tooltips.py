"""Small, non-focus-stealing help popups for mouse and keyboard users."""

import tkinter as tk


class Tooltip:
    def __init__(self, widget, text, delay=450):
        self.widget, self.text, self.delay = widget, text, delay
        self.timer = self.window = None
        for event in ('<Enter>', '<FocusIn>'):
            widget.bind(event, self.schedule, add='+')
        for event in ('<Leave>', '<FocusOut>', '<ButtonPress>', '<KeyPress>', '<Destroy>'):
            widget.bind(event, self.hide, add='+')

    def schedule(self, _=None):
        self.hide()
        self.timer = self.widget.after(self.delay, self.show)

    def show(self):
        self.timer = None
        if not self.widget.winfo_exists() or not self.widget.winfo_viewable():
            return
        text = self.text() if callable(self.text) else self.text
        if not text:
            return
        popup = self.window = tk.Toplevel(self.widget)
        popup.withdraw()
        popup.overrideredirect(True)
        try:
            popup.tk.call('::tk::unsupported::MacWindowStyle', 'style', popup._w,
                          'help', 'noActivates')
        except tk.TclError:
            pass  # The nonactivating help style is specific to macOS.
        popup.attributes('-topmost', True)
        colors = getattr(self.widget._root(), 'appearance_colors', None)
        tk.Label(popup, text=text, justify='left', wraplength=350,
                 background=colors['field'] if colors else '#ffffff',
                 foreground=colors['fg'] if colors else '#172536', relief='flat', borderwidth=0,
                 padx=9, pady=7, font='TkSmallCaptionFont').pack()
        popup.update_idletasks()
        x = self.widget.winfo_rootx()
        y = self.widget.winfo_rooty()+self.widget.winfo_height()+5
        x = max(0, min(x, self.widget.winfo_screenwidth()-popup.winfo_reqwidth()-8))
        if y+popup.winfo_reqheight() > self.widget.winfo_screenheight()-8:
            y = max(0, self.widget.winfo_rooty()-popup.winfo_reqheight()-5)
        popup.geometry(f'+{x}+{y}')
        popup.deiconify()

    def hide(self, _=None):
        if self.timer is not None:
            self.widget.after_cancel(self.timer)
            self.timer = None
        if self.window is not None:
            self.window.destroy()
            self.window = None


def help_tip(widget, text):
    widget.help_tip = Tooltip(widget, text)
    return widget
