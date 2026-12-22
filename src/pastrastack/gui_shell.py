"""Presentation components for the imaging workbench; no scientific state."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk

from .gui_tooltips import help_tip


def rounded_card_overlay(fill, scale=3):
    """Shared rounded face and shadow, with transparent outer corners."""
    from PIL import Image, ImageDraw, ImageFilter
    size = 48*scale
    shadow = Image.new('RGBA', (size, size))
    ImageDraw.Draw(shadow).rounded_rectangle((6*scale, 6*scale, 42*scale-1, 42*scale-1),
                                             radius=10*scale, fill=(0, 0, 0, 200))
    overlay = shadow.filter(ImageFilter.GaussianBlur(2.7*scale))
    ImageDraw.Draw(overlay).rounded_rectangle((7*scale, 7*scale, 41*scale-1, 41*scale-1),
                                              radius=9*scale, fill=fill)
    return overlay


class RoundedEntry(tk.Entry):
    """Native editable text and caret inside a rounded, padded field."""
    def __init__(self, parent, **options):
        self.container = ttk.Frame(parent, style='Field.TFrame', padding=(9, 6))
        self.container._appearance_field = True
        options.update(highlightthickness=0, borderwidth=0)
        super().__init__(self.container, **options)
        tk.Entry.pack(self, fill='both', expand=True)
        self.bind('<FocusIn>', lambda _: self.container.state(['focus']), add='+')
        self.bind('<FocusOut>', lambda _: self.container.state(['!focus']), add='+')
        # Geometry belongs to the field, while editing/bindings retain the Entry API.
        for method in ('pack', 'pack_configure', 'pack_forget', 'pack_info',
                       'grid', 'grid_configure', 'grid_forget', 'grid_remove', 'grid_info',
                       'place', 'place_configure', 'place_forget', 'place_info'):
            setattr(self, method, getattr(self.container, method))


class Card(ttk.Frame):
    """Rounded surface with an inset large enough to keep children off corners."""
    def __init__(self, parent, **options):
        options.setdefault('padding', 16)
        super().__init__(parent, style='Card.TFrame', **options)
        self._appearance_surface = True
        self._appearance_card = True


class WorkbenchShell(ttk.Frame):
    """Navigation rail and workspace header around the existing view controllers."""
    def __init__(self, root):
        super().__init__(root)
        self.columnconfigure(1, weight=1)
        self.rowconfigure(1, weight=1)
        self.rail = ttk.Frame(self, width=82, padding=(4, 10))
        self.rail.grid(row=0, column=0, rowspan=2, sticky='ns', padx=(0, 5))
        self.rail.grid_propagate(False)
        self.rail.columnconfigure(0, weight=1)
        self.rail.rowconfigure(5, weight=1)
        from PIL import Image, ImageTk
        self.brand = ImageTk.PhotoImage(Image.open(Path(__file__).parent/'assets/icon.png').resize((32,32)),master=root)
        help_tip(ttk.Label(self.rail,image=self.brand), 'PastraStack · astronomical imaging').grid(row=0,column=0,pady=(0,12))
        self.header = ttk.Frame(self,padding=(4,6,9,5))
        self.header.grid(row=0,column=1,sticky='ew')
        self.header.columnconfigure(1, weight=1)
        self.title = ttk.Label(self.header,text='Align and stack',style='WorkspaceTitle.TLabel')
        self.title.grid(row=0, column=0, padx=(0,12))
        self.layouts = {}
        root.bind('<Escape>', self.escape, add='+')
        self.notebook = ttk.Notebook(self,style='Workspace.TNotebook')
        self.notebook.grid(row=1,column=1,sticky='nsew',padx=(0,8),pady=(0,4))
        self.notebook.bind('<<NotebookTabChanged>>',self.refresh_navigation)
        self.buttons = []
        self.pages = []
        self._icons = {}

    def connect(self, pages, theme):
        self.pages = list(pages)
        self.theme = theme
        for index,(short,title,kind) in enumerate((
            ('Stack','Align and stack','stack'),
            ('Astrometry','Astrometric calibration','astrometry'),
            ('PSF fit','PSF fitting','psf'),
        )):
            button = help_tip(ttk.Button(self.rail,text=short,compound='top',style='Nav.TButton',
                command=lambda index=index:self.notebook.select(self.pages[index])),
                title)
            button.grid(row=index+2,column=0,sticky='ew',pady=3)
            self.buttons.append((button,kind))
        self.refresh_navigation()

    def _icon(self, kind, color):
        from PIL import Image, ImageDraw, ImageTk
        key=(kind,color)
        if key in self._icons:
            return self._icons[key]
        scale=3
        im=Image.new('RGBA',(28*scale,28*scale))
        draw=ImageDraw.Draw(im)
        def line(points):
            draw.line([(int(x*scale),int(y*scale)) for x,y in points],fill=color,width=scale,joint='curve')
        def circle(x,y,r):
            draw.ellipse(((x-r)*scale,(y-r)*scale,(x+r)*scale,(y+r)*scale),outline=color,width=scale)
        if kind=='stack':
            for y in (8,13,18):
                line([(3,y+3),(14,y+9),(25,y+3)])
            line([(3,11),(14,5),(25,11)])
            circle(14,10,1)
        elif kind=='astrometry':
            circle(14,14,9)
            line([(14,1),(14,8)]);line([(14,20),(14,27)])
            line([(1,14),(8,14)]);line([(20,14),(27,14)])
            circle(14,14,2)
        else:
            line([(2,24),(26,24)])
            line([(3,23),(6,21),(8,14),(10,5),(12,14),(14,21),(16,22),(18,15),(20,10),(22,18),(25,23)])
        icon=ImageTk.PhotoImage(im.resize((22,22),Image.Resampling.LANCZOS),master=self)
        self._icons[key]=icon
        return icon

    def refresh_navigation(self, _=None):
        if not self.pages:
            return
        selected = self.notebook.select()
        for name, view in self.layouts.items():
            if name == selected:
                view.actions.grid()
            else:
                view.restore()
                view.actions.grid_remove()
        self.rail.configure(width=max(80, 10+max(b.winfo_reqwidth() for b,_ in self.buttons)))
        for page,(button,kind) in zip(self.pages,self.buttons):
            active = str(page)==selected
            disabled = self.notebook.tab(page,'state')=='disabled'
            color=self.theme.colors['disabled'] if disabled else self.theme.colors['accent'] if active else self.theme.colors['muted']
            button.configure(image=self._icon(kind,color),style='Selected.Nav.TButton' if active else 'Nav.TButton',
                             state='disabled' if disabled else 'normal')
            if active:
                self.title.configure(text='Astrometry' if kind=='astrometry' else self.notebook.tab(page,'text'))


    def escape(self, event):
        if event.widget.winfo_toplevel() != self.winfo_toplevel():
            return
        view = self.layouts.get(self.notebook.select())
        if view and view.focused:
            view.restore()
        elif view and view.current:
            view.show(None)


class WorkspaceLayout:
    """One persistent plot and display panel, with optional task drawers."""
    def __init__(self, app, page):
        self.app, self.page = app, page
        self.shell = app.shell
        self.shell.layouts[str(page)] = self
        self.actions = ttk.Frame(self.shell.header)
        self.actions.grid(row=0,column=1,sticky='ew')
        self.actions.columnconfigure(0, weight=1)
        if str(page) != self.shell.notebook.select():
            self.actions.grid_remove()
        page.columnconfigure(0, weight=1)
        page.rowconfigure(0, weight=1)
        self.body = ttk.Frame(page)
        self.body.grid(row=0,column=0,sticky='nsew')
        self.body.columnconfigure(1, weight=1)
        self.body.rowconfigure(0, weight=1)
        self.card = Card(self.body, padding=10)
        self.card.grid(row=0,column=1,sticky='nsew')
        self.card.rowconfigure(0, weight=1)
        self.card.columnconfigure(2, weight=1)
        self.plot = ttk.Frame(self.card)
        self.plot.grid(row=0,column=2,sticky='nsew',padx=(8,0))
        self.plot.columnconfigure(0, weight=1)
        self.plot.rowconfigure(0, weight=1)
        self.settings_canvas = canvas = tk.Canvas(self.card, width=212, height=1,
            highlightthickness=0, borderwidth=0, yscrollincrement=18)
        canvas.grid(row=0,column=0,sticky='ns',padx=(5,2))
        self.settings = ttk.Frame(canvas, padding=(0,2,6,2))
        self.settings.columnconfigure(0,weight=1)
        win = canvas.create_window((0,0),window=self.settings,anchor='nw')
        bar = ttk.Scrollbar(self.card,orient='vertical',command=canvas.yview)
        canvas.configure(yscrollcommand=bar.set)
        def size(_=None):
            width = max(210,round(210*app.root.ui_font_scale))
            if int(canvas.cget('width')) != width:
                canvas.configure(width=width)
            canvas.itemconfigure(win,width=width)
            canvas.configure(scrollregion=canvas.bbox('all'))
            if self.settings.winfo_reqheight() > canvas.winfo_height():
                bar.grid(row=0,column=1,sticky='ns')
            else:
                bar.grid_remove()
                canvas.yview_moveto(0)
        self.settings.bind('<Configure>',size)
        canvas.bind('<Configure>',size)
        self.drawers = {}
        self.current = None
        self.focused = None
        self.targets = {}
        self.summary = []
        self.after_focus = None
        self.min_plot_width = 490
        self.body.bind('<Configure>', self.position_drawer)
        self.settings_canvas.bind('<Configure>', self.position_drawer, add='+')

    def drawer(self, key, title, width):
        frame = ttk.Frame(self.body, width=width, padding=(4,4))
        frame.base_width = width
        frame.grid_propagate(False)
        frame.rowconfigure(1,weight=1)
        frame.columnconfigure(0,weight=1)
        bar = ttk.Frame(frame,padding=(10,0,6,0))
        bar.grid(row=0,column=0,sticky='ew')
        ttk.Label(bar,text=title,style='Section.TLabel').pack(side='left')
        help_tip(ttk.Button(bar,text='−',width=2,padding=(6,2),command=lambda:self.show(None)),
                 'Minimize this panel. Open it again from the top bar.').pack(side='right')
        inside=ttk.Frame(frame)
        inside.grid(row=1,column=0,sticky='nsew')
        button=ttk.Button(self.actions,text=title,command=lambda:self.show(None if self.current==key else key))
        button.grid(row=0,column=len(self.drawers)+1,padx=(5,0))
        self.drawers[key]=(frame,button)
        self.actions.columnconfigure(len(self.drawers),weight=0)
        return inside,button

    def show(self, key):
        from .gui_theme import set_button_active
        self.current = key
        for name,(frame,button) in self.drawers.items():
            set_button_active(button,name==key)
        self.position_drawer()

    def position_drawer(self, _=None):
        # Keep the plot geometry stable while editing on short, narrow displays.
        # A floating panel covers the right edge, leaving the sliders reachable.
        width = self.body.winfo_width()
        scale = max(1., self.app.root.ui_font_scale/1.08)
        for name,(frame,button) in self.drawers.items():
            if name != self.current or self.focused:
                frame.place_forget()
                frame.grid_remove()
                continue
            available = width - self.settings_canvas.winfo_reqwidth() - 50
            needed = round(frame.base_width*scale)
            if available-needed >= self.min_plot_width*scale:
                frame.place_forget()
                frame.configure(width=needed)
                frame.grid(row=0,column=0,sticky='ns',padx=(0,5))
            else:
                frame.grid_remove()
                frame.place(relx=1,y=0,anchor='ne',width=min(needed,max(320,available)),relheight=1)
                frame.lift()

    def maximize_button(self, parent, name, pane=None):
        button=help_tip(ttk.Button(parent,text='⛶',width=3,padding=(4,3),
            command=lambda:self.maximize(name)), 'Maximize plot. Press Esc to restore.')
        self.targets[name]=(pane,button)
        return button

    def maximize(self, name):
        if self.focused:
            self.restore()
            return
        self.focused=name
        self.show(self.current)
        self.shell.header.grid_remove()
        self.hidden=[w for w in self.summary if w.winfo_manager()=='grid']
        for w in self.hidden:
            w.grid_remove()
        for key,(pane,button) in self.targets.items():
            if key==name:
                button.configure(text='Restore',width=7)
            elif pane is not None:
                pane.grid_remove()
        if self.after_focus:
            self.after_focus(name)

    def restore(self):
        if not self.focused:
            return
        self.focused=None
        self.shell.header.grid()
        self.show(self.current)
        for w in self.hidden:
            w.grid()
        for pane,button in self.targets.values():
            button.configure(text='⛶',width=3)
            if pane is not None:
                pane.grid()
        if self.after_focus:
            self.after_focus(None)
