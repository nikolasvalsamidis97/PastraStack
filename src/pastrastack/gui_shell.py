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
        self.rail = ttk.Frame(self, width=104, padding=(8, 18))
        self.rail.grid(row=0, column=0, rowspan=2, sticky='ns', padx=(0, 24))
        self.rail.grid_propagate(False)
        self.rail.columnconfigure(0, weight=1)
        self.rail.rowconfigure(5, weight=1)
        from PIL import Image, ImageTk
        self.brand = ImageTk.PhotoImage(Image.open(Path(__file__).parent/'assets/icon.png').resize((42,42)),master=root)
        help_tip(ttk.Label(self.rail,image=self.brand), 'PastraStack · astronomical imaging').grid(row=0,column=0,pady=(0,38))
        ttk.Label(self.rail,text='WORK',style='Eyebrow.TLabel').grid(row=1,column=0,pady=(0,14))
        self.header = ttk.Frame(self,padding=(4,20,16,20))
        self.header.grid(row=0,column=1,sticky='ew')
        titles = ttk.Frame(self.header)
        titles.pack(side='left')
        ttk.Label(titles,text='PASTRASTACK  /  IMAGING WORKBENCH',style='Eyebrow.TLabel').pack(anchor='w',pady=(0,6))
        self.title = ttk.Label(titles,text='Align and stack',style='PageTitle.TLabel')
        self.title.pack(anchor='w')
        self.notebook = ttk.Notebook(self,style='Workspace.TNotebook')
        self.notebook.grid(row=1,column=1,sticky='nsew',padx=(0,16),pady=(0,16))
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
                title if index==0 else title+' · available after producing or opening a stack')
            button.grid(row=index+2,column=0,sticky='ew',pady=6)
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
        icon=ImageTk.PhotoImage(im.resize((28,28),Image.Resampling.LANCZOS),master=self)
        self._icons[key]=icon
        return icon

    def refresh_navigation(self, _=None):
        if not self.pages:
            return
        selected = self.notebook.select()
        for page,(button,kind) in zip(self.pages,self.buttons):
            active = str(page)==selected
            disabled = self.notebook.tab(page,'state')=='disabled'
            color=self.theme.colors['disabled'] if disabled else self.theme.colors['accent'] if active else self.theme.colors['muted']
            button.configure(image=self._icon(kind,color),style='Selected.Nav.TButton' if active else 'Nav.TButton',
                             state='disabled' if disabled else 'normal')
            if active:
                self.title.configure(text=self.notebook.tab(page,'text'))
