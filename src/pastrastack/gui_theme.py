"""Workbench surfaces and red observation mode; light palette retained for archival use."""

import tkinter as tk
from tkinter import ttk, font as tkfont
from weakref import WeakKeyDictionary

LIGHT = dict(bg='#eaf0f6', surface='#ffffff', field='#ffffff', fg='#202c40', muted='#586980',
             button='#e4ecf7', border='#b1bfd2', active='#eaf0fc', selected='#dbe7ff', disabled='#8c98ab',
             accent='#4263eb', primary='#4263eb', on_accent='#ffffff', plot='#ffffff')
DARK = dict(bg='#171b22', surface='#222832', field='#181e27', fg='#e5ebf0', muted='#a5afbb',
            button='#2c3541', border='#394450', active='#354552', selected='#203f48', disabled='#687581',
            accent='#4bd2cb', primary='#246f76', on_accent='#f3ffff', plot='#222832')
RED = dict(bg='#100202', surface='#190404', field='#200606', fg='#d56b6b', muted='#b05a5a',
           button='#411212', border='#763131', active='#421010', selected='#6e2020', disabled='#6f3434',
           accent='#d56b6b', primary='#6e2020', on_accent='#f0aaaa', plot='#100202')
PALETTES = {'light': LIGHT, 'dark': DARK, 'observation': RED}


def set_button_active(button, active):
    """Preserve the surface behind rounded corners when toggling a button."""
    prefix = 'Panel.' if str(button.cget('style')).startswith('Panel.') else ''
    button.configure(style=prefix + ('Active.TButton' if active else 'TButton'))


class ObservationTheme:
    """Keep the observation API while applying a complete palette to every mode."""
    def __init__(self, root):
        self.root, self.enabled, self.mode = root, False, 'dark'
        self.style = ttk.Style(root)
        self.palettes = {key: value.copy() for key, value in PALETTES.items()}
        from .gui_appearance import appearance_values
        self.appearance = appearance_values(getattr(root, 'ui_appearance', {}))
        root.ui_font_scale = self.appearance['font_size'] / 12
        self.palettes['dark'].update(bg=self.appearance['background'], surface=self.appearance['panels'],
                                     plot=self.appearance['panels'], field=self.appearance['fields'])
        self._palette_images = {}
        self._repaint_images = None
        self.font_sizes = WeakKeyDictionary()
        self.tick_font_sizes = WeakKeyDictionary()
        self.widgets, self.artists = WeakKeyDictionary(), WeakKeyDictionary()
        self.text_colors = WeakKeyDictionary()
        self._images = []
        self.copy_icons = {}
        from .gui_fonts import ui_family
        self.family = ui_family(root)
        self.themes = {}
        from matplotlib.colors import LinearSegmentedColormap
        self.cmap = LinearSegmentedColormap.from_list('pastrastack_observation', ['#000000', '#d53b3b'])
        for mode, colors in self.palettes.items():
            image_start = len(self._images)
            name = f'pastrastack_{mode}_{id(self)}'
            self.style.theme_create(name, parent='clam')
            self.style.theme_use(name)
            self._build_palette(colors)
            self.copy_icons[mode] = self._image(colors['fg'],kind='copy')
            self.themes[mode] = name
            self._palette_images[mode] = self._images[image_start:]
        self.normal_theme, self.red_theme = self.themes['light'], self.themes['observation']
        self.style.theme_use(self.themes['dark'])
        root.appearance_colors = self.palettes['dark']
        root.observation_colors = None

    @property
    def colors(self):
        return self.palettes.get(getattr(self,'mode','light'),LIGHT)

    def _photo(self, pixels):
        from PIL import ImageTk
        if self._repaint_images is not None:
            image = next(self._repaint_images)
            image.paste(pixels)
        else:
            image = ImageTk.PhotoImage(pixels, master=self.root)
            self._images.append(image)
        return image

    def customize(self, values):
        from .gui_appearance import appearance_values
        self.appearance = appearance_values(values)
        self.root.ui_font_scale = self.appearance['font_size'] / 12
        self.palettes['dark'].update(bg=self.appearance['background'], surface=self.appearance['panels'],
                                     plot=self.appearance['panels'], field=self.appearance['fields'])
        for mode, colors in self.palettes.items():
            self.style.theme_use(self.themes[mode])
            self._repaint_images = iter(self._palette_images[mode])
            try:
                self._build_palette(colors)
                self._image(colors['fg'], kind='copy')
            finally:
                self._repaint_images = None
        self.apply(self.mode)

    def _image(self, fill, border=None, *, kind='button', selected=False):
        # Code-drawn, antialiased controls. Nine-slice borders keep corners round
        # at arbitrary button widths and Tk display scaling; no OS theme assets.
        from PIL import Image, ImageDraw, ImageTk
        # Tk replicates the middle of nine-slice images; it does not scale it.
        # Tiny 8–16 px centres caused thousands of CoreGraphics draws for a
        # single hover on a large Retina window. Keep corners at their original
        # size but use roomy, uniform centres and explicit element minimums.
        nominal = ((36,22) if kind=='switch' else (20,20) if kind in
                   ('check','radio','slider','copy','arrow') else (24,6) if kind=='progress'
                   else (48,48) if kind=='card' else (12,24) if kind=='scroll_v'
                   else (24,12) if kind=='scroll_h' else (12,24) if kind=='scroll_track_v'
                   else (24,12) if kind=='scroll_track_h' else (3,32) if kind=='sash' else (24,24))
        width,height = {'card':(48,48), 'button':(128,48), 'tab':(128,40),
                        'notebook':(256,256),
                        'track':(256,24), 'vertical_track':(24,256),
                        'scroll_v':(12,128), 'scroll_h':(128,12),
                        'scroll_track_v':(12,128), 'scroll_track_h':(128,12),
                        'progress':(256,6)}.get(kind,nominal)
        scale=3
        im=Image.new('RGB' if kind=='card' else 'RGBA',(width*scale,height*scale),self._drawing_bg if kind=='card' else (0,0,0,0))
        draw=ImageDraw.Draw(im)
        def box(coords,radius,color,outline=None):
            draw.rounded_rectangle(tuple(int(x*scale) for x in coords), radius=radius*scale,
                                   fill=color,outline=outline,width=scale)
        if kind=='card':
            from PIL import ImageFilter
            shadow = Image.new('RGBA', im.size)
            # Symmetric bounds (including the last raster pixel) give every
            # edge the same seven-pixel fade, with no offset drop shadow.
            ImageDraw.Draw(shadow).rounded_rectangle((6*scale,6*scale,(width-6)*scale-1,(height-6)*scale-1),
                                                     radius=10*scale, fill=(0,0,0,200))
            shadow = shadow.filter(ImageFilter.GaussianBlur(2.7*scale))
            im = Image.alpha_composite(im.convert('RGBA'), shadow)
            ImageDraw.Draw(im).rounded_rectangle((7*scale,7*scale,(width-7)*scale-1,(height-7)*scale-1),
                                                 radius=9*scale, fill=fill)
        elif kind in ('scroll_track_h','scroll_track_v'):
            from PIL import ImageFilter
            shadow = Image.new('RGBA', im.size)
            ImageDraw.Draw(shadow).rounded_rectangle((2*scale,2*scale,width*scale-2*scale-1,height*scale-2*scale-1),
                                                     radius=4*scale, fill=(0,0,0,200))
            im = shadow.filter(ImageFilter.GaussianBlur(1.5*scale))
        elif kind in ('scroll_h','scroll_v'):
            # Narrow thumb floats within the matching shaded track.
            coords = (3,2,width-3,height-2) if kind=='scroll_v' else (2,3,width-2,height-3)
            box(coords,3,fill)
        elif kind=='sash':
            box((0,0,width-1,height-1),1.5,fill)
        elif kind=='track':
            box((0,11,width,13),1,fill)
        elif kind=='vertical_track':
            box((11,0,13,height),1,fill)
        elif kind=='progress':
            box((0,1,width,5),2,fill)
        elif kind=='switch':
            box((1,2,35,20),9,fill)
            x=25 if selected else 11
            draw.ellipse(((x-7)*scale,4*scale,(x+7)*scale,18*scale),fill=border)
        elif kind=='check':
            box((2,2,18,18),4,fill,border)
            if selected:
                draw.line([(6*scale,10*scale),(9*scale,13*scale),(15*scale,7*scale)],fill=self._drawing_fg,width=2*scale,joint='curve')
        elif kind=='radio':
            draw.ellipse((2*scale,2*scale,18*scale,18*scale),fill=fill,outline=border,width=scale)
            if selected: draw.ellipse((7*scale,7*scale,13*scale,13*scale),fill=self._drawing_fg)
        elif kind=='slider':
            draw.ellipse((3*scale,3*scale,17*scale,17*scale),fill=fill,outline=border,width=scale)
        elif kind=='arrow':
            draw.polygon([(6*scale,8*scale),(10*scale,12*scale),(14*scale,8*scale)],fill=fill)
        elif kind=='copy':
            draw.rounded_rectangle((3*scale,3*scale,12*scale,13*scale),radius=scale,outline=fill,width=scale)
            draw.rounded_rectangle((7*scale,7*scale,16*scale,17*scale),radius=scale,
                                   fill=(0,0,0,0),outline=fill,width=scale)
        elif kind=='tab':
            box((1,1,width-1,height-1),7,fill,border)
        else:
            box((1,1,width-1,height-1),7,fill,border)
        image=self._photo(im.resize((width,height),Image.Resampling.LANCZOS))
        image.element_size = nominal
        return image

    def _build_palette(self,p):
        s=self.style
        elements = set(s.element_names())
        def create_element(name, *args, **kwargs):
            if name not in elements:
                s.element_create(name, *args, **kwargs)
                elements.add(name)
        self._drawing_bg=p['bg']
        def image_element(name, image, *states, **options):
            width,height = image.element_size
            create_element(name,'image',image,*states,width=width,height=height,**options)
        from .gui_fonts import ui_font
        def font(size, *style):
            return ui_font(self.root, self.family, size, *style)
        s.configure('.',font=font(12),background=p['bg'],foreground=p['fg'],
                    bordercolor=p['border'],lightcolor=p['border'],darkcolor=p['border'],
                    troughcolor=p['border'],selectbackground=p['selected'],selectforeground=p['fg'],
                    focuscolor=p['accent'],borderwidth=0)
        for name in ('TFrame','TLabel','TCheckbutton','TRadiobutton','TPanedwindow','TNotebook'):
            s.configure(name,background=p['bg'],foreground=p['fg'])
        s.configure('Small.TLabel',font=font(11),foreground=p['muted'])
        s.configure('Header.TLabel',font=font(22,'bold'))
        s.configure('PageTitle.TLabel',font=font(24),foreground=p['fg'])
        s.configure('Eyebrow.TLabel',font=font(9,'bold'),foreground=p['muted'])
        s.configure('Section.TLabel',font=font(14))
        from PIL import ImageTk
        # Small corner masks avoid expensive full-panel bitmap rendering.
        for prefix, backdrop in [('Card', p['bg']), ('Inset.Card', p['plot'])]:
            previous = self._drawing_bg
            self._drawing_bg = backdrop
            card = self._image(p['surface'], p['surface'], kind='card')
            self._drawing_bg = previous
            pixels = ImageTk.getimage(card)
            corners = {}
            for name, box in [('nw',(0,0,16,16)),('ne',(32,0,48,16)),
                              ('sw',(0,32,16,48)),('se',(32,32,48,48))]:
                corner = self._photo(pixels.crop(box))
                corners[name] = prefix+'.'+name
                create_element(corners[name], 'image', corner)
            # Only small corner tiles and thin edge strips are painted. Avoid
            # full-panel shadow bitmaps or resize/hover redraw callbacks.
            for side, box, size in [('left',(0,16,16,32),(16,256)),
                                    ('right',(32,16,48,32),(16,256)),
                                    ('top',(16,0,32,8),(256,8)),
                                    ('bottom',(16,40,32,48),(256,8))]:
                edge = self._photo(pixels.crop(box).resize(size))
                create_element(prefix+'.'+side, 'image', edge,
                               width=16 if side in ('left','right') else 32,
                               height=32 if side in ('left','right') else 8)
            s.layout(prefix+'.TFrame', [('Frame.border', {'sticky':'nsew','children':[
                (prefix+'.left', {'side':'left','sticky':'ns','children':[
                    (corners['nw'],{'side':'top'}),(corners['sw'],{'side':'bottom'})]}),
                (prefix+'.right', {'side':'right','sticky':'ns','children':[
                    (corners['ne'],{'side':'top'}),(corners['se'],{'side':'bottom'})]}),
                (prefix+'.top',{'side':'top','sticky':'ew'}),
                (prefix+'.bottom',{'side':'bottom','sticky':'ew'})]})])
            s.configure(prefix+'.TFrame', background=p['surface'], borderwidth=0)

        s.configure('TLabelframe',background=p['bg'],borderwidth=0,relief='flat')
        s.configure('TLabelframe.Label',background=p['bg'],foreground=p['muted'],font=font(12,'bold'))
        for name,fill,fg in [('TButton',p['button'],p['fg']),('Primary.TButton',p['primary'],p['on_accent']),
                             ('Active.TButton',p['selected'],p['fg'])]:
            element=name+'.rounded'
            default=self._image(fill,p['border'] if name=='TButton' else fill)
            hover=self._image(p['active'] if name=='TButton' else p['primary'],p['accent'])
            pressed=self._image(p['selected'],p['accent'])
            focus=self._image(fill,p['accent'])
            disabled=self._image(p['bg'],p['border'])
            image_element(element,default,('disabled',disabled),('pressed',pressed),
                             ('active',hover),('focus',focus),border=8,padding=0,sticky='nsew')
            s.layout(name,[(element,{'sticky':'nsew','children':[
                ('Button.padding',{'sticky':'nsew','children':[('Button.label',{'sticky':'nsew'})]})]})])
            s.configure(name,padding=(12,8),anchor='center',background=p['bg'],foreground=fg)
            s.map(name,foreground=[('disabled',p['disabled']),('pressed',p['fg']),('!disabled',fg)])
        for name,fill in [('Nav.TButton',p['bg']),('Selected.Nav.TButton',p['selected'])]:
            element=name+'.tile'
            normal=self._image(fill,fill)
            hover=self._image(p['active'],p['active'])
            focus=self._image(fill,p['accent'])
            image_element(element,normal,('disabled',normal),('active',hover),('focus',focus),border=8,sticky='nsew')
            s.layout(name,[(element,{'sticky':'nsew','children':[('Button.padding',{'sticky':'nsew','children':[('Button.label',{'sticky':'nsew'})]})]})])
            s.configure(name,padding=(3,14),font=font(10),anchor='center',background=p['bg'])
            s.map(name,foreground=[('disabled',p['disabled']),('!disabled',p['accent'] if name.startswith('Selected') else p['muted'])])
        for kind,name in [('check','TCheckbutton'),('radio','TRadiobutton')]:
            self._drawing_fg=p['on_accent']
            off=self._image(p['field'],p['border'],kind=kind)
            on=self._image(p['primary'],p['primary'],kind=kind,selected=True)
            focus=self._image(p['field'],p['accent'],kind=kind)
            disabled=self._image(p['bg'],p['border'],kind=kind)
            self._drawing_fg=p['disabled']
            disabled_on=self._image(p['selected'],p['border'],kind=kind,selected=True)
            element=name+'.modern'
            image_element(element,off,('disabled','selected',disabled_on),('disabled',disabled),
                             ('selected',on),('focus',focus),('active',focus))
            s.layout(name,[('Checkbutton.padding',{'sticky':'nsew','children':[
                (element,{'side':'left','sticky':''}),('Checkbutton.label',{'side':'left','sticky':'w'})]})])
            s.configure(name,padding=(0,3))
            s.map(name,foreground=[('disabled',p['disabled']),('!disabled',p['fg'])])
        off=self._image(p['border'],p['surface'],kind='switch')
        on=self._image(p['primary'],p['on_accent'],kind='switch',selected=True)
        image_element('Appearance.indicator',off,('selected',on))
        s.layout('ObservationSwitch.TCheckbutton',[('Checkbutton.padding',{'sticky':'nsew','children':[
            ('Appearance.indicator',{'side':'right','sticky':''}),('Checkbutton.label',{'side':'left','sticky':'w'})]})])
        s.configure('ObservationSwitch.TCheckbutton',padding=(10,4))
        s.map('ObservationSwitch.TCheckbutton',foreground=[('disabled',p['disabled']),('focus',p['accent']),('!disabled',p['fg'])])
        # Flat fields preserve native keyboard/dropdown behaviour.
        for name in ('TEntry','TCombobox','TSpinbox'):
            s.configure(name,fieldbackground=p['field'],background=p['field'],foreground=p['fg'],
                        insertcolor=p['fg'],arrowcolor=p['muted'],borderwidth=1,padding=6,
                        bordercolor=p['border'],lightcolor=p['border'],darkcolor=p['border'],
                        arrowsize=12,relief='flat')
            s.map(name,fieldbackground=[('disabled',p['bg']),('readonly',p['field'])],
                  foreground=[('disabled',p['disabled']),('!disabled',p['fg'])],
                  bordercolor=[('focus',p['accent'])],lightcolor=[('focus',p['accent'])],darkcolor=[('focus',p['accent'])],
                  selectbackground=[('!disabled',p['selected'])],selectforeground=[('!disabled',p['fg'])])
        field=self._image(p['field'],p['field'])
        focused=self._image(p['field'],p['accent'])
        image_element('Field.rounded',field,('focus',focused),border=8,sticky='nsew')
        s.layout('Field.TFrame',[('Field.rounded',{'sticky':'nsew'})])
        s.configure('Field.TFrame',background=p['bg'])
        s.configure('Panel.Field.TFrame',background=p['surface'])
        image_element('Field.arrow',self._image(p['muted'],kind='arrow'))
        s.configure('TCombobox',background=p['bg'])
        s.configure('Panel.TCombobox',background=p['surface'])
        s.layout('TCombobox',[('Field.rounded',{'sticky':'nsew','children':[
            ('Field.arrow',{'side':'right','sticky':''}),
            ('Combobox.padding',{'sticky':'nsew','children':[('Combobox.textarea',{'sticky':'nsew'})]})]})])
        s.configure('Treeview',background=p['bg'],fieldbackground=p['bg'],foreground=p['fg'],
                    rowheight=round(32*self.root.ui_font_scale),borderwidth=0,relief='flat')
        s.map('Treeview',background=[('selected',p['selected'])],foreground=[('selected',p['fg'])])
        image_element('List.surface',self._image(p['field'],p['field']),border=8,padding=0,sticky='nsew')
        s.layout('Treeview',[('List.surface',{'sticky':'nsew','children':[('Treeview.padding',{'sticky':'nsew','children':[('Treeview.treearea',{'sticky':'nsew'})]})]})])
        s.configure('Treeview',padding=0)
        s.configure('Panel.Treeview',background=p['surface'],fieldbackground=p['surface'])
        image_element('Treeitem.row',self._image(p['field'],p['field']),('selected',self._image(p['selected'],p['selected'])),border=8,sticky='nsew')
        # Selection is indicated by the filled row, without clam's bright
        # rectangular keyboard-focus outline over the rounded highlight.
        s.layout('Treeview.Row', [('Treeitem.padding', {'sticky':'nsew','children':[
            ('Treeitem.row', {'sticky':'nsew'})]})])
        s.configure('Treeview.Heading',background=p['field'],foreground=p['muted'],padding=(8,4),
                    font=font(11),relief='flat',borderwidth=0)
        s.layout('Treeview.Heading',[('Treeheading.padding',{'sticky':'nsew','children':[
            ('Treeheading.image',{'side':'right','sticky':''}),('Treeheading.text',{'sticky':'we'})]})])
        s.map('Treeview.Heading',background=[('active',p['active'])])
        image_element('Notebook.rounded',self._image(p['surface'],p['border'],kind='notebook'),
                      border=10,padding=10,sticky='nsew')
        s.layout('TNotebook',[('Notebook.rounded',{'sticky':'nsew'})])
        s.configure('TNotebook',padding=10,tabmargins=(6,4,0,4),borderwidth=0,
                    bordercolor=p['bg'],lightcolor=p['bg'],darkcolor=p['bg'])
        s.configure('TNotebook.Tab',padding=(12,7),background=p['bg'],foreground=p['fg'],
                    borderwidth=0,font=font(12))
        self._drawing_fg=p['accent']
        tab=self._image(p['field'],p['border'],kind='tab')
        tab_on=self._image(p['selected'],p['accent'],kind='tab',selected=True)
        tab_hover=self._image(p['active'],p['accent'],kind='tab')
        image_element('Modern.tab',tab,('selected',tab_on),('active',tab_hover),border=8,padding=0,sticky='nsew')
        s.layout('TNotebook.Tab',[('Modern.tab',{'sticky':'nsew','children':[
            ('Notebook.padding',{'sticky':'nsew','children':[('Notebook.label',{'sticky':'nsew'})]})]})])
        s.map('TNotebook.Tab',foreground=[('disabled',p['disabled']),('!disabled',p['fg'])])
        s.configure('Panel.TNotebook',background=p['surface'])
        s.layout('Workspace.TNotebook.Tab',[])
        s.layout('Workspace.TNotebook',[])
        s.configure('Workspace.TNotebook',padding=0,tabmargins=0,borderwidth=0)
        for axis in ('Horizontal','Vertical'):
            # Remove the 1990s arrow buttons and raised grip from the scrollbar.
            name=axis+'.TScrollbar'
            s.configure(name,background=p['bg'],troughcolor=p['bg'],borderwidth=0,arrowsize=10,
                        lightcolor=p['border'],darkcolor=p['border'],gripcount=0)
            image_element(axis+'.Scrollbar.trough',self._image(p['bg'],kind='scroll_track_h' if axis=='Horizontal' else 'scroll_track_v'),border=5,padding=0,sticky='nsew')
            image_element(axis+'.Scrollbar.thumb',self._image(p['border'],kind='scroll_h' if axis=='Horizontal' else 'scroll_v'),('active',self._image(p['muted'],kind='scroll_h' if axis=='Horizontal' else 'scroll_v')),border=5,sticky='nsew')
            s.layout(name,[(axis+'.Scrollbar.trough',{'sticky':'nswe','children':[
                (axis+'.Scrollbar.thumb',{'sticky':'nswe','expand':1})]})])
            s.layout(axis+'.Panel.TScrollbar',s.layout(name))
            s.configure(axis+'.Panel.TScrollbar',background=p['surface'])
            name=axis+'.TScale'; element=axis+'.Scale.slider'
            dot=self._image(p['accent'],p['accent'],kind='slider')
            image_element(element,dot)
            track=self._image(p['border'],kind='track' if axis=='Horizontal' else 'vertical_track')
            image_element(axis+'.Scale.trough',track,border=(8,0,8,0) if axis=='Horizontal' else (0,8,0,8),padding=0,sticky='nsew')
            s.layout(name,[(axis+'.Scale.trough',{'sticky':'nswe','children':[(element,{'side':'left','sticky':''})]})])
            s.configure(name,background=p['bg'],troughcolor=p['bg'],borderwidth=0,sliderlength=20)
            s.layout(axis+'.Panel.TScale',s.layout(name))
            s.configure(axis+'.Panel.TScale',background=p['surface'],troughcolor=p['surface'])
        for name,color in [('trough',p['border']),('pbar',p['accent'])]:
            im=self._image(color,kind='progress')
            image_element('Horizontal.Progressbar.'+name,im,border=(3,0,3,0),padding=0,sticky='nsew')
        s.layout('Horizontal.TProgressbar',[('Horizontal.Progressbar.trough',{'sticky':'ew','children':[('Horizontal.Progressbar.pbar',{'side':'left','sticky':'ns'})]})])
        s.configure('Horizontal.TProgressbar',background=p['bg'],troughcolor=p['bg'],borderwidth=0,
                    lightcolor=p['bg'],darkcolor=p['bg'],thickness=6)
        s.configure('TPanedwindow',sashwidth=24,background=p['bg'])
        s.configure('Sash',sashthickness=24,sashpad=0,background=p['bg'],borderwidth=0)
        image_element('Modern.sash.grip', self._image(p['border'], kind='sash'))
        # Keep the full 24-pixel drag target but paint only a centred vertical
        # grip. The clam default expands its grip into a horizontal block.
        for orientation, element in [('Horizontal','Sash.hsash'), ('Vertical','Sash.vsash')]:
            s.layout(orientation+'.Sash', [(element, {'sticky':'nsew', 'children':[
                ('Modern.sash.grip', {'sticky':''})]})])
        s.configure('Icon.TButton',padding=2,background=p['field'])
        s.configure('Selected.Icon.TButton',background=p['selected'])
        for style in ('TFrame','TLabel','Small.TLabel','Section.TLabel','TLabelframe',
                      'TLabelframe.Label','TCheckbutton','TRadiobutton','TButton','Primary.TButton','Active.TButton'):
            s.configure('Panel.'+style,background=p['surface'])

    def apply(self, mode):
        # bool remains supported for existing callers and observation tests.
        mode = ('observation' if mode else 'light') if isinstance(mode,bool) else mode
        if mode not in PALETTES: raise ValueError('Unknown appearance mode')
        self.mode, self.enabled = mode, mode=='observation'
        self.root.appearance_colors = self.colors
        self.root.observation_colors = RED if self.enabled else None
        self.style.theme_use(self.themes[mode])
        self.apply_widgets(self.root)

    def apply_widgets(self, widget, surface=False):
        p=self.colors
        surface = getattr(widget,'_appearance_surface',surface)
        background = p['surface'] if surface else p['bg']
        tip=getattr(widget,'help_tip',None)
        if tip: tip.hide()
        options={}
        if getattr(widget,'_appearance_field',False):
            widget.configure(style='Panel.Field.TFrame' if surface else 'Field.TFrame')
        if getattr(widget,'_appearance_card',False):
            widget.configure(style='Inset.Card.TFrame' if getattr(widget, '_appearance_inset', False) else 'Card.TFrame')
        if isinstance(widget,ttk.Scrollbar):
            widget.configure(style='Panel.TScrollbar' if surface else 'TScrollbar')
        if isinstance(widget,ttk.Scale):
            widget.configure(style='Panel.TScale' if surface else 'TScale')
        if isinstance(widget,ttk.Widget):
            if surface and not getattr(widget,'_appearance_card',False) and not getattr(widget,'_appearance_field',False) and isinstance(widget,(ttk.Frame,ttk.Label,ttk.LabelFrame,ttk.Button,ttk.Checkbutton,ttk.Radiobutton,ttk.Combobox,ttk.Treeview,ttk.Notebook)):
                current = str(widget.cget('style') or widget.winfo_class())
                if not current.startswith('Panel.') and not isinstance(widget,ttk.Scrollbar):
                    widget.configure(style='Panel.'+current)
        elif isinstance(widget,(tk.Tk,tk.Toplevel,tk.Canvas,tk.Frame)):
            options=dict(background=background)
        elif isinstance(widget,(tk.Entry,tk.Text,tk.Listbox)):
            options=dict(background=p['field'],foreground=p['fg'],selectbackground=p['selected'],
                         selectforeground=p['fg'],highlightbackground=p['border'],highlightcolor=p['accent'])
            if isinstance(widget,(tk.Entry,tk.Text)): options['insertbackground']=p['fg']
            if isinstance(widget,tk.Entry):
                from .gui_fonts import ui_font
                options['font'] = ui_font(self.root, self.family, 12)
            if isinstance(widget,tk.Entry): options.update(disabledbackground=p['field'],readonlybackground=p['field'],disabledforeground=p['disabled'])
        elif isinstance(widget,(tk.Label,tk.Button,tk.Checkbutton)):
            options=dict(background=background,foreground=p['fg'])
            if isinstance(widget,(tk.Button,tk.Checkbutton)):
                options.update(activebackground=p['active'],activeforeground=p['fg'])
                if isinstance(widget,tk.Checkbutton): options['selectcolor']=p['selected']
        if options: widget.configure(**options)
        if isinstance(widget,(tk.Button,tk.Checkbutton)) and hasattr(widget,'_image_file'):
            widget.configure(relief='flat',borderwidth=0)
            redraw=getattr(widget.master,'_set_image_for_button',None)
            if redraw: redraw(widget)
        if isinstance(widget,ttk.Combobox):
            popdown=widget.tk.call('ttk::combobox::PopdownWindow',str(widget))
            listing = str(popdown)+'.f.l'
            if widget.tk.call('winfo', 'exists', listing):
                widget.tk.call(listing,'configure','-background',p['field'],'-foreground',p['fg'],
                              '-selectbackground',p['selected'],'-selectforeground',p['fg'])
            # Tk 9 on macOS uses a native menu instead of a listbox. macOS
            # supplies its appearance; never address the absent .f.l widget.
        if isinstance(widget,ttk.Treeview): widget.tag_configure('active',foreground=p['accent'])
        for child in list(widget.winfo_children()):
            if child.winfo_exists(): self.apply_widgets(child,surface)

    def figure(self, figure):
        from matplotlib.collections import Collection
        from matplotlib.image import AxesImage
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        from matplotlib.text import Text
        from matplotlib.colors import to_rgba_array
        import numpy as np

        def red(colors):
            values = to_rgba_array(colors).copy()
            if values.size:
                level = np.clip(values[:, :3] @ [.2126, .7152, .0722], 0, 1)
                values[:, 0] = .45+.45*level
                values[:, 1] = values[:, 2] = .08+.15*level
            return values

        def change(artist, prop, value):
            saved = self.artists.setdefault(artist, {})
            if prop not in saved:
                saved[prop] = getattr(artist, 'get_'+prop)()
            getattr(artist, 'set_'+prop)(value)

        for ax in figure.axes:
            for axis in (ax.xaxis, ax.yaxis, getattr(ax, 'zaxis', None)):
                if axis is None:
                    continue
                for which, ticks in [('major', axis.get_major_ticks()), ('minor', axis.get_minor_ticks())]:
                    if not ticks:
                        continue
                    bases = self.tick_font_sizes.setdefault(axis, {})
                    base = bases.setdefault(which, ticks[0].label1.get_fontsize())
                    axis.set_tick_params(which=which, labelsize=base*self.root.ui_font_scale)
                    for tick in ticks:
                        self.font_sizes[tick.label1] = self.font_sizes[tick.label2] = base
        for text in figure.findobj(Text):
            base = self.font_sizes.setdefault(text, text.get_fontsize())
            text.set_fontsize(base * self.root.ui_font_scale)
        for artist in figure.findobj():
            if not self.enabled:
                for prop, value in self.artists.pop(artist, {}).items():
                    getattr(artist, 'set_'+prop)(value)
                continue
            if isinstance(artist, Text):
                change(artist, 'color', RED['fg'])
            elif isinstance(artist, AxesImage):
                change(artist, 'cmap', self.cmap)
            elif isinstance(artist, Line2D):
                # Preserve the original color when repeatedly styling an existing plot.
                # Auto marker colors follow line color: capture them BEFORE
                # changing the line, otherwise switching back leaves red markers.
                originals = {prop: self.artists.get(artist, {}).get(prop, getattr(artist, 'get_'+prop)())
                             for prop in ('color', 'markerfacecolor', 'markeredgecolor')}
                original = originals['color']
                change(artist, 'color', red(original)[0])
                for prop in ('markerfacecolor', 'markeredgecolor'):
                    original = originals[prop]
                    if not isinstance(original, str) or original != 'auto':
                        colors = red(original)
                        if len(colors):
                            self.artists.setdefault(artist, {}).setdefault(prop, original)
                            change(artist, prop, colors[0])
            elif isinstance(artist, (Patch, Collection)):
                if isinstance(artist, Collection) and artist.get_array() is not None:
                    change(artist, 'cmap', self.cmap)
                for prop in ('facecolor', 'edgecolor'):
                    original = self.artists.get(artist, {}).get(prop, getattr(artist, 'get_'+prop)())
                    colors = red(original)
                    change(artist, prop, colors[0] if isinstance(artist, Patch) else colors)
        if self.enabled:
            change(figure.patch, 'facecolor', RED['bg'])
            for ax in figure.axes:
                change(ax.patch, 'facecolor', RED['bg'])
                if ax.get_legend():
                    change(ax.get_legend().get_frame(), 'facecolor', RED['field'])
        if not self.enabled:
            p = self.colors
            figure.patch.set_facecolor(p['plot'])
            if not hasattr(self,'text_colors'): self.text_colors=WeakKeyDictionary()
            for artist in figure.findobj(Text):
                original=self.text_colors.setdefault(artist,artist.get_color())
                rgba=to_rgba_array(original)
                if len(rgba) and np.ptp(rgba[0,:3]) < .15:
                    artist.set_color(p['fg'])
            for ax in figure.axes:
                ax.patch.set_facecolor(p['plot'])
                for spine in ax.spines.values(): spine.set_edgecolor(p['border'])
                for axis in (ax.xaxis,ax.yaxis,getattr(ax,'zaxis',None)):
                    if axis is None: continue
                    axis.label.set_color(p['fg'])
                    axis.set_tick_params(colors=p['fg'])
                    if hasattr(axis,'line'): axis.line.set_color(p['border'])
                    if hasattr(axis,'pane'):
                        axis.pane.set_facecolor(p['surface'])
                        axis.pane.set_edgecolor(p['border'])
                ax.title.set_color(p['fg'])
                legend=ax.get_legend()
                if legend:
                    legend.get_frame().set_facecolor(p['surface'])
                    legend.get_frame().set_edgecolor(p['border'])
        for ax in figure.axes:
            # New ticks inherit the correct text colour after zoom and pan.
            ax.tick_params(colors=RED['fg'] if self.enabled else self.colors['fg'], which='both')
