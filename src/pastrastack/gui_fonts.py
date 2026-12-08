"""Private bundled UI fonts; no installation into the user's font library."""
from functools import lru_cache
from pathlib import Path
import ctypes
import sys


def ui_font(root, family, size, *style):
    """Keep the existing Mac logical font sizes with Tk 9's 96-dpi fonts.

    Aqua Tk 8 used 72 dpi for explicit font sizes. Tk 9's native font backend
    uses 96 dpi (independent of `tk scaling`); its named defaults already
    compensate, but our explicit workbench font tuples need the same conversion.
    """
    size *= getattr(root, 'ui_font_scale', 13/12)
    if sys.platform == 'darwin' and root.tk.call('package', 'vcompare', root.tk.call('package', 'present', 'Tk'), '9.0') >= 0:
        size = max(1, round(size * .75))
    return (family, round(size), *style)


@lru_cache(maxsize=1)
def register_fonts():
    paths = sorted((Path(__file__).parent/'assets/fonts').glob('*.ttf'))
    try:
        if sys.platform == 'darwin':
            cf = ctypes.CDLL('/System/Library/Frameworks/CoreFoundation.framework/CoreFoundation')
            ct = ctypes.CDLL('/System/Library/Frameworks/CoreText.framework/CoreText')
            cf.CFURLCreateFromFileSystemRepresentation.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_long, ctypes.c_bool]
            cf.CFURLCreateFromFileSystemRepresentation.restype = ctypes.c_void_p
            cf.CFRelease.argtypes = [ctypes.c_void_p]
            ct.CTFontManagerRegisterFontsForURL.argtypes = [ctypes.c_void_p, ctypes.c_uint, ctypes.c_void_p]
            ct.CTFontManagerRegisterFontsForURL.restype = ctypes.c_bool
            for path in paths:
                data = str(path).encode()
                url = cf.CFURLCreateFromFileSystemRepresentation(None, data, len(data), False)
                if url:
                    try: ct.CTFontManagerRegisterFontsForURL(url, 1, None)  # process scope
                    finally: cf.CFRelease(url)
        elif sys.platform == 'win32':
            add = ctypes.windll.gdi32.AddFontResourceExW
            add.argtypes = [ctypes.c_wchar_p, ctypes.c_uint, ctypes.c_void_p]
            for path in paths: add(str(path), 0x10, None)  # FR_PRIVATE
        else:
            from ctypes.util import find_library
            name = find_library('fontconfig')
            if name:
                fc = ctypes.CDLL(name)
                fc.FcConfigGetCurrent.restype = ctypes.c_void_p
                fc.FcConfigAppFontAddFile.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
                config = fc.FcConfigGetCurrent()
                for path in paths: fc.FcConfigAppFontAddFile(config, str(path).encode())
    except (OSError, AttributeError):
        pass  # The native system font remains a usable fallback.


def ui_family(root):
    from tkinter import font
    register_fonts()
    # Tk may cache the family list before CoreText's process fonts are added.
    # Resolve a real Font rather than relying on that stale enumeration.
    probe = font.Font(root, family='Poppins', size=12)
    family = probe.actual('family')
    if family != 'Poppins':
        family = font.nametofont('TkDefaultFont').actual('family')
    root.ui_font_family = family
    for name in ('TkDefaultFont', 'TkTextFont', 'TkMenuFont', 'TkHeadingFont', 'TkCaptionFont', 'TkSmallCaptionFont'):
        font.nametofont(name).configure(family=family)
    return family
