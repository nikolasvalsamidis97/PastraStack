"""Disposable, coloured image textures for responsive pointer navigation.

Only the on-screen preview uses these textures. The original Matplotlib artists
remain untouched, so measurements, exports and the final settled render always
use the original arrays and interpolation settings.
"""
from collections import OrderedDict
import weakref

import numpy as np
from PIL import Image
from matplotlib.image import AxesImage
from matplotlib.transforms import Affine2D


class NavigationRaster:
    # Bound additional display memory per canvas (not science working memory).
    MAX_BYTES = 64 * 1024**2

    def __init__(self):
        self._textures = OrderedDict()
        self._bytes = 0

    def clear(self):
        self._textures.clear()
        self._bytes = 0

    def _remove(self, key):
        item = self._textures.pop(key, None)
        if item is not None:
            self._bytes -= item[2]

    def _changed(self, artist):
        self._remove(weakref.ref(artist))

    @staticmethod
    def _signature(artist):
        data = artist.get_array()
        alpha = artist.get_alpha()
        if (not isinstance(artist, AxesImage) or data is None or not data.size
                or not artist.get_transform().is_affine
                or (alpha is not None and not np.isscalar(alpha))):
            return None
        return (id(data), id(artist.norm), artist.get_clim(), id(artist.get_cmap()), alpha)

    def prepare(self, figure):
        """Prepare display colours after a regular draw, never per pointer move."""
        images = [im for ax in figure.axes if ax.get_visible() for im in ax.images
                  if im.get_visible()]
        for key in list(self._textures):
            if key() not in images:
                self._remove(key)
        for artist in images:
            key = weakref.ref(artist)
            signature = self._signature(artist)
            old = self._textures.get(key)
            if old is not None and old[0] == signature and old[3]() is artist.get_array():
                continue
            self._remove(key)
            if signature is None:
                continue
            size = int(np.prod(artist.get_array().shape[:2])) * 4
            if size > self.MAX_BYTES:
                continue
            while self._bytes + size > self.MAX_BYTES and self._textures:
                self._remove(next(iter(self._textures)))
            rgba = artist.to_rgba(artist.get_array(), bytes=True, alpha=artist.get_alpha())
            texture = Image.fromarray(rgba)
            artist.callbacks.connect('changed', self._changed)
            self._textures[key] = (signature, texture, size, weakref.ref(artist.get_array()))
            self._bytes += size

    def draw(self, ax, renderer):
        """Paint the axes interior; return False for unsupported/custom plots.

        Pixel centres and markers use the actual artist's affine transform,
        including north-up rotation, flipped axes, and non-default FITS extents.
        Nearest-neighbour preview sampling avoids filtering during a gesture;
        the normal renderer restores the requested interpolation on release.
        """
        images = [im for im in ax.images if im.get_visible()]
        if (not images or ax.get_xscale() != 'linear' or ax.get_yscale() != 'linear'
                or any(line.get_visible() for line in ax.get_xgridlines() + ax.get_ygridlines())):
            return False
        textures = {}
        for artist in images:
            item = self._textures.get(weakref.ref(artist))
            if (item is None or item[0] != self._signature(artist)
                    or item[3]() is not artist.get_array()):
                return False
            textures[artist] = item[1]
        left, bottom, right, top = np.ceil(ax.bbox.extents).astype(int)
        if right <= left or top <= bottom:
            return False
        ax.patch.draw(renderer)
        # Ticks/layout are deliberately refreshed only at the end of a gesture.
        # Other artists (including all star markers and fit circles) stay live.
        children = [a for a in ax.get_children()
                    if a is not ax.patch and a is not ax.xaxis and a is not ax.yaxis
                    and a.get_visible() and not a.get_animated()]
        for artist in sorted(children, key=lambda a: a.get_zorder()):
            if artist not in textures:
                artist.draw(renderer)
                continue
            texture = textures[artist]
            x1, x2, y1, y2 = artist.get_extent()
            if artist.origin == 'upper':
                y1, y2 = y2, y1
            transform = (Affine2D().scale((x2-x1)/texture.width, (y2-y1)/texture.height)
                         .translate(x1, y1) + artist.get_transform())
            inverse = (Affine2D().translate(left, bottom) + transform.inverted()).get_matrix()
            # The buffer is bottom-up as required by RendererAgg.draw_image.
            pixels = texture.transform((right-left, top-bottom), Image.Transform.AFFINE,
                                       tuple(inverse[:2].flat), resample=Image.Resampling.NEAREST)
            gc = renderer.new_gc()
            gc.set_clip_rectangle(ax.bbox)
            gc.set_clip_path(artist.get_clip_path())
            # Recent Agg versions require a writable buffer.
            renderer.draw_image(gc, left, bottom, np.array(pixels))
            gc.restore()
        return True
