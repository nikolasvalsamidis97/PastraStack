"""Two-point ruler in native image pixels, independent of display transforms."""
from weakref import WeakKeyDictionary

import numpy as np


def pixel_transform(image):
    """Map zero-based array centres to display coordinates, including north-up."""
    from matplotlib.transforms import Affine2D
    height, width = image.get_array().shape[:2]
    left, right, bottom, top = image.get_extent()
    if image.origin == 'upper':
        bottom, top = top, bottom
    sx, sy = (right-left)/width, (top-bottom)/height
    return Affine2D().scale(sx, sy).translate(left+sx/2, bottom+sy/2) + image.get_transform()


def header_calibration(header):
    """Only use explicit angular metadata, never a search-radius/scale guess."""
    from astropy.wcs import WCS
    try:
        wcs = WCS(header, naxis=2).celestial
        if wcs.has_celestial and header.get('ASTMODE') != 'SCALE' and not header.get('ASTPROV'):
            return wcs, None
    except (ValueError, TypeError):
        pass
    for key in ('ASTSCALE', 'PIXSCALE'):
        try:
            scale = float(header.get(key))
            if np.isfinite(scale) and scale > 0:
                return None, scale
        except (ValueError, TypeError):
            pass
    return None, None


def prepared_header(header, config):
    """Adjust preview angular metadata for green superpixels and crop."""
    from astropy.io import fits
    result = fits.Header()
    factor = 2 if config.bayer != 'none' and header.get('BAYERPAT') else 1
    x, y = config.crop[:2] if config.crop is not None else (0, 0)
    wcs, scale = header_calibration(header)
    if wcs is not None:
        # A green superpixel's centre is at the centre of its 2x2 detector block.
        prepared = wcs.slice((slice(y*factor, None, factor), slice(x*factor, None, factor)))
        result.update(prepared.to_header(relax=True))
    elif scale is not None:
        result['PIXSCALE'] = scale*factor
    return result


def separation(points, *, wcs=None, scale=None, origin=(0, 0)):
    points = np.asarray(points, dtype=float)
    pixels = float(np.linalg.norm(points[1]-points[0]))
    arcsec = None
    if wcs is not None and wcs.has_celestial:
        sky = wcs.pixel_to_world(*(points + origin).T)
        value = float(sky[0].separation(sky[1]).arcsec)
        if np.isfinite(value):
            arcsec = value
    elif scale is not None and np.isfinite(scale) and scale > 0:
        arcsec = pixels*scale
    return pixels, arcsec


class ImageRuler:
    def __init__(self, *, enabled, mode, report, calibration, color=lambda: '#49ced0'):
        self.enabled, self.mode, self.report = enabled, mode, report
        self.calibration, self.color = calibration, color
        self.images = WeakKeyDictionary()
        self.canvases = WeakKeyDictionary()
        self.image = None
        self.active_canvas = None
        self.points, self.overlays = [], []
        self.snapped = []
        self.drag_index = self.background = self.drag_calibration = None

    def register(self, image, *, header=None, path=None, origin=(0, 0)):
        self.images[image] = dict(header=header or {}, path=path, origin=origin)
        canvas = image.figure.canvas
        if canvas not in self.canvases:
            self.canvases[canvas] = [canvas.mpl_connect('button_press_event', self.click),
                                     canvas.mpl_connect('motion_notify_event', self.motion),
                                     canvas.mpl_connect('button_release_event', self.release),
                                     canvas.mpl_connect('figure_leave_event', self.release),
                                     canvas.mpl_connect('draw_event', self.drawn)]

    def clear(self):
        canvas = self.active_canvas
        for artist in self.overlays:
            try:
                artist.remove()
            except (ValueError, NotImplementedError):
                pass
        self.points, self.overlays, self.image = [], [], None
        self.snapped = []
        self.drag_index = self.background = self.drag_calibration = None
        self.active_canvas = None
        self.report('Click two points on one image.' if self.enabled() else 'Measure distances on the image.')
        if canvas is not None:
            canvas.draw_idle()

    def click(self, event):
        if not self.enabled() or event.button != 1 or event.inaxes is None:
            return
        toolbar = getattr(event.canvas, 'toolbar', None)
        if toolbar is not None and toolbar.mode:
            return
        image = next((im for im in reversed(event.inaxes.images) if im in self.images), None)
        if image is None:
            return
        # Complete the pair before hit-testing, so nearby second points can be placed.
        if image is self.image and len(self.points) == 2:
            locations = pixel_transform(image).transform(self.points)
            distances = np.linalg.norm(locations-[event.x, event.y], axis=1)
            index = int(np.argmin(distances))
            if distances[index] <= 9*image.figure.dpi/72:
                # Endpoint behaviour belongs to the point, not the current mode.
                # Clicking a snapped point must neither move it nor restart the ruler.
                if not self.snapped[index]:
                    self.drag_index = index
                    self.drag_calibration = self.calibration(self.images[image])
                    for artist in self.overlays:
                        artist.set_animated(event.canvas.supports_blit)
                    event.canvas.draw()
                return
        point = pixel_transform(image).inverted().transform((event.x, event.y))
        height, width = image.get_array().shape[:2]
        if not (-.5 <= point[0] <= width-.5 and -.5 <= point[1] <= height-.5):
            return
        if self.mode() == 'Snap to centre':
            from .astrometry import centroid, CalibrationError
            data = np.ma.filled(np.ma.asarray(image.get_array(), dtype=float), np.nan)
            try:
                centre = centroid(data, point, radius=6)
                point = np.array([centre['x'], centre['y']])
            except (CalibrationError, ValueError):
                self.report('No reliable centre nearby. Click closer or use Free click.')
                return
        if image is not self.image or len(self.points) == 2:
            self.clear()
            self.image = image
            self.active_canvas = event.canvas
        self.points.append(point)
        self.snapped.append(self.mode() == 'Snap to centre')
        self.paint()

    def motion(self, event):
        if self.drag_index is None or event.canvas is not self.active_canvas:
            return
        if not self.enabled():
            self.release(event)
            return
        image = self.image
        point = pixel_transform(image).inverted().transform((event.x, event.y))
        if not np.isfinite(point).all():
            return
        height, width = image.get_array().shape[:2]
        self.points[self.drag_index] = np.clip(point, [-.5, -.5], [width-.5, height-.5])
        self.paint(fast=True)

    def release(self, event):
        if self.drag_index is None or event.canvas is not self.active_canvas:
            return
        self.drag_index = self.background = self.drag_calibration = None
        for artist in self.overlays:
            artist.set_animated(False)
        self.active_canvas.draw_idle()

    def text(self):
        if len(self.points) < 2:
            return 'Point 1 selected · click the second point.'
        metadata = self.images[self.image]
        wcs, scale = self.drag_calibration or self.calibration(metadata)
        pixels, arcsec = separation(self.points, wcs=wcs, scale=scale, origin=metadata['origin'])
        return (f'{pixels:.3f} image pixels · {arcsec:.3f} arcsec' if arcsec is not None else
                f'{pixels:.3f} image pixels · angular scale unavailable')

    def paint(self, *, fast=False):
        image = self.image
        transform = pixel_transform(image)
        if not self.overlays:
            line, = image.axes.plot([], [], '-', color=self.color(), linewidth=1.5, zorder=20)
            label = image.axes.text(.02, .025, '', color=self.color(), fontsize=10, zorder=21,
                                    transform=image.axes.transAxes, ha='left', va='bottom', clip_on=True,
                                    bbox=dict(boxstyle='round,pad=.35', facecolor='#171d25', alpha=.85, edgecolor='none'))
            self.overlays = [line, label]
            for _ in range(2):
                marker, = image.axes.plot([], [], 'o', markersize=8, markerfacecolor='none',
                                         markeredgewidth=1.8, zorder=22)
                self.overlays.append(marker)
        line, label, *markers = self.overlays
        points = np.asarray(self.points)
        line.set_data(*points.T)
        for artist in (line, *markers):
            artist.set_transform(transform)
            artist.set_color(self.color())
        label.set_color(self.color())
        for index, marker in enumerate(markers):
            marker.set_visible(index < len(points))
            if index < len(points):
                marker.set_data([points[index, 0]], [points[index, 1]])
                marker.set_color('#ff6262' if self.snapped[index] else self.color())
        text = self.text()
        label.set_text(text.replace(' · ', '\n') if len(points) == 2 else 'Click the second point.')
        self.report(text)
        if fast and self.background is not None:
            self.blit()
        else:
            image.figure.canvas.draw_idle()

    def blit(self):
        canvas, ax = self.active_canvas, self.image.axes
        canvas.restore_region(self.background)
        for artist in sorted(self.overlays, key=lambda a: a.get_zorder()):
            if artist.get_visible():
                ax.draw_artist(artist)
        canvas.blit(ax.bbox)

    def drawn(self, event):
        # A new exposure/fit replaces artists; never leave an old distance visible.
        if self.image is not None and self.active_canvas is event.canvas:
            if (self.image.axes not in event.canvas.figure.axes or
                    self.image not in self.image.axes.images):
                self.clear()
            elif self.drag_index is not None and event.canvas.supports_blit:
                self.background = event.canvas.copy_from_bbox(self.image.axes.bbox)
                self.blit()

    def refresh(self):
        if self.image is not None:
            self.paint()
