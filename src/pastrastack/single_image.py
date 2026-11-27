"""Interactive display of one original exposure, without changing its data."""

from pathlib import Path
import json

import numpy as np
from astropy.io import fits

from .selection import strongest_frames


def load_strongest_image(path, *, selection_folder=None, hdu=0):
    """Load the single strongest exposure (compatibility helper)."""
    frames, header, indices = load_strongest_images(path, count=1, selection_folder=selection_folder, hdu=hdu)
    return frames[0], header, int(indices[0])


def load_strongest_images(path, count=50, *, selection_folder=None, hdu=0):
    """Load up to count strongest exposures, retaining their ranked order."""
    if not isinstance(count, (int, np.integer)) or count < 1:
        raise ValueError("count must be a positive integer")
    path = Path(path).expanduser().resolve()
    with fits.open(path, memmap=False) as hdus:
        if hdus[hdu].shape is None or len(hdus[hdu].shape) != 3:
            raise ValueError("Expected a FITS exposure cube")
        total_frames = hdus[hdu].shape[0]
        if total_frames == 0:
            raise ValueError("Expected a nonempty FITS exposure cube")
        count = min(count, total_frames)
    indices = None
    if selection_folder is not None:
        metadata_path = Path(selection_folder).expanduser() / "data" / "processing.json"
        if metadata_path.exists():
            metadata = json.loads(metadata_path.read_text())
            if (isinstance(metadata.get("input_file"), str)
                    and Path(metadata["input_file"]).expanduser().resolve() == path
                    and metadata.get("selection_metric") == "median3_peak_minus_background"
                    and metadata.get("hdu", 0) == hdu):
                if len(metadata["frame_indices"]) >= count:
                    indices = np.asarray(metadata["frame_indices"][:count], dtype=int)
                else:
                    # The alignment preview has only ten frames, but its saved
                    # score table ranks the entire cube. Reuse that full ranking.
                    score_path = metadata_path.with_name("selection_scores.csv")
                    if score_path.exists():
                        table = np.loadtxt(score_path, delimiter=",", skiprows=1, ndmin=2)
                        if (table.shape == (total_frames, 2)
                                and np.array_equal(table[:, 0], np.arange(total_frames))):
                            scores = table[:, 1]
                            valid = np.flatnonzero(np.isfinite(scores) & (scores > 0))
                            if len(valid) >= count:
                                indices = valid[np.argsort(-scores[valid], kind="stable")[:count]]
    if indices is None:
        print(f"Finding the {count} strongest exposures by background-subtracted, median-filtered peak...")
        indices, _ = strongest_frames(path, count=count, hdu=hdu)
    with fits.open(path, memmap=False) as hdus:
        frames = np.stack([np.asarray(hdus[hdu].section[int(i), :, :], dtype=float) for i in indices])
        header = hdus[hdu].header.copy()
    return frames, header, indices


def header_pixel_scale(header):
    """Read angular sampling from a celestial WCS; never infer it from a name."""
    from astropy.wcs import WCS
    from astropy.wcs.utils import proj_plane_pixel_scales

    if "CTYPE1" not in header or "CTYPE2" not in header:
        return None
    wcs = WCS(header, naxis=2)
    if not wcs.has_celestial:
        return None
    scale = np.asarray(proj_plane_pixel_scales(wcs.celestial), dtype=float) * 3600
    return tuple(scale) if np.all(np.isfinite(scale) & (scale > 0)) else None


def parse_pixel_scale(value):
    """One scale or comma-separated x,y scales, in arcsec/pixel; blank clears."""
    if value is None or str(value).strip() == "":
        return None
    if isinstance(value, (tuple, list, np.ndarray)):
        values = np.asarray(value, dtype=float)
    else:
        values = np.array([float(part.strip()) for part in str(value).split(",")])
    if values.size == 1:
        values = np.repeat(values, 2)
    if values.shape != (2,) or not np.all(np.isfinite(values) & (values > 0)):
        raise ValueError("Enter a positive arcsec/pixel value (or x,y pair)")
    return tuple(float(v) for v in values)


def image_extent(shape, pixel_scale):
    height, width = shape
    if pixel_scale is None:
        return (-.5, width-.5, -.5, height-.5), "pixels"
    sx, sy = pixel_scale
    unit = "arcmin" if max(width*sx, height*sy) >= 120 else "arcsec"
    divisor = 60 if unit == "arcmin" else 1
    return (-width*sx/2/divisor, width*sx/2/divisor,
            -height*sy/2/divisor, height*sy/2/divisor), unit


class StrongestImageViewer:
    """One image with pan/zoom, intensity controls, colours, and angular axes."""

    def __init__(self, data, *, title, pixel_scale_arcsec=None, frame_indices=None):
        import matplotlib.pyplot as plt
        from matplotlib.widgets import Slider, RangeSlider, RadioButtons, Button, TextBox

        self.frames = np.array(data, dtype=float, copy=True)
        if self.frames.ndim == 2:
            self.frames = self.frames[None, :, :]
        if (self.frames.ndim != 3 or len(self.frames) == 0
                or not np.isfinite(self.frames).any(axis=(1, 2)).all()):
            raise ValueError("Viewer requires one or more 2-D images with finite pixels")
        self.frame_indices = np.arange(len(self.frames)) if frame_indices is None else np.asarray(frame_indices)
        if self.frame_indices.shape != (len(self.frames),):
            raise ValueError("frame_indices must contain one index per image")
        self.frames.setflags(write=False)
        self.position = 0
        self.data = self.frames[0]
        self.title = title
        self.pixel_scale = parse_pixel_scale(pixel_scale_arcsec)
        finite = self.frames[np.isfinite(self.frames)]
        minimum, maximum = float(finite.min()), float(finite.max())
        maximum = max(maximum, minimum+1)
        low, high = np.percentile(self.data[np.isfinite(self.data)], [5, 99.99])
        high = max(high, low+1e-6)
        high = min(high, maximum)
        plt.rcParams["toolbar"] = "toolbar2"
        self.figure = plt.figure(figsize=(12, 9))
        self.figure.canvas.manager.set_window_title("PastraStack — strongest exposure")
        self.axes = self.figure.add_axes([.08, .34, .64, .59])
        self.artist = self.axes.imshow(self.data, origin="lower", interpolation="nearest",
                                       vmin=0, vmax=1, cmap="magma")
        self.previous_button = Button(self.figure.add_axes([.765, .915, .095, .045]), "Previous")
        self.next_button = Button(self.figure.add_axes([.87, .915, .095, .045]), "Next")
        self.previous_button.on_clicked(self.previous_image)
        self.next_button.on_clicked(self.next_image)
        self.range_slider = RangeSlider(self.figure.add_axes([.18, .265, .49, .025]),
                                        "Black / white\n[counts]", minimum, maximum,
                                        valinit=(low, high), valfmt="%.1f")
        self.brightness = Slider(self.figure.add_axes([.18, .205, .49, .025]),
                                 "Brightness [stops]", -3, 3, valinit=0, valfmt="%.2f")
        self.contrast = Slider(self.figure.add_axes([.18, .145, .49, .025]),
                               "Contrast", .25, 3, valinit=1, valfmt="%.2f")
        self.saturation = Slider(self.figure.add_axes([.18, .085, .49, .025]),
                                 "Colour saturation", 0, 1, valinit=.75, valfmt="%.2f")
        scale_axes = self.figure.add_axes([.77, .64, .19, .22])
        scale_axes.set_title("Intensity scale", fontsize=11)
        self.scale_buttons = RadioButtons(scale_axes, ("Linear", "Log", "Asinh", "Sqrt"), active=2)
        palette_axes = self.figure.add_axes([.77, .41, .19, .16])
        palette_axes.set_title("Colour map", fontsize=11)
        self.palette_buttons = RadioButtons(palette_axes, ("Magma", "Gray", "Viridis"))
        scale_text_axes = self.figure.add_axes([.78, .285, .18, .035])
        scale_text_axes.set_title("Pixel scale [arcsec/pixel]", fontsize=10)
        text = "" if self.pixel_scale is None else ", ".join(f"{s:g}" for s in self.pixel_scale)
        self.scale_input = TextBox(scale_text_axes, "", initial=text)
        self.reset_button = Button(self.figure.add_axes([.79, .14, .16, .05]), "Reset display")
        self.status = self.figure.text(.08, .025, "", fontsize=9)
        self.figure.text(.77, .225, "Enter a value and press Enter.\nBlank = pixel axes.", fontsize=9)
        self.figure.text(.77, .075, "Pan / zoom: standard toolbar\nWhite level controls clipping.", fontsize=9)
        for slider in (self.range_slider, self.brightness, self.contrast, self.saturation):
            slider.on_changed(self._update_display)
        self.scale_buttons.on_clicked(self._update_display)
        self.palette_buttons.on_clicked(self._update_display)
        self.scale_input.on_submit(self._set_scale)
        self.reset_button.on_clicked(self._reset)
        self.axes.format_coord = self._format_coord
        self._update_title()
        self._update_coordinates()
        self._update_display()
        # Keep widget callbacks alive even when the caller retains just the figure.
        self.figure._pastrastack_viewer = self

    def _update_title(self):
        self.axes.set_title(
            f"{self.title}\nRank {self.position+1}/{len(self.frames)} | original frame {self.frame_indices[self.position]}",
            fontsize=11,
        )
        for button, available in ((self.previous_button, self.position > 0),
                                  (self.next_button, self.position < len(self.frames)-1)):
            button.set_active(available)
            button.label.set_color("black" if available else "0.6")

    def _change_image(self, position):
        if not 0 <= position < len(self.frames):
            return
        self.position = position
        self.data = self.frames[position]
        self._update_title()
        # Same cube dimensions/coordinates: keep all sliders, calibration,
        # and the user's current pan/zoom intact for visual comparison.
        self._update_display()

    def previous_image(self, _=None):
        self._change_image(self.position-1)

    def next_image(self, _=None):
        self._change_image(self.position+1)

    def _update_display(self, _=None):
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap, rgb_to_hsv, hsv_to_rgb

        low, high = self.range_slider.val
        values = np.clip((self.data-low) / max(high-low, 1e-9), 0, 1)
        scale = self.scale_buttons.value_selected
        if scale == "Log":
            values = np.log1p(1000*values) / np.log1p(1000)
        elif scale == "Asinh":
            values = np.arcsinh(5*values) / np.arcsinh(5)
        elif scale == "Sqrt":
            values = np.sqrt(values)
        values = np.clip((values-.5)*self.contrast.val+.5, 0, 1)
        values = np.clip(values * 2**self.brightness.val, 0, 1)
        self.artist.set_data(np.ma.masked_invalid(values))
        colors = plt.colormaps[self.palette_buttons.value_selected.lower()](np.linspace(0, 1, 256))
        hsv = rgb_to_hsv(colors[:, :3])
        hsv[:, 1] *= self.saturation.val
        colors[:, :3] = hsv_to_rgb(hsv)
        cmap = ListedColormap(colors)
        cmap.set_bad("#bfd0d8")
        self.artist.set_cmap(cmap)
        self.figure.canvas.draw_idle()

    def _update_coordinates(self):
        extent, unit = image_extent(self.data.shape, self.pixel_scale)
        self.artist.set_extent(extent)
        self.axes.set_xlim(extent[:2])
        self.axes.set_ylim(extent[2:])
        self.axes.set_xlabel(f"Detector x offset [{unit}]" if self.pixel_scale else "x [pixels]")
        self.axes.set_ylabel(f"Detector y offset [{unit}]" if self.pixel_scale else "y [pixels]")
        self.status.set_text(
            "Pixel scale unavailable in FITS header: showing pixels until a calibrated scale is entered."
            if self.pixel_scale is None else
            f"Scale: {self.pixel_scale[0]:g}, {self.pixel_scale[1]:g} arcsec/pixel. "
            "Offsets from image centre along detector axes (not RA/Dec)."
        )
        # Reset the navigation history when changing coordinate units.
        toolbar = getattr(self.figure.canvas, "toolbar", None)
        if toolbar is not None:
            toolbar.update()
        self.figure.canvas.draw_idle()

    def _set_scale(self, text):
        try:
            scale = parse_pixel_scale(text)
        except ValueError:
            self.status.set_text("Invalid scale: enter a positive arcsec/pixel value, an x,y pair, or leave blank.")
            self.figure.canvas.draw_idle()
            return
        self.pixel_scale = scale
        self._update_coordinates()

    def _reset(self, _=None):
        for slider in (self.range_slider, self.brightness, self.contrast, self.saturation):
            slider.reset()
        self.scale_buttons.set_active(2)
        self.palette_buttons.set_active(0)
        self._update_coordinates()

    def _format_coord(self, x, y):
        left, right, bottom, top = self.artist.get_extent()
        height, width = self.data.shape
        column = int(np.floor((x-left) / (right-left) * width))
        row = int(np.floor((y-bottom) / (top-bottom) * height))
        label = f"x={x:.4g}, y={y:.4g}"
        if 0 <= row < height and 0 <= column < width:
            label += f" | pixel ({column}, {row}) | {self.data[row, column]:.6g} counts"
        return label
