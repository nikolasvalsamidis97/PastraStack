"""Interactive views of saved alignment runs; no alignment is repeated."""

import json
from pathlib import Path

import numpy as np
from astropy.io import fits

from .io import read_cube
from .registration import transform_points


def image_display_norm(data):
    """A shared, gentle display stretch that preserves bright-core detail.

    This changes only colour mapping, not the scientific pixel values.
    """
    from matplotlib.colors import AsinhNorm

    finite = np.ma.masked_invalid(np.ma.asarray(data)).compressed()
    if not finite.size:
        raise ValueError('Cannot choose a display scale: image has no finite unmasked pixels')
    lo, hi = np.percentile(finite, [5, 99.99])
    hi = max(float(hi), float(lo) + 1e-6)
    return AsinhNorm(linear_width=max((hi-lo) / 5, 1e-6), vmin=lo, vmax=hi)


def plot_saved_alignment(folder):
    """Rebuild interactive Matplotlib figures from saved FITS and run metadata.

    Returns a dictionary of figures. Call ``plt.show()`` to use the standard
    pan/zoom toolbar. The original cube is read only for the original-exposure
    gallery; aligned data and the comparison are available without it.
    """
    import matplotlib.pyplot as plt

    plt.rcParams["toolbar"] = "toolbar2"
    folder = Path(folder).expanduser()
    data_dir = folder / "data"
    metadata = json.loads((data_dir / "processing.json").read_text())
    selection_label = metadata.get("selection_label", "10 random exposures")
    strongest = metadata.get("selection") == "strongest"
    with fits.open(data_dir / "aligned_stack.fits", memmap=False) as hdus:
        aligned = hdus[0].data.copy()
        coverage = hdus["COVERAGE"].data.copy()
        indices = hdus["TRANSFORMS"].data["FRAME_INDEX"].copy()
        accepted = hdus["TRANSFORMS"].data["ACCEPTED"].copy()
        matrices = hdus["TRANSFORMS"].data["MATRIX"].copy().reshape(-1, 3, 3)
        ox, oy = hdus[0].header["ORIGINX"], hdus[0].header["ORIGINY"]
    raw = fits.getdata(data_dir / "unaligned_stack.fits")
    aligned_cube = fits.getdata(data_dir / "aligned_exposures.fits")
    original = None
    source = Path(metadata["input_file"])
    if source.exists():
        original, _ = read_cube(source, indices, hdu=metadata.get("hdu", 0))
    else:
        print(f"Original cube unavailable: {source}; showing saved alignment results only.")

    display_data = original if original is not None else aligned_cube
    norm = image_display_norm(display_data)
    cmap = plt.colormaps["magma"].copy()
    cmap.set_bad("#bfd0d8")
    height, width = raw.shape
    out_h, out_w = aligned.shape
    extent = (ox-.5, ox+out_w-.5, oy-.5, oy+out_h-.5)
    colors = plt.colormaps["tab10"](np.arange(len(indices)) % 10)
    figures = {}

    fig, axes = plt.subplots(2, 2, figsize=(12, 10), layout="constrained")
    figures["alignment_comparison"] = fig
    fig.canvas.manager.set_window_title(f"{folder.name}: alignment comparison")
    axes[0, 0].imshow(raw, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
    axes[0, 0].set_title(f"Before alignment: {selection_label}")
    axes[0, 1].imshow(aligned, origin="lower", extent=extent, cmap=cmap, norm=norm, interpolation="nearest")
    axes[0, 1].set_title(f"After alignment: {accepted.sum()}/{len(indices)}, uncropped")
    artist = axes[1, 0].imshow(coverage, origin="lower", extent=extent,
                              cmap="viridis", vmin=0, vmax=len(indices))
    axes[1, 0].set_title("Coverage")
    fig.colorbar(artist, ax=axes[1, 0], label="Contributing exposures")
    corners = np.array([[-.5, -.5], [width-.5, -.5], [width-.5, height-.5],
                        [-.5, height-.5], [-.5, -.5]])
    axes[1, 1].plot(corners[:, 0], corners[:, 1], "k--", lw=2, label="Original footprint")
    for i in np.flatnonzero(accepted):
        polygon = transform_points(corners, matrices[i])
        axes[1, 1].plot(polygon[:, 0], polygon[:, 1], color=colors[i], label=str(indices[i]))
    axes[1, 1].set_title("Transformed exposure boundaries")
    axes[1, 1].legend(fontsize=7, ncol=3)
    for ax in axes.flat:
        ax.set_xlim(extent[:2])
        ax.set_ylim(extent[2:])
        ax.set_aspect("equal")
        ax.set_xlabel("Reference x [pixels]")
        ax.set_ylabel("Reference y [pixels]")
    model = metadata["config"]["model"]
    note = "Translation only; rotation not measured" if model in ("translation", "core") else "Rotation + translation"
    fig.suptitle(f"{source.name}\n{note}")

    def gallery(name, cube, title, *, aligned_view):
        cols = min(5, len(cube))
        rows = int(np.ceil(len(cube) / cols))
        figure, panels = plt.subplots(rows, cols, figsize=(16, 3.5*rows),
                                       squeeze=False, layout="constrained")
        figures[name] = figure
        figure.canvas.manager.set_window_title(f"{folder.name}: {title}")
        for i, ax in enumerate(panels.flat):
            if i >= len(cube):
                ax.set_visible(False)
                continue
            kwargs = {"extent": extent} if aligned_view else {}
            ax.imshow(cube[i], origin="lower", cmap=cmap, norm=norm, interpolation="nearest", **kwargs)
            rank = f"#{i+1} " if strongest else ""
            ax.set_title(f"{rank}Frame {indices[i]}: {'accepted' if accepted[i] else 'rejected'}")
            if not aligned_view:
                xy = np.asarray(metadata["detected_stars_xy"][i]).reshape(-1, 2)
                ax.scatter(xy[:, 0], xy[:, 1], s=100, facecolors="none", edgecolors="cyan")
        figure.suptitle(title)

    if original is not None:
        gallery("selected_exposures", original, f"Original {selection_label} and detected candidates", aligned_view=False)
    gallery("aligned_exposures", aligned_cube, f"Aligned {selection_label} on the full canvas", aligned_view=True)
    return figures
