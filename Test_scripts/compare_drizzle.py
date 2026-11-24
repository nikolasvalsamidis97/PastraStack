#!/usr/bin/env python3
"""Compare four Drizzle footprints at half- and quarter-size output pixels.

Use exactly the same exposures and subpixel transforms for all eight panels.
Original detector pixels are drizzled directly; no intermediate resizing.
Scientific FITS images keep counts per output pixel. Display-only division by
output pixel area makes the brightness scale comparable across all grids.
"""

import argparse
from datetime import datetime
import json
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'src'))

import numpy as np
from astropy.io import fits
from astropy.table import Table

from pastrastack import AlignedStack, pastraPlot
from pastrastack.drizzling import drizzle_backend, drizzle_frame
from pastrastack.resampling import output_canvas
from pastrastack.visualization import image_display_norm

# Order is left-to-right, then top-to-bottom in the comparison window.
PRESETS = (
    ('footprint02_pixels05', .2, .5, '1. Footprint 0.2 · half-size pixels'),
    ('footprint04_pixels05', .4, .5, '2. Footprint 0.4 · half-size pixels'),
    ('footprint06_pixels05', .6, .5, '3. Footprint 0.6 · half-size pixels'),
    ('footprint08_pixels05', .8, .5, '4. Footprint 0.8 · half-size pixels'),
    ('footprint02_pixels025', .2, .25, '5. Footprint 0.2 · quarter-size pixels'),
    ('footprint04_pixels025', .4, .25, '6. Footprint 0.4 · quarter-size pixels'),
    ('footprint06_pixels025', .6, .25, '7. Footprint 0.6 · quarter-size pixels'),
    ('footprint08_pixels025', .8, .25, '8. Footprint 0.8 · quarter-size pixels'),
)


def compare_drizzle(input_file, alignment_run, *, percentage=100., progress=None):
    if not np.isfinite(percentage) or not 0 < percentage <= 100:
        raise ValueError('percentage must be in (0, 100]')
    _, backend_version = drizzle_backend()
    input_file = Path(input_file).expanduser().resolve()
    alignment_run = Path(alignment_run).expanduser().resolve()
    # Accept either a full stack() run or the compact retained alignment folder.
    alignment_data = alignment_run / 'data' if (alignment_run / 'data' / 'processing.json').is_file() else alignment_run
    metadata_path = alignment_data / 'processing.json'
    if not metadata_path.exists():
        raise FileNotFoundError(
            f'No saved alignment at {alignment_run}. Create a run with '
            'pastrastack.stack(input_file), then set ALIGNMENT_RUN to its output folder.'
        )
    metadata = json.loads(metadata_path.read_text())
    if metadata.get('format_version') not in (1, 2):
        raise ValueError('Expected a saved PastraStack stack() run')
    if Path(metadata['source']).resolve() != input_file:
        raise ValueError('The alignment run belongs to a different FITS file; update ALIGNMENT_RUN')
    ranked = np.asarray(metadata['ranked_indices'], dtype=int)
    indices = ranked[:int(np.ceil(len(ranked)*percentage/100))]
    if not len(indices):
        raise ValueError('No accepted exposures in this selection')
    table = Table.read(alignment_data / 'ranking.fits')
    lookup = {int(row['frame_index']): i for i, row in enumerate(table)}
    selected = table[[lookup[int(index)] for index in indices]]
    matrices = np.asarray(selected['matrix'], dtype=float)
    if not np.all(selected['accepted']) or not np.isfinite(matrices).all():
        raise ValueError('Saved ranking contains a rejected exposure or an invalid transform')

    with fits.open(input_file, memmap=False) as hdus:
        cube = hdus[metadata['hdu']]
        if cube.shape is None or len(cube.shape) != 3:
            raise ValueError('Expected a FITS exposure cube')
        if np.any(indices < 0) or np.any(indices >= cube.shape[0]):
            raise ValueError('Saved exposure indices are outside this cube')
        geometry = {key: output_canvas(cube.shape[1:], matrices, scale)
                    for key, _, scale, _ in PRESETS}
        if any(shape[0]*shape[1] > 100_000_000 for shape, _ in geometry.values()):
            raise ValueError('Requested Drizzle canvas exceeds 100 million pixels')
        totals = {key: np.zeros(shape) for key, (shape, _) in geometry.items()}
        weights = {key: np.zeros(shape) for key, (shape, _) in geometry.items()}
        coverage = {key: np.zeros(shape, dtype=np.int32) for key, (shape, _) in geometry.items()}
        for offset, (index, matrix) in enumerate(zip(indices, matrices)):
            frame = np.asarray(cube.section[int(index), :, :], dtype=float)
            for key, pixfrac, scale, _ in PRESETS:
                shape, origin = geometry[key]
                values, weight = drizzle_frame(frame, matrix, shape, origin, scale, pixfrac)
                totals[key] += values
                weights[key] += weight
                coverage[key] += weight > 1e-8
            if progress is not None:
                progress(offset+1, len(indices))
    images = {}
    for key, pixfrac, scale, _ in PRESETS:
        shape, origin = geometry[key]
        data = np.full(shape, np.nan)
        np.divide(totals[key], weights[key], out=data, where=weights[key] > 1e-8)
        images[key] = AlignedStack(
            data, coverage[key], weights[key], origin, indices.copy(),
            pixel_scale=scale, pixfrac=pixfrac, method='drizzle',
        )
    settings = {
        'plot_kind': 'drizzle_settings', 'source': str(input_file),
        'alignment_run': str(alignment_run), 'reference_index': metadata['reference_index'],
        'align_model': metadata['config']['model'], 'quality_method': metadata['quality_method'],
        'percentage': percentage, 'n_selected': len(indices), 'n_accepted': len(ranked),
        'frame_indices': indices.tolist(), 'drizzle_version': backend_version,
        'presets': [{'key': key, 'pixfrac': pixfrac, 'output_scale': scale, 'title': title}
                    for key, pixfrac, scale, title in PRESETS],
        'display': 'One shared asinh stretch; divide by output_scale**2 for display only',
        'pixel_size_convention': 'Linear width relative to an original detector pixel',
    }
    return images, selected, settings


def save_comparison(folder, images, selected, settings):
    data_dir = folder / 'data'
    data_dir.mkdir()
    frame_table = Table({'frame_index': selected['frame_index'], 'matrix': selected['matrix']})
    for key, image in images.items():
        header = fits.Header()
        for name, value in {
            'COMBINE': 'DRIZZLE', 'KERNEL': 'square', 'PIXFRAC': image.pixfrac,
            'OUTSCALE': image.pixel_scale, 'FLXSCALE': image.pixel_scale**2,
            'ORIGINX': image.origin_xy[0], 'ORIGINY': image.origin_xy[1],
            'NCOMBINE': settings['n_selected'], 'NACCEPT': settings['n_accepted'],
            'REFINDEX': settings['reference_index'], 'PCTHIGH': settings['percentage'],
            'ALIGNMOD': settings['align_model'], 'QUALITY': settings['quality_method'],
            'DRIZVER': settings['drizzle_version'],
        }.items():
            header[name] = value
        header.comments['OUTSCALE'] = 'Output pixel width in original detector pixels'
        header.add_history('Identical input exposures and transforms in all comparison stacks.')
        header.add_history('Counts per output pixel per exposure; no display normalization in FITS data.')
        fits.HDUList([
            fits.PrimaryHDU(image.data, header),
            fits.ImageHDU(image.coverage, name='COVERAGE'),
            fits.ImageHDU(image.weight, name='WEIGHT'),
            fits.BinTableHDU(frame_table, name='FRAMES'),
        ]).writeto(data_dir / f'{key}.fits')
    selected.write(data_dir / 'alignment_diagnostics.fits')
    (data_dir / 'processing.json').write_text(json.dumps(settings, indent=2)+'\n')


def load_comparison(folder):
    folder = Path(folder)
    settings = json.loads((folder / 'data' / 'processing.json').read_text())
    if settings.get('plot_kind') != 'drizzle_settings':
        raise ValueError('This folder is not a Drizzle settings comparison')
    images = {}
    for preset in settings['presets']:
        key = preset['key']
        with fits.open(folder / 'data' / f'{key}.fits', memmap=False) as hdus:
            header = hdus[0].header
            images[key] = AlignedStack(
                hdus[0].data.copy(), hdus['COVERAGE'].data.copy(), hdus['WEIGHT'].data.copy(),
                (header['ORIGINX'], header['ORIGINY']), hdus['FRAMES'].data['frame_index'].copy(),
                pixel_scale=header['OUTSCALE'], pixfrac=header['PIXFRAC'], method='drizzle',
            )
    return images, settings


def plot_comparison(images, settings):
    import matplotlib.pyplot as plt
    plt.rcParams['toolbar'] = 'toolbar2'
    # Compare brightness per original pixel area, not per differently sized pixel.
    display = {key: image.data / image.pixel_scale**2 for key, image in images.items()}
    norm = image_display_norm(display[settings['presets'][0]['key']])
    panel_count = len(settings['presets'])
    # Retain the 2x2 layout when reopening older four-panel results.
    columns = 4 if panel_count == 8 else 2
    rows = int(np.ceil(panel_count/columns))
    figure, axes = plt.subplots(rows, columns, figsize=(18, 10) if columns == 4 else (12, 10),
                                sharex=True, sharey=True, squeeze=False)
    figure.canvas.manager.set_window_title(f'PastraStack — {panel_count} Drizzle settings')
    for ax, preset in zip(axes.flat, settings['presets']):
        key = preset['key']
        pastraPlot(images[key], ax=ax, show=False, norm=norm)
        ax.images[0].set_data(display[key])
        ax.set_title(preset['title'].replace(' · ', '\n') if columns == 4 else preset['title'])
        ax.label_outer()
    extents = [ax.images[0].get_extent() for ax in axes.flat]
    axes[0, 0].set_xlim(min(e[0] for e in extents), max(e[1] for e in extents))
    axes[0, 0].set_ylim(min(e[2] for e in extents), max(e[3] for e in extents))
    selection = 'All accepted exposures' if settings['percentage'] == 100 else f"Best {settings['percentage']:g}% of accepted exposures"
    figure.suptitle(f"{Path(settings['source']).stem} — {selection}\n"
                   f"Same {settings['n_selected']} exposures and alignment in all {panel_count} panels")
    figure.text(.5, .025, 'Pixel sizes are widths. Shared brightness scale and linked pan/zoom; full image footprints retained.',
                ha='center', fontsize=10)
    if columns == 4:
        # Reserve room for two-line titles between the rows of square images.
        figure.subplots_adjust(left=.05, right=.99, bottom=.10, top=.84,
                               wspace=.12, hspace=.35)
    else:
        figure.tight_layout(rect=(0, .055, 1, .94))
    return figure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_file', nargs='?', type=Path,
                        default=REPO.parent / 'Test_files' / 'HIP_16945_SDSSi.fits')
    parser.add_argument('--alignment-run', type=Path,
                        default=REPO.parent / 'Test_scripts' / 'output' / 'drizzle_comparison' / 'data' / 'alignment')
    parser.add_argument('--percentage', type=float, default=100.)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--view', type=Path, help='Reopen saved images without recombining exposures')
    parser.add_argument('--no-show', action='store_true')
    args = parser.parse_args()
    if args.no_show:
        import matplotlib
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    last = -1
    def progress(done, total):
        nonlocal last
        percent = int(100*done/total)
        if percent//10 > last or done == total:
            print(f'Drizzling {len(PRESETS)} settings: {done}/{total} ({percent}%)', flush=True)
            last = percent//10
    if args.view:
        output = args.view
        images, settings = load_comparison(output)
    else:
        images, selected, settings = compare_drizzle(
            args.input_file, args.alignment_run, percentage=args.percentage, progress=progress,
        )
        output = args.output_dir or (REPO.parent / 'Test_scripts' / 'output' /
                                     f'compare_drizzle_{datetime.now():%Y%m%d_%H%M%S_%f}')
        output.mkdir(parents=True, exist_ok=False)
        save_comparison(output, images, selected, settings)
    figure = plot_comparison(images, settings)
    figure.savefig(output / 'comparison.png', dpi=160)
    print(f'Comparison saved: {output}')
    print('Pan/zoom in any panel also updates the others. Home restores the full image.')
    if args.no_show:
        plt.close(figure)
    else:
        plt.show()
    return images


if __name__ == '__main__':
    main()
