"""Read-only explanation of a completed automatic fit, without rerunning it."""
from pathlib import Path
import tkinter as tk
from tkinter import ttk

import numpy as np


def filter_name(trial):
    width = trial['highpass_fwhm_pixel']
    return f'High-pass {width:g} px' if width else 'Unfiltered'


def explanation(meta):
    """Keep warnings and failed attempts readable even on small displays."""
    lines = [meta['quality_notes']]
    if 'marker_shifts_pixel' in meta:
        shifts = ' · '.join(f'{name} {value:.2f} px' for name, value in zip('ABC', meta['marker_shifts_pixel']))
        lines.append(f'Distance from each marker · {shifts}. The warning threshold is '
                     f"90% of the search radius ({.9*meta['search_radius_pixel']:.2f} px).")
    if meta.get('fake_triple'):
        lines.append('A, B and C are apparent peaks. Only the main measurement table shows '
                     'the corrected candidate binary.')
    elif meta['successful_trials'] > 1:
        triple = any(len(t.get('pairs', [])) > 1 for t in meta['trial_details'])
        prefix = 'Largest ranges across pairs' if triple else 'Trial ranges'
        lines.append(f"{prefix} · separation {meta['separation_range_pixel']:.4g} px · "
                     f"brightness ratio {meta['flux_ratio_range_fraction']:.1%} of the median.")
    gain = meta.get('min_companion_improvement', np.nan)
    if np.isfinite(gain):
        lines.append(f"Smallest local reduction in squared error when including a companion "
                     f"compared with a simpler refit · {gain:.1%}.")
    for trial in meta['trial_details']:
        if 'reason' in trial:
            lines.append(f"{filter_name(trial)} rejected · {trial['reason']}")
    core = meta['comparison_fwhm_pixel']
    lines.extend([
        f"All trials are compared with the same {core:g} px high-pass filter. Each marker column "
        f"shows residual RMS divided by local image RMS within {1.5*core:g} px of that marker. "
        "This includes nearby starlight. A value above 100% is possible.",
        "The lowest score wins. It is the root mean square of the marker percentages. "
        "A low local mismatch cannot establish brightness accuracy. "
        "Formal ± values exclude sensitivity to the reference, fit radius and filter."
    ])
    return '\n\n'.join(lines)


def open_details(workspace):
    fit = workspace.result
    meta = fit.metadata
    trials = meta['trial_details']
    selected = next(t for t in trials if t['selected'])
    markers = 'ABC'[:len(selected['core_residual_fractions'])]
    window = tk.Toplevel(workspace.root)
    window.title('Automatic fit details · PastraStack')
    window.transient(workspace.root)
    window.bind('<Escape>', lambda _: window.destroy())
    window.columnconfigure(0, weight=1)
    window.rowconfigure(0, weight=1)
    panel = ttk.Frame(window, padding=16)
    panel.grid(sticky='nsew')
    panel.columnconfigure(0, weight=1)
    panel.rowconfigure(3, weight=1)
    title = (f"{meta['fit_quality']}   ·   {meta['successful_trials']}/{len(trials)} trials converged"
             f"   ·   {filter_name(selected)} selected")
    ttk.Label(panel, text=title, style='Section.TLabel').grid(sticky='w')
    source = Path(workspace.psf_path).name if workspace.psf_path else 'Same image'
    subtitle = ttk.Label(panel, text=f"Reference · {source}\nSampling · {meta['psf_scale_ratio']:.4g} "
                         f"({meta['sampling_source']})    Target radius · {meta['fit_radius_pixel']} px")
    subtitle.grid(row=1, column=0, sticky='ew', pady=(6, 12))
    panel.bind('<Configure>', lambda event: subtitle.configure(wraplength=max(200, event.width-40)))

    columns = [('Filter', 135), ('Result', 90), ('Score', 80)]
    columns += [(f'{m} residual', 100) for m in markers]
    if not meta.get('fake_triple'):
        columns += [('Pair', 60), ('Sep. (px)', 96), ('Ratio (2/1)', 105)]
    rows = []
    for trial in trials:
        if 'reason' in trial:
            rows.append((False, [filter_name(trial), 'Rejected']))
            continue
        outcome = 'Selected' if trial['selected'] else 'Passed'
        common = [filter_name(trial), outcome, f"{trial['comparison_score']:.2%}",
                  *(f'{x:.2%}' for x in trial['core_residual_fractions'])]
        if meta.get('fake_triple'):
            rows.append((trial['selected'], common))
        else:
            for pair in trial['pairs']:
                rows.append((trial['selected'], common + [pair['pair'], f"{pair['separation_pixel']:.4f}",
                                                         f"{pair['brightness_ratio']:.6g}"]))
    table = ttk.Treeview(panel, show='headings', columns=[k for k, _ in columns],
                         selectmode='none', height=len(rows))
    table.grid(row=2, column=0, sticky='ew')
    for key, width in columns:
        table.heading(key, text=key)
        table.column(key, width=round(width*workspace.root.ui_font_scale), anchor='center')
    for chosen, values in rows:
        table.insert('', 'end', values=values, tags=('active',) if chosen else ())
    body = ttk.Frame(panel)
    body.grid(row=3, column=0, sticky='nsew', pady=12)
    body.columnconfigure(0, weight=1)
    body.rowconfigure(0, weight=1)
    notes = tk.Text(body, wrap='word', font='TkDefaultFont', height=14, width=50,
                    padx=10, pady=10, relief='flat', highlightthickness=0)
    notes.grid(row=0, column=0, sticky='nsew')
    scroll = ttk.Scrollbar(body, orient='vertical', command=notes.yview)
    scroll.grid(row=0, column=1, sticky='ns')
    notes.configure(yscrollcommand=scroll.set)
    notes.insert('1.0', explanation(meta))
    notes.configure(state='disabled')
    ttk.Button(panel, text='Close', command=window.destroy).grid(row=4, column=0, sticky='e')
    workspace.theme.apply_widgets(window)
    return window
