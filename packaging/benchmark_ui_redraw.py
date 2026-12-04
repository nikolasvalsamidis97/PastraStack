"""Measure actual Tk painting, including large Retina windows (not idle timers).

Run with the GUI Python. --max-median-ms can impose a local performance budget;
results depend on the display/backend and should be compared on the same machine.
The fixture uses generated images and isolated preferences, never user data.
"""
import argparse
import json
from pathlib import Path
import statistics
import tempfile
import time
import tkinter as tk
from unittest.mock import patch

import numpy as np
from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples', type=int, default=20)
    parser.add_argument('--max-median-ms', type=float)
    args = parser.parse_args()
    if args.samples < 3: parser.error('Use at least three samples')
    results = []
    with tempfile.TemporaryDirectory() as folder:
        with patch('pastrastack.gui.DialogHistory', lambda: DialogHistory(Path(folder)/'prefs.json')):
            root = tk.Tk()
            app = PastraStackApp(root)
        failures = []
        root.report_callback_exception = lambda t,v,tb: failures.append(str(v))
        try:
            root.maxsize(3000,2000)
            root.update()
            for loaded in (False, True):
                if loaded:
                    app.figure.clear()
                    for i in range(3):
                        ax = app.figure.add_subplot(1,3,i+1)
                        ax.imshow(np.random.default_rng(i).random((256,256)), origin='lower')
                        ax.set_title('Loaded image')
                    app.theme.figure(app.figure)
                    app.canvas.draw()
                for width,height in ((1400,820),(2500,1380)):
                    root.geometry(f'{width}x{height}')
                    root.update()
                    button = app.browser.choose_folder_button
                    samples = []
                    for index in range(args.samples+2):
                        started = time.perf_counter()
                        button.state(['active'] if index%2 else ['!active'])
                        root.update()  # Flush native painting, not just Python callbacks.
                        if index >= 2: samples.append((time.perf_counter()-started)*1000)
                    results.append(dict(images_loaded=loaded,width=root.winfo_width(),height=root.winfo_height(),
                                        median_ms=round(statistics.median(samples),1),
                                        p95_ms=round(float(np.percentile(samples,95)),1)))
            assert not failures, failures
        finally:
            root.destroy()
    print(json.dumps(results,indent=2))
    if args.max_median_ms is not None:
        assert all(row['median_ms'] < args.max_median_ms for row in results), results


if __name__ == '__main__': main()
