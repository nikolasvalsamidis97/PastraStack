"""Run in VS Code to open the latest saved synthetic comparison (no restacking).

Use Previous/Next case to switch scenarios, and the Matplotlib toolbar to pan
and zoom. The final view shows the best 5%. The Raw exposure slider browses input frames.
"""
from pathlib import Path
import sys

PROJECT = Path(__file__).resolve().parents[1]
REPO = PROJECT if (PROJECT/'src/pastrastack').is_dir() else PROJECT/'PastraStack'
sys.path.insert(0, str(REPO/'src'))
sys.path.insert(0, str(REPO/'validation'))
from photon_reconstruction import main

# Set RUN to a particular run folder if desired; None opens the latest one.
RUN = None
if __name__ == '__main__':
    if RUN is None:
        reports = sorted((Path(__file__).resolve().parent/'Synthetic_reconstruction').glob('*/report.json'))
        if not reports:
            raise SystemExit('No saved comparison found. Run test_synthetic_reconstruction.py first.')
        RUN = max(reports, key=lambda path: path.stat().st_mtime).parent
    main(['--output', str(RUN), '--plot-only', '--show'])
