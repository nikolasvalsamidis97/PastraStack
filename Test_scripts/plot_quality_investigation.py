"""Run this file in VS Code to view the saved quality and speed experiments.

Previous/Next switches between the summary and twelve image comparisons.
The Matplotlib toolbar provides pan and zoom. This does not rerun stacking.
"""
from pathlib import Path
import json
import sys

PROJECT = Path(__file__).resolve().parents[1]
REPO = PROJECT if (PROJECT / 'src/pastrastack').is_dir() else PROJECT / 'PastraStack'
sys.path.insert(0, str(REPO / 'validation'))
from quality_investigation_plots import main

if __name__ == '__main__':
    roots = {Path(__file__).resolve().parent, REPO.parent / 'Test_scripts'}
    reports = [p for root in roots for p in (root / 'Quality_investigation').glob('*/centroid_report.json')
               if len(json.loads(p.read_text()).get('scenes', {})) == 3
               and (p.parent / 'combined_processing_times.json').exists()]
    if not reports:
        raise SystemExit('No complete experiment found. See validation/QUALITY_OPTIMIZATION_REPORT.md.')
    result = max(reports, key=lambda p: p.stat().st_mtime).parent
    main(['--output', str(result), '--show'])
