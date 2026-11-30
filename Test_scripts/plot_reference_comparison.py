"""Run in VS Code: inspect the three-scene single/multiple-reference trial.

Click Blink stacks to switch between the final stacks in one fixed plot,
with identical contrast, pixel rendering and preserved pan/zoom.
"""
from pathlib import Path
import json
import sys

PROJECT = Path(__file__).resolve().parents[1]
REPO = PROJECT if (PROJECT/'src/pastrastack').is_dir() else PROJECT/'PastraStack'
sys.path.insert(0, str(REPO/'src'))
sys.path.insert(0, str(REPO/'validation'))
from multiframe_reference_trial import main

if __name__ == '__main__':
    reports = [p for p in (Path(__file__).resolve().parent/'Reference_comparison').glob('*/report.json')
               if json.loads(p.read_text()).get('decision') != 'pending']
    if not reports:
        raise SystemExit('Run test_reference_comparison.py first.')
    result = max(reports, key=lambda p: p.stat().st_mtime).parent
    main(['--output', str(result), '--plot-only', '--show'])
