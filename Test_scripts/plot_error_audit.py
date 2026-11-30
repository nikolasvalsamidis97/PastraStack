"""Run in VS Code to inspect the saved pipeline error audit, without restacking."""
from pathlib import Path
import sys

PROJECT = Path(__file__).resolve().parents[1]
REPO = PROJECT if (PROJECT/'src/pastrastack').is_dir() else PROJECT/'PastraStack'
sys.path.insert(0, str(REPO/'src'))
sys.path.insert(0, str(REPO/'validation'))
from pipeline_error_audit import main

if __name__ == '__main__':
    reports = list((Path(__file__).resolve().parent/'Synthetic_reconstruction').glob('*/error_audit*/report.json'))
    if not reports:
        raise SystemExit('No saved pipeline error audit found.')
    audit = max(reports, key=lambda path: path.stat().st_mtime).parent
    main(['--output', str(audit), '--plot-only', '--show'])
