"""Run in VS Code: test a 32-frame reference on three 1,000-exposure scenes.

Allow several minutes and approximately 1 GB, plus 1 GB if generating the first
scene. No production alignment settings are changed. Use the plot script to
reopen results without repeating the experiment.
"""
from datetime import datetime
from pathlib import Path
import sys

PROJECT = Path(__file__).resolve().parents[1]
REPO = PROJECT if (PROJECT/'src/pastrastack').is_dir() else PROJECT/'PastraStack'
sys.path.insert(0, str(REPO/'src'))
sys.path.insert(0, str(REPO/'validation'))
from multiframe_reference_trial import main
from photon_reconstruction import main as generate_original

SCRIPTS = Path(__file__).resolve().parent
ORIGINAL = SCRIPTS/'Synthetic_reconstruction/20261130_atmosphere_moderate_1000'
OUTPUT = SCRIPTS/'Reference_comparison'/datetime.now().strftime('%Y%m%d_%H%M%S')

if __name__ == '__main__':
    if not (ORIGINAL/'report.json').exists():
        generate_original(['--output', str(ORIGINAL), '--frames', '1000', '--cases', 'atmosphere',
                           '--photon-scale', '0.65', '--atmosphere-profile', 'moderate'])
    main(['--original', str(ORIGINAL), '--output', str(OUTPUT), '--show'])
