"""Run in VS Code: create 1,000 exposures per scenario, reconstruct, then plot.

This performs the moderate-atmosphere case with Mean and Drizzle; allow several
minutes and about 1 GB of free disk space. Each run gets a new folder; previous runs are retained.
To view an existing run without computing again, run plot_synthetic_reconstruction.py.
"""
from datetime import datetime
from pathlib import Path
import sys

PROJECT = Path(__file__).resolve().parents[1]
REPO = PROJECT if (PROJECT/'src/pastrastack').is_dir() else PROJECT/'PastraStack'
sys.path.insert(0, str(REPO/'src'))
sys.path.insert(0, str(REPO/'validation'))
from photon_reconstruction import main

FRAMES = 1000
CASES = ['atmosphere']  # Original controls: partition, translation, rotation, calibration, seeing
ATMOSPHERE_PROFILE = 'moderate'  # 'severe' reproduces the previous wider quality gap
PHOTON_SCALE = 0.65  # 65% of the original photon budget
OUTPUT = Path(__file__).resolve().parent/'Synthetic_reconstruction'/datetime.now().strftime('%Y%m%d_%H%M%S')

if __name__ == '__main__':
    main(['--output', str(OUTPUT), '--frames', str(FRAMES),
          '--cases', *CASES, '--photon-scale', str(PHOTON_SCALE),
          '--atmosphere-profile', ATMOSPHERE_PROFILE, '--show'])
