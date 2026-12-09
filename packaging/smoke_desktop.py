"""Run each desktop check with fail-fast exit handling on every platform."""
import subprocess
import sys

for name in ('astrometry', 'binary', 'cluster_display', 'measurement_batch', 'workbench'):
    subprocess.run([sys.executable, f'packaging/smoke_{name}.py'], check=True, timeout=180)
