"""Stamp bundled apps with their exact source commit."""
from pathlib import Path
import os
import subprocess

root = Path(__file__).resolve().parents[1]
sha = os.environ.get('GITHUB_SHA') or subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=root, text=True).strip()
(root/'src/pastrastack/_build_info.py').write_text(f'SOURCE_COMMIT = {sha!r}\n')
