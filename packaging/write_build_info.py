"""Identify the actual source tree, including unpublished local changes."""
import hashlib
from pathlib import Path
import os
import subprocess

root = Path(__file__).resolve().parents[1]
sha = os.environ.get('GITHUB_SHA') or subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=root, text=True).strip()
dirty = bool(subprocess.check_output(['git', 'status', '--porcelain', '--untracked-files=normal'],
                                    cwd=root, text=True).strip())
digest = hashlib.sha256()
files = [root/'pyproject.toml']
files.extend(p for p in (root/'src/pastrastack').rglob('*')
             if p.is_file() and '__pycache__' not in p.parts and p.name != '_build_info.py')
for path in sorted(files):
    digest.update(path.relative_to(root).as_posix().encode() + b'\0')
    digest.update(path.read_bytes())
    digest.update(b'\0')
(root/'src/pastrastack/_build_info.py').write_text(
    f'SOURCE_COMMIT = {sha!r}\nSOURCE_DIRTY = {dirty!r}\nSOURCE_DIGEST = {digest.hexdigest()!r}\n')
