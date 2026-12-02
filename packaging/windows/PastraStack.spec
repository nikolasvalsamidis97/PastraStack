# Both executables share the same bundled libraries in one portable folder.
from pathlib import Path
from PyInstaller.utils.hooks import copy_metadata, collect_data_files

root = Path(SPECPATH).parents[1]
datas = [(str(root/'LICENSE'), 'licenses/pastrastack')]
for package in ('pastrastack', 'numpy', 'scipy', 'astropy', 'matplotlib', 'drizzle', 'pillow', 'certifi'):
    datas += copy_metadata(package)
datas += collect_data_files('drizzle', excludes=['tests/**'])
a = Analysis([str(root/'packaging/macos/launcher.py')],
    pathex=[str(root/'src')], datas=datas,
    hiddenimports=['pastrastack.gui_worker', 'drizzle.resample', 'drizzle.cdrizzle'],
    hooksconfig={'matplotlib': {'backends': ['TkAgg', 'Agg']}},
    excludes=['pytest', 'IPython', 'notebook', 'tkinter.test'], noarchive=False)
pyz = PYZ(a.pure)
gui = EXE(pyz, a.scripts, [], exclude_binaries=True, name='PastraStack',
    debug=False, strip=False, upx=False, console=False)
worker = EXE(pyz, a.scripts, [], exclude_binaries=True, name='PastraStackWorker',
    debug=False, strip=False, upx=False, console=True)
coll = COLLECT(gui, worker, a.binaries, a.datas, strip=False, upx=False, name='PastraStack')
