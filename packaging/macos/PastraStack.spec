# Run from the repository using python -m PyInstaller packaging/macos/PastraStack.spec.
from pathlib import Path
import os
import platform
import tomllib
from PyInstaller.utils.hooks import copy_metadata, collect_data_files

root = Path(SPECPATH).parents[1]
version = tomllib.loads((root/'pyproject.toml').read_text())['project']['version']
signing_identity = os.environ.get('PASTRASTACK_SIGNING_IDENTITY')
datas = [(str(root / 'LICENSE'), 'licenses/pastrastack')]
for package in ('pastrastack', 'numpy', 'scipy', 'astropy', 'matplotlib', 'drizzle', 'pillow', 'certifi'):
    datas += copy_metadata(package)
datas += collect_data_files('drizzle', excludes=['tests/**'])

a = Analysis(
    [str(root / 'packaging/macos/launcher.py')],
    pathex=[str(root / 'src')],
    datas=datas,
    hiddenimports=['pastrastack.gui_worker', 'drizzle.resample', 'drizzle.cdrizzle'],
    hooksconfig={'matplotlib': {'backends': ['TkAgg', 'Agg']}},
    excludes=['pytest', 'IPython', 'notebook', 'tkinter.test'],
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz, a.scripts, [], exclude_binaries=True,
    name='PastraStack', debug=False, strip=False, upx=False,
    console=False, argv_emulation=False, target_arch=platform.machine(),
    codesign_identity=signing_identity, entitlements_file=None,
)
coll = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name='PastraStack')
app = BUNDLE(
    coll, name='PastraStack.app',
    bundle_identifier='org.pastrastack.desktop', version=version,
    info_plist={
        'CFBundleDisplayName': 'PastraStack',
        'CFBundleShortVersionString': version,
        'CFBundleVersion': version,
        'LSMinimumSystemVersion': '15.0' if platform.machine() == 'x86_64' else '14.0',
        'NSHighResolutionCapable': True,
        'NSHumanReadableCopyright': 'PastraStack contributors. BSD 3-Clause License.',
        'NSDocumentsFolderUsageDescription': 'Open astronomical observations and save processed images.',
        'NSDownloadsFolderUsageDescription': 'Open downloaded astronomical FITS observations.',
        'NSDesktopFolderUsageDescription': 'Open observations and save processed images on your Desktop.',
    },
)
