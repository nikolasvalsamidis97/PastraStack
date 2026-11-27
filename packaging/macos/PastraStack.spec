# Run from the repository using python -m PyInstaller packaging/macos/PastraStack.spec.
from pathlib import Path
from PyInstaller.utils.hooks import copy_metadata, collect_data_files

root = Path(SPECPATH).parents[1]
datas = [(str(root / 'LICENSE'), 'licenses/pastrastack')]
for package in ('pastrastack', 'numpy', 'scipy', 'astropy', 'matplotlib', 'drizzle', 'pillow'):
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
    console=False, argv_emulation=False, target_arch='arm64',
    codesign_identity=None, entitlements_file=None,
)
coll = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name='PastraStack')
app = BUNDLE(
    coll, name='PastraStack.app',
    bundle_identifier='org.pastrastack.desktop', version='0.1.1b2',
    info_plist={
        'CFBundleDisplayName': 'PastraStack',
        'CFBundleShortVersionString': '0.1.1',
        'LSMinimumSystemVersion': '14.0',
        'NSHighResolutionCapable': True,
        'NSHumanReadableCopyright': 'PastraStack contributors. BSD 3-Clause License.',
        'NSDocumentsFolderUsageDescription': 'Open astronomical observations and save processed images.',
        'NSDownloadsFolderUsageDescription': 'Open downloaded astronomical FITS observations.',
        'NSDesktopFolderUsageDescription': 'Open observations and save processed images on your Desktop.',
    },
)
