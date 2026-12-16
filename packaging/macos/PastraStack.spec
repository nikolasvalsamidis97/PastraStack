# Run from the repository using python -m PyInstaller packaging/macos/PastraStack.spec.
from pathlib import Path
import os
import platform
import runpy
import tomllib
from PyInstaller.utils.hooks import copy_metadata, collect_data_files
from macholib.MachO import MachO
from macholib.mach_o import LC_BUILD_VERSION, LC_VERSION_MIN_MACOSX

root = Path(SPECPATH).parents[1]
runpy.run_path(str(root/'packaging/write_build_info.py'))
version = tomllib.loads((root/'pyproject.toml').read_text())['project']['version']
signing_identity = os.environ.get('PASTRASTACK_SIGNING_IDENTITY')
datas = [(str(root / 'LICENSE'), 'licenses/pastrastack')]
for package in ('pastrastack', 'numpy', 'scipy', 'astropy', 'matplotlib', 'drizzle', 'pillow', 'certifi'):
    datas += copy_metadata(package)
datas += collect_data_files('drizzle', excludes=['tests/**'])
datas += collect_data_files('pastrastack', includes=['assets/*.png', 'assets/fonts/*'])

a = Analysis(
    [str(root / 'packaging/macos/launcher.py')],
    pathex=[str(root / 'src')],
    datas=datas,
    hiddenimports=['pastrastack.'+name for name in (
        'gui_worker', 'alignment', 'detection', 'resampling', 'core', 'processing',
        'pipeline', 'binary_psf', 'wide_pairs', 'measurement_batch')]
        + ['drizzle.resample', 'drizzle.cdrizzle'],
    hooksconfig={'matplotlib': {'backends': ['TkAgg', 'Agg']}},
    excludes=['pytest', 'IPython', 'notebook', 'tkinter.test'],
    noarchive=False,
)
# A newer Python/Tk may require a newer OS. Do not label such a local build as
# compatible with older Macs. Release builds on older SDKs retain their floor.
minimum = (15, 0, 0) if platform.machine() == 'x86_64' else (14, 0, 0)
for _, binary_path, _ in a.binaries:
    for header in MachO(binary_path).headers:
        for command, payload, _ in header.commands:
            if command.cmd in (LC_BUILD_VERSION, LC_VERSION_MIN_MACOSX):
                version_hex = payload.minos if command.cmd == LC_BUILD_VERSION else payload.version
                minimum = max(minimum, (version_hex >> 16, (version_hex >> 8) & 255, version_hex & 255))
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
    icon=str(root/'packaging/artwork/PastraStack.icns'),
    bundle_identifier='org.pastrastack.desktop', version=version,
    info_plist={
        'CFBundleDisplayName': 'PastraStack',
        'CFBundleShortVersionString': version,
        'CFBundleVersion': version,
        'LSMinimumSystemVersion': '.'.join(map(str, minimum)),
        'NSHighResolutionCapable': True,
        'NSHumanReadableCopyright': 'PastraStack contributors. BSD 3-Clause License.',
        'NSDocumentsFolderUsageDescription': 'Open astronomical observations and save processed images.',
        'NSDownloadsFolderUsageDescription': 'Open downloaded astronomical FITS observations.',
        'NSDesktopFolderUsageDescription': 'Open observations and save processed images on your Desktop.',
    },
)
