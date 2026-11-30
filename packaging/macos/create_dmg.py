"""Wrap an existing signed app in a compressed drag-to-Applications disk image."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('app', type=Path, help='Existing PastraStack.app bundle')
    parser.add_argument('output', type=Path, help='Destination .dmg (must not exist)')
    args = parser.parse_args()
    if sys.platform != 'darwin':
        parser.error('Disk image creation requires macOS')
    app, output = args.app.expanduser().resolve(), args.output.expanduser().absolute()
    if app.name != 'PastraStack.app' or not (app/'Contents/Info.plist').is_file():
        parser.error('Choose a complete PastraStack.app bundle')
    if output.suffix.lower() != '.dmg' or output.exists():
        parser.error('Choose a new output path ending in .dmg')
    subprocess.run(['codesign', '--verify', '--deep', '--strict', str(app)], check=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='pastrastack-dmg-') as temporary:
        stage = Path(temporary)/'image'
        stage.mkdir()
        # ditto preserves the app signature, executable modes and library links.
        subprocess.run(['ditto', str(app), str(stage/app.name)], check=True)
        (stage/'Applications').symlink_to('/Applications', target_is_directory=True)
        subprocess.run(['hdiutil', 'create', '-volname', 'PastraStack', '-srcfolder', str(stage),
                        '-fs', 'HFS+', '-format', 'UDZO', str(output)], check=True)
    subprocess.run(['hdiutil', 'verify', str(output)], check=True)
    print(f'Created: {output}')


if __name__ == '__main__':
    main()
