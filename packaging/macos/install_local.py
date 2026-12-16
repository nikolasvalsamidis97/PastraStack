"""Install the development app without moving the installed bundle's identity.

Moving an installed .app into a backup directory can make macOS launchers follow
that older bundle. Preserve the outer directory and keep backups out of app
discovery instead. No observation files or preferences are changed.
"""

import argparse
from datetime import datetime
import os
from pathlib import Path
import subprocess
import sys
import tempfile

LSREGISTER = '/System/Library/Frameworks/CoreServices.framework/Frameworks/LaunchServices.framework/Support/lsregister'


def run(*command):
    subprocess.run(list(map(str, command)), check=True)


def unregister(bundle):
    # Launch Services returns kLSApplicationNotFoundErr for a build that was
    # already unregistered. That is the desired state, not an install failure.
    result = subprocess.run([LSREGISTER, '-u', str(bundle)], capture_output=True, text=True)
    if result.returncode and '-10814' not in result.stdout + result.stderr:
        raise subprocess.CalledProcessError(result.returncode, result.args,
                                            output=result.stdout, stderr=result.stderr)


def require_closed(parser):
    # Inspect executable paths, not arguments of shells or build tools.
    processes = subprocess.check_output(['ps', '-axww', '-o', 'comm='], text=True)
    if any(path.rstrip().endswith('/Contents/MacOS/PastraStack')
           for path in processes.splitlines()):
        parser.error('Close PastraStack and its workers, then retry the update. '
                     'The installed app has not been replaced.')


def bundles(root):
    for folder, directories, _ in os.walk(root):
        for name in list(directories):
            if name.endswith('.app'):
                directories.remove(name)
                yield Path(folder)/name


def main():
    root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('app', nargs='?', type=Path, default=root/'dist/PastraStack.app')
    args = parser.parse_args()
    if sys.platform != 'darwin':
        parser.error('This installer is for macOS.')
    source = args.app.expanduser().resolve()
    destination = Path.home()/'Applications/PastraStack.app'
    if source == destination.resolve() or not (source/'Contents/Info.plist').is_file():
        parser.error('Supply a built app distinct from the installed app.')
    run('codesign', '--verify', '--deep', '--strict', source)
    require_closed(parser)
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    # Migrate development backups made by older installation workflows. A
    # .noindex directory keeps Spotlight from offering these as launch targets.
    for name in ('installed-backups', 'dmg-source'):
        old = root/'build'/name
        if old.exists():
            for bundle in bundles(old):
                unregister(bundle)
            hidden = old.with_name(name+'.noindex')
            if hidden.exists():
                old.rename(hidden/('legacy-'+stamp))
            else:
                old.rename(hidden)
    backups = root/'build/installed-backups.noindex'
    backups.mkdir(parents=True, exist_ok=True)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        backup = backups/f'PastraStack-{stamp}.zip'
        run('ditto', '-c', '-k', '--sequesterRsrc', '--keepParent', destination, backup)
        print(f'Previous app archived: {backup}')
    destination.mkdir(exist_ok=True)
    inode = destination.stat().st_ino
    with tempfile.TemporaryDirectory(prefix='.pastrastack-install-', suffix='.noindex', dir=destination.parent) as temporary:
        stage = Path(temporary)/'PastraStack.app'
        run('ditto', source, stage)
        run('codesign', '--verify', '--deep', '--strict', stage)
        previous = Path(temporary)/'PreviousContents'
        # Backing up and staging can take seconds. A relaunched PyInstaller
        # process would read the new archive using the previous build's offsets.
        require_closed(parser)
        if (destination/'Contents').exists():
            (destination/'Contents').rename(previous)
        try:
            (stage/'Contents').rename(destination/'Contents')
            run('codesign', '--verify', '--deep', '--strict', destination)
        except Exception:
            if (destination/'Contents').exists():
                (destination/'Contents').rename(Path(temporary)/'FailedContents')
            if previous.exists():
                previous.rename(destination/'Contents')
            raise
    assert destination.stat().st_ino == inode
    # The distributable remains on disk; make the installed copy the registered
    # launch target instead of a build artifact with the same bundle identifier.
    unregister(source)
    run(LSREGISTER, '-f', destination)
    print(f'Installed and registered: {destination}')


if __name__ == '__main__':
    main()
