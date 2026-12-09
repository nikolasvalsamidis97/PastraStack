"""Publish a complete immutable desktop release, then advance latest links."""
from pathlib import Path
import hashlib
import os
import subprocess
import tomllib


def main():
    repository, sha = os.environ['GITHUB_REPOSITORY'], os.environ['GITHUB_SHA']
    def gh(*args):
        return subprocess.check_output(['gh', *args], text=True).strip()
    current = gh('api', f'repos/{repository}/commits/main', '--jq', '.sha')
    if current != sha:
        print('A newer commit is building; retain the last complete release.')
        return
    folder = Path('release-assets')
    names = ['PastraStack-macOS-arm64.dmg', 'PastraStack-macOS-Intel.dmg', 'PastraStack-Windows-x64.zip']
    assets = [folder/name for name in names]
    if any(not p.is_file() or p.stat().st_size < 1_000_000 for p in assets):
        raise SystemExit('All three desktop packages must be present before publication.')
    hashes = folder/'SHA256SUMS.txt'
    hashes.write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in assets))
    version = tomllib.loads(Path('pyproject.toml').read_text())['project']['version']
    tag = f'desktop-{version}.{os.environ["GITHUB_RUN_NUMBER"]}'
    notes = folder/'release-notes.md'
    notes.write_text(f'''All three applications below are built and tested from source commit `{sha}`.

Choose **PastraStack-macOS-arm64.dmg** for an Apple Silicon Mac, **PastraStack-macOS-Intel.dmg** for an Intel Mac, or **PastraStack-Windows-x64.zip** for Windows (extract the whole folder).

Python is bundled. macOS apps are ad-hoc signed, without notarization; Windows is unsigned. See [installation instructions](https://github.com/{repository}/blob/{sha}/INSTALL.md).

This is the current development desktop build, including requested-only stacking with group/pass progress, PSF selection, cluster scale calibration, gamma, inversion and histogram controls. Scientific calibration uncertainties are formal estimates; transferring a cluster scale does not calibrate target pointing or north. PyPI is distributed separately.

Future successful main-branch builds replace the latest download links only after all three platforms pass. Existing installed apps must be replaced manually.
''')
    title = f'PastraStack {version} · Mac and Windows · {sha[:7]}'
    # Draft creation and asset upload happen before exposing it as latest.
    gh('release', 'create', tag, '--repo', repository, '--target', sha, '--draft',
       '--title', title, '--notes-file', str(notes), *map(str, [*assets, hashes]))
    gh('release', 'edit', tag, '--repo', repository, '--draft=false', '--latest')
    print(f'https://github.com/{repository}/releases/tag/{tag}')


if __name__ == '__main__':
    main()
