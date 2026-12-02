"""Build dist/PastraStack.app with a private, pinned Python environment."""
import argparse
import os
from pathlib import Path
import platform
import subprocess
import sys
import venv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--signing-identity', help='Developer ID Application certificate name in Keychain')
    args = parser.parse_args()
    if sys.platform != 'darwin' or platform.machine() not in ('arm64', 'x86_64') or sys.version_info[:2] != (3,13):
        raise SystemExit('This build configuration requires Python 3.13 on Apple Silicon or Intel macOS.')
    if args.signing_identity:
        identities = subprocess.check_output(['security', 'find-identity', '-v', '-p', 'codesigning'], text=True)
        if not args.signing_identity.startswith('Developer ID Application:') or args.signing_identity not in identities:
            parser.error('A valid matching Developer ID Application identity is required in Keychain')
        os.environ['PASTRASTACK_SIGNING_IDENTITY'] = args.signing_identity
    root = Path(__file__).resolve().parents[2]
    environment = root/'.venv-app'
    if not (environment/'bin/python').exists():
        venv.create(environment, with_pip=True)
    python = str(environment/'bin/python')
    def run(*args):
        subprocess.run([python, *args], cwd=root, check=True)
    run('-m', 'pip', 'install', '-r', 'packaging/macos/requirements-build.txt')
    run('-m', 'pip', 'install', '--no-deps', '-e', '.')
    run('-m', 'PyInstaller', '--noconfirm', 'packaging/macos/PastraStack.spec')
    print(f'Built: {root / "dist/PastraStack.app"}')


if __name__ == '__main__':
    main()
