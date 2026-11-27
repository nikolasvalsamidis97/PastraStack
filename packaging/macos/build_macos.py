"""Build dist/PastraStack.app with a private, pinned Python environment."""
from pathlib import Path
import platform
import subprocess
import sys
import venv


def main():
    if sys.platform != 'darwin' or platform.machine() != 'arm64' or sys.version_info[:2] != (3,13):
        raise SystemExit('This build configuration requires Python 3.13 on Apple Silicon macOS.')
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
