"""Build dist/PastraStack using a private Python 3.13 Windows environment."""
from pathlib import Path
import struct
import subprocess
import sys
import venv


def main():
    if sys.platform != 'win32' or struct.calcsize('P') != 8 or sys.version_info[:2] != (3, 13):
        raise SystemExit('This build requires 64-bit Python 3.13 on Windows.')
    root = Path(__file__).resolve().parents[2]
    environment = root/'.venv-app'
    python = environment/'Scripts/python.exe'
    if not python.exists():
        venv.create(environment, with_pip=True)
    def run(*args):
        subprocess.run([str(python), *args], cwd=root, check=True)
    run('-m', 'pip', 'install', '--only-binary=:all:', '-r', 'packaging/windows/requirements-build.txt')
    run('-m', 'pip', 'install', '--no-deps', '-e', '.')
    run('-m', 'pip', 'check')
    run('-m', 'PyInstaller', '--noconfirm', 'packaging/windows/PastraStack.spec')
    print(f'Built: {root / "dist/PastraStack/PastraStack.exe"}')


if __name__ == '__main__':
    main()
