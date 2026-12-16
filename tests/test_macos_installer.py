"""Simulate local macOS updates without touching an installed app."""

import importlib.util
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace

import pytest


@pytest.mark.parametrize('running', ['at_start', 'during_staging', 'never'])
def test_local_install_checks_for_relaunch(tmp_path, monkeypatch, running):
    script = Path(__file__).resolve().parents[1] / 'packaging/macos/install_local.py'
    spec = importlib.util.spec_from_file_location('install_local', script)
    installer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(installer)
    monkeypatch.setattr(installer, '__file__', str(tmp_path / 'packaging/macos/install_local.py'))
    monkeypatch.setattr(installer, 'sys', SimpleNamespace(platform='darwin'))
    monkeypatch.setattr(sys, 'argv', ['install_local.py'])
    monkeypatch.setattr(Path, 'home', classmethod(lambda cls: tmp_path))

    source = tmp_path / 'dist/PastraStack.app'
    destination = tmp_path / 'Applications/PastraStack.app'
    for app, version in [(source, 'new'), (destination, 'old')]:
        (app / 'Contents').mkdir(parents=True)
        (app / 'Contents/Info.plist').write_text(version)
    staged = False

    def fake_run(*command):
        nonlocal staged
        if command[0] == 'ditto' and command[1] == source:
            shutil.copytree(source, command[2])
            staged = True

    def processes(command, *, text):
        assert command == ['ps', '-axww', '-o', 'comm='] and text
        if running == 'at_start' or (staged and running == 'during_staging'):
            return f'{destination}/Contents/MacOS/PastraStack\n'
        return '/bin/zsh\n'

    monkeypatch.setattr(installer, 'run', fake_run)
    monkeypatch.setattr(installer, 'unregister', lambda bundle: None)
    monkeypatch.setattr(installer, 'subprocess', SimpleNamespace(check_output=processes))
    if running == 'never':
        installer.main()
    else:
        with pytest.raises(SystemExit) as exc:
            installer.main()
        assert exc.value.code == 2
    assert staged == (running != 'at_start')
    assert (destination / 'Contents/Info.plist').read_text() == ('new' if running == 'never' else 'old')
    assert not list(destination.parent.glob('.pastrastack-install-*'))


@pytest.mark.parametrize('returncode,message,raises', [
    (0, '', False), (1, 'failed to unregister: -10814', False),
    (1, 'permission denied', True)])
def test_unregister_tolerates_only_already_absent_apps(monkeypatch, returncode, message, raises):
    import subprocess
    script = Path(__file__).resolve().parents[1] / 'packaging/macos/install_local.py'
    spec = importlib.util.spec_from_file_location('install_local', script)
    installer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(installer)
    response = SimpleNamespace(returncode=returncode, stdout='', stderr=message, args=['lsregister'])
    monkeypatch.setattr(installer.subprocess, 'run', lambda *args, **kwargs: response)
    if raises:
        with pytest.raises(subprocess.CalledProcessError): installer.unregister('/example.app')
    else:
        installer.unregister('/example.app')
