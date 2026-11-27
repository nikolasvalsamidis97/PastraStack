import sys

from pastrastack.desktop import worker_command


def test_python_worker_command(monkeypatch):
    monkeypatch.delattr(sys, 'frozen', raising=False)
    assert worker_command() == [sys.executable, '-u', '-m', 'pastrastack.gui_worker']


def test_bundled_worker_uses_app_executable(monkeypatch):
    monkeypatch.setattr(sys, 'platform', 'darwin')
    monkeypatch.setattr(sys, 'frozen', True, raising=False)
    monkeypatch.setattr(sys, 'executable', '/Applications/PastraStack.app/Contents/MacOS/PastraStack')
    assert worker_command() == [sys.executable, '--pastrastack-worker']


def test_windows_bundle_uses_console_worker(monkeypatch, tmp_path):
    monkeypatch.setattr(sys, 'frozen', True, raising=False)
    monkeypatch.setattr(sys, 'platform', 'win32')
    monkeypatch.setattr(sys, 'executable', str(tmp_path/'PastraStack.exe'))
    assert worker_command() == [str(tmp_path/'PastraStackWorker.exe'), '--pastrastack-worker']
