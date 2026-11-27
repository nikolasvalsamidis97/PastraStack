import sys

from pastrastack.desktop import worker_command


def test_python_worker_command(monkeypatch):
    monkeypatch.delattr(sys, 'frozen', raising=False)
    assert worker_command() == [sys.executable, '-u', '-m', 'pastrastack.gui_worker']


def test_bundled_worker_uses_app_executable(monkeypatch):
    monkeypatch.setattr(sys, 'frozen', True, raising=False)
    monkeypatch.setattr(sys, 'executable', '/Applications/PastraStack.app/Contents/MacOS/PastraStack')
    assert worker_command() == [sys.executable, '--pastrastack-worker']
