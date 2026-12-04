import sys

from pastrastack.desktop import worker_command


def test_frozen_plot_cache_is_stable_and_separate_for_moved_bundles(monkeypatch, tmp_path):
    from pastrastack.desktop import configure_plot_cache
    import os
    from pathlib import Path
    monkeypatch.setattr(sys, 'frozen', True, raising=False)
    monkeypatch.setattr(sys, '_MEIPASS', str(tmp_path/'app/Frameworks'), raising=False)
    monkeypatch.setattr(sys, 'platform', 'linux')
    monkeypatch.setenv('XDG_CACHE_HOME', str(tmp_path/'cache'))
    monkeypatch.setenv('MPLCONFIGDIR', str(tmp_path/'temporary'))
    configure_plot_cache()
    first = os.environ['MPLCONFIGDIR']
    assert Path(first).is_dir()
    configure_plot_cache()
    assert os.environ['MPLCONFIGDIR'] == first
    monkeypatch.setattr(sys, '_MEIPASS', str(tmp_path/'moved/Frameworks'))
    configure_plot_cache()
    assert os.environ['MPLCONFIGDIR'] != first


def test_plot_cache_preserves_python_and_onefile_settings(monkeypatch, tmp_path):
    from pastrastack.desktop import configure_plot_cache
    import os
    monkeypatch.setenv('MPLCONFIGDIR', str(tmp_path/'user-cache'))
    monkeypatch.delattr(sys, 'frozen', raising=False)
    configure_plot_cache()
    assert os.environ['MPLCONFIGDIR'] == str(tmp_path/'user-cache')
    monkeypatch.setattr(sys, 'frozen', True, raising=False)
    monkeypatch.setattr(sys, '_MEIPASS', str(tmp_path/'_MEI12345'), raising=False)
    configure_plot_cache()
    assert os.environ['MPLCONFIGDIR'] == str(tmp_path/'user-cache')


def test_unwritable_cache_keeps_temporary_fallback(monkeypatch, tmp_path):
    from pastrastack.desktop import configure_plot_cache
    import os
    monkeypatch.setattr(sys, 'frozen', True, raising=False)
    monkeypatch.setattr(sys, '_MEIPASS', str(tmp_path/'app'), raising=False)
    monkeypatch.setattr(sys, 'platform', 'linux')
    blocked = tmp_path/'file'; blocked.write_text('not a folder')
    monkeypatch.setenv('XDG_CACHE_HOME', str(blocked))
    monkeypatch.setenv('MPLCONFIGDIR', str(tmp_path/'temporary'))
    configure_plot_cache()
    assert os.environ['MPLCONFIGDIR'] == str(tmp_path/'temporary')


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
