"""Confirm the shipped Windows app creates a visible window and closes cleanly."""
import ctypes
from ctypes import wintypes
from pathlib import Path
import subprocess
import sys
import tempfile
import time

user32 = ctypes.windll.user32
callback_type = ctypes.WINFUNCTYPE(wintypes.BOOL, wintypes.HWND, wintypes.LPARAM)
user32.EnumWindows.argtypes = [callback_type, wintypes.LPARAM]
user32.GetWindowTextW.argtypes = [wintypes.HWND, wintypes.LPWSTR, ctypes.c_int]
user32.IsWindowVisible.argtypes = [wintypes.HWND]
user32.GetWindowThreadProcessId.argtypes = [wintypes.HWND, ctypes.POINTER(wintypes.DWORD)]
user32.PostMessageW.argtypes = [wintypes.HWND, wintypes.UINT, wintypes.WPARAM, wintypes.LPARAM]
exe = Path(sys.argv[1]).resolve()/'PastraStack.exe'
with tempfile.TemporaryDirectory() as folder:
    process = subprocess.Popen([str(exe)], cwd=folder)
    try:
        windows = []
        @callback_type
        def visit(hwnd, _):
            pid = wintypes.DWORD()
            user32.GetWindowThreadProcessId(hwnd, ctypes.byref(pid))
            title = ctypes.create_unicode_buffer(512)
            user32.GetWindowTextW(hwnd, title, 512)
            if pid.value == process.pid and user32.IsWindowVisible(hwnd) and 'PastraStack' in title.value:
                windows.append(hwnd)
            return True
        deadline = time.monotonic()+60
        while not windows and time.monotonic() < deadline:
            assert process.poll() is None, f'App exited early: {process.returncode}'
            user32.EnumWindows(visit, 0)
            time.sleep(.25)
        assert windows, 'No visible PastraStack window appeared'
        user32.PostMessageW(windows[0], 0x0010, 0, 0)  # WM_CLOSE: normal app shutdown
        assert process.wait(timeout=20) == 0
        print('Bundled Windows GUI creates a visible window and closes cleanly: passed')
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()
