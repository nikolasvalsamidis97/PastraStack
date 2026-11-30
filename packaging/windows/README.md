# Windows desktop build

The portable ZIP includes Python, Tk, NumPy, SciPy, Astropy, Matplotlib and Drizzle.
Users extract the entire folder and launch `PastraStack.exe`. Target: Windows
10/11 x64 (Intel/AMD); no system Python or administrator install is required.
The preview has no Authenticode signature. See [publisher signing](../SIGNING.md)
for the SignTool helper and credential prerequisites. Windows ARM and 32-bit are not built.

## Build locally

Install 64-bit Python 3.13 on Windows with Tcl/Tk enabled, then run from the repo:

```powershell
python packaging/windows/build_windows.py
.venv-app/Scripts/python packaging/macos/smoke_test.py dist/PastraStack
.venv-app/Scripts/python packaging/windows/smoke_gui.py dist/PastraStack
```

The build script installs pinned dependencies into `.venv-app` and generates
`dist/PastraStack`. The processing smoke test is shared with the macOS package.
It checks FITS preview, Mean, Drizzle, absent/incompatible automatic calibration,
and reopening saved results for new percentiles after removing the source FITS.
It runs outside the checkout, including spaces and non-ASCII path characters,
with Python removed from PATH and the worker console hidden. The GUI smoke test checks a visible native window
and normal shutdown. These automated checks do not replace interactive testing
on each supported Windows version.

`PastraStack.exe` uses the windowed bootloader. `PastraStackWorker.exe` uses a
console-capable bootloader for JSON pipes, launched with `CREATE_NO_WINDOW`.
They share one `_internal` directory. UTF-8 is explicit for the worker protocol.
This follows [PyInstaller's windowed-process limitations](https://pyinstaller.org/en/stable/common-issues-and-pitfalls.html#sys-stdin-sys-stdout-and-sys-stderr-in-noconsole-windowed-applications-windows-only).

## GitHub build

Run **Actions → Windows desktop → Run workflow**. It builds on `windows-latest`
with Python 3.13 x64, runs the full test suite and bundled smoke tests, and uploads
`PastraStack-Windows-x64.zip` as an artifact. A failed test prevents upload. Build
artifacts expire after 14 days; publish verified ZIPs as release assets for
lasting downloads. This workflow does not publish to PyPI or change visibility.
