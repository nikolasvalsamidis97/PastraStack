PastraStack desktop preview for Windows 10/11 x64 (Intel/AMD).

Download **PastraStack-0.1.1-preview.1-Windows-x64.zip**, right-click **Extract All**,
and double-click **PastraStack.exe** inside the extracted folder. Keep all files
and `_internal` together. Python, pip and VS Code are not required.

Includes Mean and Drizzle stacking, automatic optional calibration, interactive
exposure preview and anchor selection, progress, visualization controls, and
reopening saved runs for additional percentile groups. The background worker
runs without a console window. Windows file-lock handling is fixed for temporary
validation data and concurrent saves of the same group.

The automated Windows build runs the full test suite, bundled FITS preview,
Mean/Drizzle processing with missing or incompatible automatic calibration,
reopening results without the input FITS, and native window startup/shutdown.
Interactive behavior on every Windows version has not been manually tested.

This is an unsigned development preview; Windows may show an unknown-publisher
warning. While this repository is private, downloads require repository access.
See **INSTALL.md** for installation details and **SHA256SUMS.txt** for checksums.

The [Apple Silicon macOS preview](https://github.com/nikolasvalsamidis97/PastraStack/releases/tag/desktop-0.1.1-preview.2)
is a separate download. This release does not publish a new PyPI version.
