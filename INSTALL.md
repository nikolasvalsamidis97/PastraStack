# Installing PastraStack Desktop

## Windows

1. Open the [Windows desktop release](https://github.com/nikolasvalsamidis97/PastraStack/releases/tag/desktop-windows-0.1.1-preview.1).
2. Download `PastraStack-0.1.1-preview.1-Windows-x64.zip` from **Assets**.
3. Right-click the ZIP and select **Extract All**.
4. Open the extracted `PastraStack` folder and double-click **PastraStack.exe**.

Keep `_internal`, `PastraStackWorker.exe`, and the other bundled files beside the
app. Do not run it from inside the ZIP or move only the EXE. You can create a
desktop shortcut to `PastraStack.exe`. No administrator install or Python is needed.

This preview targets Windows 10/11 on Intel/AMD 64-bit computers. Automated builds
and tests run on GitHub’s Windows runner; Windows ARM and 32-bit builds are not
included. The app is unsigned, so Windows may show an unknown-publisher warning.
Only use a download from this repository that you trust; managed computers may
require administrator approval.

## macOS requirements

- Apple Silicon Mac (M-series processor), macOS 14 or newer.
- Approximately 130 MB for the app, plus space for your observations and outputs.
- This preview was tested on macOS 27.0.1; the bundled libraries require at least
  macOS 14. Other supported OS versions have not yet been tested.
- Intel Macs and Linux need separate app builds, which are not included.

No Python installation, VS Code, pip, or Git checkout is required.

## Download and install on macOS

1. **[Download PastraStack for Mac (.dmg)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/desktop-0.1.1-preview.2/PastraStack-0.1.1-preview.2-macOS-arm64.dmg)**.
2. Double-click the DMG to open it.
3. Drag **PastraStack.app** onto the **Applications** shortcut inside the disk image.
4. Eject the PastraStack disk image and open **PastraStack** from Applications.

**Only the DMG is needed.** The older app ZIP is an alternative download;
source-code archives and checksum files are for developers or optional verification.

While this repository is private, you must sign in to GitHub with an account that
has access. Ask the repository owner for access if the release link returns 404.

## macOS security checks

This preview has an ad-hoc signature, but no Apple Developer ID signature or
notarization. macOS may block it after downloading. It is intended for testing by
people who know and trust the project. Follow [Apple's guidance for downloaded
apps](https://support.apple.com/en-us/102445); where macOS permits an exception,
it is under **System Settings → Privacy & Security → Open Anyway** after an
initial opening attempt. Do not disable Gatekeeper or system-wide security settings.

A signed and notarized release is planned for easier public installation.

## Updates and data

Quit the app before replacing it with a newer release. Your FITS observations,
saved result folders, and preferences are stored outside the app. Keep an entire
result folder to reopen it and request new percentage groups. Updating the source
repository does not update an installed app automatically.

`SHA256SUMS.txt` accompanies the release for optional download-integrity checking.
Source code and [build instructions](packaging/macos/README.md) are available in
the same repository. The Python package on PyPI is a separate distribution; this
desktop preview does not publish a new PyPI package.
