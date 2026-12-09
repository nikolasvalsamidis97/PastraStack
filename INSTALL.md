# Installing PastraStack Desktop

## Windows

1. Open the [Windows desktop release](https://github.com/nikolasvalsamidis97/PastraStack/releases/latest).
2. Download `PastraStack-Windows-x64.zip` from **Assets**.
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

- Apple Silicon Mac (M-series processor), macOS 14 or newer, using the ARM64 download.
- Intel Mac, macOS 15 (Sequoia) or newer, using the separate Intel download.
- Approximately 130 MB for the app, plus space for your observations and outputs.
- Apple Silicon was tested on macOS 27.0.1; Intel was tested on macOS 15.
  Other eligible OS versions have not yet been tested. Linux app builds are not included.

No Python installation, VS Code, pip, or Git checkout is required.

## Download and install on macOS

1. Download the matching DMG: **[Apple Silicon](https://github.com/nikolasvalsamidis97/PastraStack/releases/latest/download/PastraStack-macOS-arm64.dmg)** or **[Intel](https://github.com/nikolasvalsamidis97/PastraStack/releases/latest/download/PastraStack-macOS-Intel.dmg)**.
2. Double-click the DMG to open it.
3. Drag **PastraStack.app** onto the **Applications** shortcut inside the disk image.
4. Eject the PastraStack disk image and open **PastraStack** from Applications.

Check **Apple menu → About This Mac**: “Chip: Apple M…” uses Apple Silicon;
“Processor: Intel…” uses Intel. The ARM64 download cannot run on an Intel Mac.

All three downloads come from the same tested source commit, shown in the app title.

**Only the DMG is needed.** Source-code archives and checksum files are for
developers or optional verification.

The repository and downloads are public; no GitHub account is required.

## macOS security checks

This preview has an ad-hoc signature, but no Apple Developer ID signature or
notarization. macOS may block it after downloading. It is intended for testing by
people who know and trust the project. Follow [Apple's guidance for downloaded
apps](https://support.apple.com/en-us/102445); where macOS permits an exception,
it is under **System Settings → Privacy & Security → Open Anyway** after an
initial opening attempt. Do not disable Gatekeeper or system-wide security settings.

Publisher signing and notarization are currently deferred.

## Updates and data

Quit the app before replacing it with a newer release. Your FITS observations,
saved result folders, and preferences are stored outside the app. Keep an entire
result folder to reopen it and request new percentage groups. Updating the source
repository does not update an installed app automatically.

The download links always point to the newest complete desktop build. Each
main-branch update builds and tests Apple Silicon, Intel Mac and Windows apps;
the release is published only when all three succeed. The app title includes
its version and source commit so two installations can be compared easily.

`SHA256SUMS.txt` accompanies the release for optional download-integrity checking.
Source code and [build instructions](packaging/macos/README.md) are available in
the same repository. The Python package on PyPI is a separate distribution; version
0.1.3 is also available as the Python package.
