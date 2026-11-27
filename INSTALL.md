# Installing PastraStack Desktop

## Requirements

- Apple Silicon Mac (M-series processor), macOS 14 or newer.
- Approximately 130 MB for the app, plus space for your observations and outputs.
- This preview was tested on macOS 27.0.1; the bundled libraries require at least
  macOS 14. Other supported OS versions have not yet been tested.
- Intel Macs, Windows and Linux need separate app builds, which are not included.

No Python installation, VS Code, pip, or Git checkout is required.

## Download and install

1. Open the [desktop release](https://github.com/nikolasvalsamidis97/PastraStack/releases/tag/desktop-0.1.1-preview.2).
2. Under **Assets**, download `PastraStack-0.1.1-preview.2-macOS-arm64.zip`.
   The **Source code** archives are for developers and do not contain a ready-to-run app.
3. Double-click the ZIP in Finder to extract `PastraStack.app`.
4. Drag the app into your **Applications** folder (or `~/Applications`).
5. Double-click **PastraStack**. Choose a FITS cube or observation folder to begin.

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
