PastraStack Desktop 0.1.1 — preview 2

Download **PastraStack-0.1.1-preview.2-macOS-arm64.zip** under Assets, unzip it,
and drag **PastraStack.app** into Applications. No Python, pip or VS Code needed.
The automatically generated source-code archives are not the desktop installer.

Fix: stacking now continues without calibration when the selected calibration
folder contains no labelled bias/dark/flat files. Automatic discovery also skips
unrelated calibration files that do not match the selected observation's detector
setup. The log and preview make this explicit. Mean and Drizzle outputs match
runs made without calibration. Explicit overrides still reject incompatible data;
invalid data and ambiguous matches continue to raise errors.

Requires an **Apple Silicon Mac (M-series), macOS 14 or later**. Tested on macOS
27.0.1. Intel, Windows and Linux app builds are not included.

Included features:
- FITS cube/folder preview, manual reference-star selection, and alignment.
- Mean and Drizzle stacking, quality ranking, and selectable percentile groups.
- Automatic calibration discovery, persistent bad-pixel masking and optional rejection.
- Reopen saved results, pan/zoom, display sliders, progress and cancellation.
- Python, Tk and the scientific dependencies bundled inside the app.

**Development preview:** the app has an ad-hoc signature and is not Apple-notarized;
macOS may block it after downloading. Read the attached **INSTALL.md** and
[Apple's downloaded-app guidance](https://support.apple.com/en-us/102445).

Validation: 231 automated tests; packaged-app FITS preview, mean/Drizzle processing
with an empty calibration folder,
skipping unrelated incompatible bias data, and reopening results with a new
percentage selection after removing the input FITS.
`SHA256SUMS.txt` provides the archive checksum. Source and reproducible macOS build
instructions are included at this tag. No new PyPI package is published by this release.

The repository is currently private, so only accounts with repository access can
download the assets.
