# [Download PastraStack for Mac (.dmg)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/desktop-0.1.1-preview.2/PastraStack-0.1.1-preview.2-macOS-arm64.dmg)

**Apple Silicon Mac (M-series) · macOS 14 or later**

1. Download and open the DMG.
2. Drag **PastraStack.app** onto **Applications**.
3. Eject the disk image, then open PastraStack from Applications.

**That is the only file you need.** Python and the scientific libraries are included.
The older ZIP is an alternative; the source-code archives are for developers.

This is a development preview with an ad-hoc signature, not Apple notarization.
macOS may block the download; see the [installation notes](https://github.com/nikolasvalsamidis97/PastraStack/blob/main/INSTALL.md#macos-security-checks).
Downloads currently require access to this private repository.

<details>
<summary>Release notes and verification</summary>

PastraStack Desktop 0.1.1 preview 2. The DMG contains the same application as the
original preview 2 ZIP; only the installation packaging changed.

Fix: stacking now continues without calibration when the selected calibration
folder contains no labelled bias/dark/flat files. Automatic discovery also skips
unrelated calibration files that do not match the selected observation's detector
setup. The log and preview make this explicit. Mean and Drizzle outputs match
runs made without calibration. Explicit overrides still reject incompatible data;
invalid data and ambiguous matches continue to raise errors.

Includes FITS preview and manual anchor selection, Mean and Drizzle stacking,
quality ranking, arbitrary percentile groups, automatic calibration discovery,
visualization controls, progress and cancellation, and reopening saved results.

Original app validation: 231 automated tests and packaged-app processing checks.
The DMG is additionally verified for integrity, preserved app signature, bundled
processing and saved-result reopening. `SHA256SUMS.txt` provides optional checksums.

The application source is at this release tag. Current [DMG build instructions](https://github.com/nikolasvalsamidis97/PastraStack/blob/main/packaging/macos/README.md)
are on main. This packaging update does not publish a new PyPI version.

</details>
