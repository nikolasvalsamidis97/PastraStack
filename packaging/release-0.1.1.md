# PastraStack 0.1.1

**[Download for Mac (.dmg)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/v0.1.1/PastraStack-0.1.1-macOS-arm64.dmg)** · **[Download for Windows (.zip)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/v0.1.1/PastraStack-0.1.1-Windows-x64.zip)**

Mac: Apple Silicon, macOS 14+. Open the DMG, drag PastraStack into Applications,
and eject the disk image. Windows: Windows 10/11 x64. Extract All and launch
PastraStack.exe, keeping the extracted folder together. Python is bundled.
The code and downloads are public; no GitHub account is required.

For Python users: `python -m pip install --upgrade "pastrastack[plot,drizzle]"`.

This release includes automatic bias/dark/flat master discovery and calibration,
optional calibration when no compatible files exist, bad-pixel handling and sigma
clipping, instrument-based PSF/Strehl estimation with an explicit sharpness
fallback, Mean/Drizzle stacking, arbitrary saved percentile groups, and the
interactive desktop interface. Windows file-lock handling and cache cleanup are
fixed. `StackResult` now supports `close()` and context-manager use.

[Validation evidence](https://github.com/nikolasvalsamidis97/PastraStack/blob/v0.1.1/validation/README.md)
includes independent aberrated-pupil FFT checks and a real bias-calibrated Alopeke
integration run. These establish numerical/integration behavior, not calibrated
on-sky Strehl or equivalence to an external AstraLux reduction.

**Research preview:** the Mac app remains ad-hoc signed and unnotarized; Windows
executables remain unsigned. Publisher signing requires credentials that are not
yet configured. See [installation instructions](https://github.com/nikolasvalsamidis97/PastraStack/blob/v0.1.1/INSTALL.md)
and the [remaining checklist](https://github.com/nikolasvalsamidis97/PastraStack/blob/main/RELEASE_STATUS.md).
`SHA256SUMS.txt` is optional download verification; source archives are for developers.
