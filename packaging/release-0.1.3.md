# PastraStack 0.1.3

**[Download for Mac (.dmg)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/v0.1.3/PastraStack-0.1.3-macOS-arm64.dmg)** · **[Download for Windows (.zip)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/v0.1.3/PastraStack-0.1.3-Windows-x64.zip)**

Mac: Apple Silicon, macOS 14+. Open the DMG and drag PastraStack into Applications.
Windows: Windows 10/11 x64. Extract All and open PastraStack.exe, keeping the
extracted folder together. Both downloads include Python and the scientific libraries.

This release adds an embedded file browser and a clearer desktop workbench:

- Choose a working folder, browse science data and open saved results in the left column.
- Collect automatic saves in a shared `PastraStack_results` folder inside the selected input folder. Each observation has its own result folder; repeated runs receive numbered copies. The shared folder name is editable in either save mode.
- Choose a custom destination through the embedded folder selector.
- Use hover help for processing controls instead of permanent explanatory paragraphs.
- Toggle **Observation mode** at the top right for a dark red interface and image display. Switching back restores the original widget styles, colors and dimensions; the theme choice is remembered.
- Inspect quality diagnostics and before/after alignment comparisons, including fitted stellar widths.
- Watch a folder for newly completed science cubes and process them with the current settings.
- Optionally try optical-PSF Fourier filtering and finer peak sampling for single-star measurements. This experimental option is off by default and falls back when optical metadata is unavailable.

The theme affects visualization only. Native operating-system dialogs keep their
system appearance. Existing saved results remain readable; older results may lack
the additional diagnostic products.

For Python users:

```sh
python -m pip install --upgrade "pastrastack[plot,drizzle]"
```

**Research preview:** absolute on-sky Strehl validation and the AstraLux comparison
remain deferred at the project owner's request. The Mac app is ad-hoc signed and
unnotarized; Windows executables are unsigned, as previously requested.

See [installation instructions](https://github.com/nikolasvalsamidis97/PastraStack/blob/v0.1.3/INSTALL.md).
Only the DMG or Windows ZIP is needed for desktop installation; `SHA256SUMS.txt`
provides optional download verification. Source archives are for developers.
