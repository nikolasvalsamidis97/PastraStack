# macOS application build

The application bundles Python, Tk, NumPy, SciPy, Astropy, Matplotlib and Drizzle.
It runs independently of VS Code, an installed Python interpreter, and this
repository. The Python package remains usable separately.

Build on Apple Silicon or Intel macOS with a matching native Python 3.13:

```sh
python3 packaging/macos/build_macos.py
```

The build uses the running Python architecture (`arm64` or `x86_64`). Build each
architecture in its own checkout/environment; changing the bundle label cannot
convert ARM libraries into Intel libraries. The script creates `.venv-app`, installs the pinned build dependencies and writes
`dist/PastraStack.app`. Launch the `.app` from Finder, or copy the entire bundle
to `~/Applications`. Do not copy just the executable from inside the bundle.
Rebuild after Python source changes; an installed app does not load the checkout.

For local development updates, close the installed app and run:

```sh
python3 packaging/macos/install_local.py
```

This verifies the build, archives the previous version, updates
`~/Applications/PastraStack.app` while preserving its outer folder identity, and
registers it as the launch target. Legacy development backups are moved into
`.noindex` folders so Spotlight does not offer older builds under the same name.
Avoid moving the installed `.app` into a backup directory: macOS launchers can
follow the moved bundle and keep opening that old version.

Create the single-file drag-to-Applications download from that bundle:

```sh
python3 packaging/macos/create_dmg.py dist/PastraStack.app dist/PastraStack-macOS-arm64.dmg
```

The destination must not already exist. This preserves the app bundle and its
signature, adds an Applications shortcut, and verifies the compressed disk image.
Wrapping an existing release app does not change the app's version or code.
The DMG does not add Developer ID signing or Apple notarization.

Verify the actual bundled executable (the test driver needs NumPy and Astropy):

```sh
python3 packaging/macos/smoke_test.py dist/PastraStack.app
```

This runs FITS preview, mean/Drizzle alignment and stacking, then reopens results
and makes a new percentage selection after deleting the synthetic source. The
app subprocesses run from a temporary folder with Python paths removed.

The frozen entry point uses `--pastrastack-worker` for processing subprocesses.
The same executable handles GUI and worker roles, so no external Python command
is needed. Normal Python usage continues to launch `pastrastack.gui_worker` with
the current Python interpreter. Only TkAgg/Agg plotting backends are bundled.

The Apple Silicon build targets macOS 14+. The separate Intel build targets
macOS 15+ and is built and tested on the `macos-15-intel` GitHub runner using
`.github/workflows/macos-intel.yml`. Both have local ad-hoc signatures and are
not notarized. Intel download filenames use `macOS-Intel` to distinguish them
from Apple Silicon `macOS-arm64` downloads. The Intel workflow runs the test
suite, bundled processing checks, interactive workbench checks and DMG integrity
verification before uploading its artifact.
Public distribution should use a Developer ID signature and Apple notarization.
No signing credentials are included in the repository. See [publisher signing](../SIGNING.md)
for the Developer ID build option and notarization helper.

Dependency metadata and the project license are included inside the bundle.
Folder history is stored separately in the user's Application Support directory;
observations and output stacks remain in the locations chosen in the interface.

Packaging references: [PyInstaller runtime information](https://pyinstaller.org/en/stable/runtime-information.html)
and [Matplotlib backend collection](https://pyinstaller.org/en/stable/hooks-config.html).
