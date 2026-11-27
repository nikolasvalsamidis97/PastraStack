# macOS application build

The application bundles Python, Tk, NumPy, SciPy, Astropy, Matplotlib and Drizzle.
It runs independently of VS Code, an installed Python interpreter, and this
repository. The Python package remains usable separately.

Build on Apple Silicon with Python 3.13:

```sh
python3 packaging/macos/build_macos.py
```

The script creates `.venv-app`, installs the pinned build dependencies and writes
`dist/PastraStack.app`. Launch the `.app` from Finder, or copy the entire bundle
to `~/Applications`. Do not copy just the executable from inside the bundle.
Rebuild after Python source changes; an installed app does not load the checkout.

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

This build targets arm64 on macOS 14+, has a local ad-hoc signature, and is not notarized.
It is tested on the development Mac; Intel Macs need a separate compatible build.
Public distribution should use a Developer ID signature and Apple notarization.
No signing credentials are included in the repository.

Dependency metadata and the project license are included inside the bundle.
Folder history is stored separately in the user's Application Support directory;
observations and output stacks remain in the locations chosen in the interface.

Packaging references: [PyInstaller runtime information](https://pyinstaller.org/en/stable/runtime-information.html)
and [Matplotlib backend collection](https://pyinstaller.org/en/stable/hooks-config.html).
