# PastraStack 0.1.2

**[Download for Mac (.dmg)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/v0.1.2/PastraStack-0.1.2-macOS-arm64.dmg)** · **[Download for Windows (.zip)](https://github.com/nikolasvalsamidis97/PastraStack/releases/download/v0.1.2/PastraStack-0.1.2-Windows-x64.zip)**

Mac: Apple Silicon, macOS 14+. Open the DMG and drag PastraStack into Applications.
Windows: Windows 10/11 x64. Extract All and open PastraStack.exe, keeping the
extracted folder together. Python is bundled in both desktop downloads.

For Python users:

```sh
python -m pip install --upgrade "pastrastack[plot,drizzle]"
```

This release makes multi-star alignment faster by reusing repeated rigid-fit
calculations and background statistics already measured for each exposure.
The optimizations preserve the checked scientific results exactly. Performance
measurements and equivalence checks are linked in the
[validation evidence](https://github.com/nikolasvalsamidis97/PastraStack/blob/v0.1.2/validation/README.md).

Stellar centroids now use a fixed signed radius-8 window (17×17 pixels), following
the three-scene comparison. This improves the positions used in multi-star
rotation/translation alignment. The separate single-star core/template matcher
remains available. Adaptive windows and multiframe references are not enabled.

The stacking API and saved-result format are unchanged. Existing results still
open; restack the raw observations to apply the new alignment to old data.
Desktop downloads are rebuilt from this release's source. Updating the Git
checkout alone does not update an installed desktop app.

**Research preview:** absolute on-sky Strehl validation and the AstraLux comparison
are deferred at the project owner's request. Existing numerical tests do not
establish independent on-sky equivalence. The Mac app is ad-hoc signed and
unnotarized; Windows executables are unsigned, as previously requested.

See [installation instructions](https://github.com/nikolasvalsamidis97/PastraStack/blob/v0.1.2/INSTALL.md).
Only the DMG or Windows ZIP is needed for desktop installation; `SHA256SUMS.txt`
is optional download verification and source archives are for developers.
