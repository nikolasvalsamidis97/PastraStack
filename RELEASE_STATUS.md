# Release checklist

| Item | Status | Evidence / remaining prerequisite |
|---|---|---|
| Public repository and downloads | Complete | Repository visibility changed to public on 2026-11-30; source history checked for credential patterns and observation files. |
| PyPI 0.1.3 | Complete | Published by Trusted Publishing after 285 installed-wheel tests passed on Linux; the public wheel's digest and all 32 Python source modules were verified. |
| Matching 0.1.3 desktop downloads | Complete | [Public release](https://github.com/nikolasvalsamidis97/PastraStack/releases/tag/v0.1.3): Mac DMG and Windows ZIP; core and multi-star Mean/Drizzle bundle checks passed, as did 285 tests on each platform, the Windows window check, and the workbench checks including repeated theme switching. Asset digests, public links and checksum download verified. |
| Intel macOS desktop preview | Complete | [Intel DMG](https://github.com/nikolasvalsamidis97/PastraStack/releases/tag/desktop-0.1.3-intel.1), macOS 15+. Native Intel build: 288 tests, bundled mean/drizzle processing, GUI and DMG checks passed. Includes the observation checklist at the top of settings. [Evidence](validation/desktop-intel-preview-verification.json). |
| Signed radius-8 centroid and speed optimizations | Complete | Production implemented and released; all three simulated catalogues/sequences preserve the verified prototype/optimization results. See [performance evidence](validation/speed-implementation-0.1.2.json). |
| Numerical and real-data integration checks | Complete | [Validation evidence](validation/README.md), including independent aberrated-pupil FFTs and bias-calibrated Alopeke exposures. |
| Comparison with AstraLux | Deferred at user request | Comparison and pipeline installation were set aside on 2026-11-30. No external-reduction equivalence is claimed; revisit if pipeline access becomes available. |
| Calibrated on-sky Strehl validation | Deferred at user request | Set aside on 2026-12-01. No calibrated on-sky validation is claimed. |
| Apple Developer ID signing and notarization | Skipped at user request | Optional helpers remain available; the distributed app is ad-hoc signed and unnotarized. |
| Windows trusted publisher signing | Skipped at user request | Optional SignTool helper remains available; the distributed executables are unsigned. |

[Release verification](validation/release-0.1.3-verification.json) records the source commit, CI runs and artifact digests.

The research preview can be distributed while those prerequisites are outstanding.
Do not describe the preview as notarized, Windows publisher-signed, or externally
validated. See [signing setup](packaging/SIGNING.md).

AstraLux availability checked 2026-11-30: [Calar Alto offline pipeline instructions](https://www.caha.es/CAHA/Instruments/ASTRALUX/offline.pdf)
say offline execution details are not public and refer users to staff. Official
MPIA/Calar Alto pages and GitHub searches did not identify an installable package.
`astrasens` is analysis of already reduced images, not the raw-cube pipeline.
No unrelated software was installed as a substitute, and nobody was contacted.
