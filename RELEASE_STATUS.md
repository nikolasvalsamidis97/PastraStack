# Release checklist

| Item | Status | Evidence / remaining prerequisite |
|---|---|---|
| Public repository and downloads | Complete | Repository visibility changed to public on 2026-11-30; source history checked for credential patterns and observation files. |
| PyPI 0.1.1 and matching desktop builds | In progress | Release workflow tests the installed wheel before Trusted Publishing; Windows and Mac artifacts are tested separately. |
| Numerical and real-data integration checks | Complete | [Validation evidence](validation/README.md), including independent aberrated-pupil FFTs and bias-calibrated Alopeke exposures. |
| Comparison with an external observatory reduction | Waiting for reference data | No matching raw/calibration/external-reduction set is available locally or was identified in the source search. |
| Calibrated on-sky Strehl validation | Waiting for reference data | Need an instrument profile and independently measured Strehl with uncertainties. |
| Apple Developer ID signing and notarization | Waiting for credentials | No valid signing identity is installed. Build/sign/notarize commands are prepared; no paid enrollment or identity verification has been performed. |
| Windows trusted publisher signing | Waiting for credentials | No signing credentials are configured. SignTool helper is prepared; a certificate/private-key provider or signing-service account is required. |

The research preview can be distributed while those prerequisites are outstanding.
Do not describe the preview as notarized, Windows publisher-signed, or externally
validated. See [signing setup](packaging/SIGNING.md).
