Changes in this desktop update:

- Open SER recordings directly, inspect observed 2D/3D PSFs, and optionally choose automatic stack depths with quality diagnostics.
- Fit close binaries with automatic reference sampling, shared PSF width and trial-quality checks; retain completed fits in the batch queue and export pixel measurements without sky calibration.
- Change the reference star without reselecting A/B, and drag existing component or reference markers to refine their positions.
- Mirror plot views with a visible active state. Limit zooming out to five image widths/heights while retaining close-up zoom, improve display responsiveness, and start cluster selection in the current observations folder.
- Match two Gaia stars provisionally when pixel scale is known but orientation is missing. Separation and relative brightness must agree; ambiguous pairings are rejected. Both mirror hypotheses remain unresolved, so these fits do not provide north or position angles.
- Improve crowded-field Gaia searches and cluster sampling checks, and preserve provisional calibration warnings in exports.
- Read NACO filter-wheel metadata when standard filter cards are absent and reject incompatible PSF reference filters. If only one automatic PSF trial converges, report stability as unknown instead of zero variation.

These are research-preview applications. PSF mismatch, filtering and alignment choices can materially affect measurements; inspect quality flags and residuals. The automated test suite and desktop/bundled-processing checks must pass on all three platforms before this release becomes the latest download.
