### Changes in this desktop update

- **Multi-reference photometry** fits each reference separately and reports the median brightness ratio, range and spread. Review individual fits, exclude references and export a separate CSV. All converged fits start included, even those rated Unreliable.
- **Choose PSF** opens a file list. Switch to **Comparison** for side-by-side reference images and residuals. The comparison flags brightness ratios that differ by more than 5% of the median.
- **Faint detail** in Plot settings helps reveal faint companions in Stack, Astrometry and PSF fitting. These display controls leave the measurement pixels unchanged.
- Inspect fit radii, rotate the 3D PSF model, switch between filtered and unfiltered models and review individual automatic trials in **Fit details**.
- Fixed-setting fits get one retry when they reach the evaluation limit. Large marker shifts and reference disagreement are flagged for review in exports.

These applications are research previews. Agreement between references can still hide shared bias. Inspect the fit quality and residuals before using a measurement.
