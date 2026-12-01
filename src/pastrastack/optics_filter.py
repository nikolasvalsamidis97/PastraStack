"""Experimental PSF-based Fourier filtering for measurements only.

The normalized, centred PSF supplies the transfer function (via FFT convolution).
Fourier interpolation refines the filtered peak; science pixels are never
filtered or upsampled here. This is not a reproduction of the AstraLux code.
"""

import numpy as np
from scipy.signal import fftconvolve, resample


def psf_kernel(psf, aperture_radius):
    psf = np.asarray(psf, float)
    if psf.ndim != 2 or not np.isfinite(psf).all() or np.any(psf < 0) or psf.max() <= 0:
        raise ValueError('Optics filtering requires a finite, nonnegative theoretical PSF.')
    y, x = np.unravel_index(psf.argmax(), psf.shape)
    radius = min(int(np.ceil(aperture_radius)), y, x, psf.shape[0]-1-y, psf.shape[1]-1-x)
    if radius < 2:
        raise ValueError('The theoretical PSF needs a centred, fully sampled core.')
    kernel = psf[y-radius:y+radius+1, x-radius:x+radius+1].copy()
    kernel /= kernel.sum()
    return kernel


def refine_peak(response, ix, iy, factor=4):
    """Fourier-interpolate a zero-padded response; preserve DC and pixel phase."""
    if factor not in (2, 4):
        raise ValueError('Experimental Fourier peak sampling must be 2 or 4.')
    pad = 8
    padded = np.pad(response, pad)
    fine = resample(resample(padded, padded.shape[0]*factor, axis=0), padded.shape[1]*factor, axis=1).real
    cx, cy = (ix+pad)*factor, (iy+pad)*factor
    patch = fine[cy-factor:cy+factor+1, cx-factor:cx+factor+1]
    py, px = np.unravel_index(np.argmax(patch), patch.shape)
    refined = np.array([px-factor, py-factor], dtype=float)
    peak = float(patch[py, px])
    for axis, coord in enumerate((px, py)):
        line = patch[py, :] if axis == 0 else patch[:, px]
        if 0 < coord < len(line)-1:
            left, centre, right = line[coord-1:coord+2]
            curvature = left-2*centre+right
            if curvature < 0:
                refined[axis] += np.clip(.5*(left-right)/curvature, -.5, .5)
    return refined/factor, peak


def filtered_ideal_fraction(psf, kernel, aperture_radius, factor=4):
    psf = np.asarray(psf, float)
    response = fftconvolve(psf, kernel, mode='same')
    iy, ix = np.unravel_index(response.argmax(), response.shape)
    _, peak = refine_peak(response, ix, iy, factor)
    py, px = np.unravel_index(psf.argmax(), psf.shape)
    yy, xx = np.indices(psf.shape)
    flux = psf[(xx-px)**2+(yy-py)**2 <= aperture_radius**2].sum()
    return float(peak/flux)
