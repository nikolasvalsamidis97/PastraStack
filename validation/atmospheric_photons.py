"""Independent, finite-screen atmospheric PSFs for the reconstruction stress test.

Uses a von Karman-shaped phase spectrum, normalized to a prescribed residual
phase RMS rather than a physical r0/wavelength. See AOtools' finite-screen
documentation: https://aotools.readthedocs.io/en/latest/turbulence.html
No PastraStack routines are used here. One instantaneous PSF applies to the
whole field; independent frames do not simulate wind-driven temporal evolution.
"""
from __future__ import annotations

import numpy as np

PROFILES = {
    'moderate': dict(phase_range=(.8, 1.4), trail_range=(.6, 1.8),
                     wander=3., rotation=2., read_noise=2.5,
                     reference_phase=1.1, reference_trail=1.2,
                     good_fraction=0.),
    'severe': dict(phase_range=(1.5, 4.5), trail_range=(1., 5.),
                   wander=5., rotation=3., read_noise=4.,
                   reference_phase=0., reference_trail=0.,
                   good_fraction=.12),
}

PSF_SIZE = 128
PSF_SCALE = .4  # native detector pixels per PSF sample


def atmospheric_psf(rng, phase_rms):
    """Return a unit-flux PSF from a circular, aberrated complex pupil."""
    y, x = np.indices((PSF_SIZE, PSF_SIZE), dtype=float)
    x, y = (x-PSF_SIZE/2)/24, (y-PSF_SIZE/2)/24
    pupil = x*x+y*y <= 1
    f = np.fft.fftfreq(PSF_SIZE)
    f2 = f[:, None]**2+f[None, :]**2
    # PSD proportional to (f² + outer-frequency²)^(-11/6), with a
    # high-frequency cutoff. Absolute amplitude is set by the requested RMS.
    amplitude = (f2+(1/64)**2)**(-11/12)*np.exp(-f2/(2*.3**2))
    amplitude[0, 0] = 0
    phase = np.fft.ifft2(np.fft.fft2(rng.normal(size=pupil.shape))*amplitude).real
    # Remove piston and tilt; known image wander is injected separately.
    basis = np.column_stack([np.ones(pupil.sum()), x[pupil], y[pupil]])
    fit = np.linalg.lstsq(basis, phase[pupil], rcond=None)[0]
    phase -= fit[0]+fit[1]*x+fit[2]*y
    phase *= phase_rms/np.std(phase[pupil])
    field = pupil*np.exp(1j*phase)
    psf = np.abs(np.fft.fftshift(np.fft.fft2(field)))**2
    return psf/psf.sum()


def sample_displacements(rng, psf, count, trail_length=0., trail_angle=0.):
    """Scatter photons through the PSF and a centered linear exposure trail.

    The finite PSF is centered by its exact expectation, not a noisy photon
    centroid. Its support and any off-detector photons are explicitly recorded.
    """
    ids = rng.choice(psf.size, size=count, p=psf.ravel())
    yy, xx = np.indices(psf.shape)
    centre = np.array([(xx*psf).sum(), (yy*psf).sum()])
    xy = np.column_stack([ids % psf.shape[1], ids // psf.shape[1]])
    offsets = (xy+rng.uniform(-.5, .5, (count, 2))-centre)*PSF_SCALE
    trail = rng.uniform(-trail_length/2, trail_length/2, count)
    offsets += trail[:, None]*np.array([np.cos(trail_angle), np.sin(trail_angle)])
    return offsets


def atmosphere_parameters(frames, seed, profile='moderate'):
    settings = PROFILES[profile]
    rng = np.random.default_rng(np.random.SeedSequence([seed, 8761]))
    phase = rng.uniform(*settings['phase_range'], frames)
    trail = rng.uniform(*settings['trail_range'], frames)
    if settings['good_fraction']:
        # Preserve the original severe experiment exactly, including its small
        # separate population of much better exposures.
        good = rng.random(frames) < settings['good_fraction']
        phase[good] = rng.uniform(.25, .8, good.sum())
        trail[good] = rng.uniform(0., .5, good.sum())
    # Moderate has one narrow population, including an ordinary reference;
    # there is no exceptional pristine reference or privileged lucky subset.
    shifts = rng.uniform(-settings['wander'], settings['wander'], (frames, 2))
    angles = rng.uniform(-settings['rotation'], settings['rotation'], frames)
    orientation = rng.uniform(0., 2*np.pi, frames)
    phase[0], trail[0] = settings['reference_phase'], settings['reference_trail']
    shifts[0], angles[0] = 0., 0.
    return dict(phase_rms=phase, trail_length=trail, trail_angle=orientation,
                shifts=shifts, angles=angles)
