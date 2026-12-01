"""Detector-integrated ideal PSFs for explicit circular/annular pupil models.

Fraunhofer annular-aperture intensity is evaluated with Bessel functions and
integrated over each detector pixel. There are no assumed instrument constants.
The estimator remains sensitive to observed pixel phase, noise and finite aperture.
"""

from collections.abc import Mapping
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.special import j1

from .observation import _digest, _observation_roots


_RAD_PER_ARCSEC = np.pi / (180*3600)
_MODEL_KEYS = {'diameter_m', 'obscuration', 'pixel_scale_arcsec', 'wavelength_nm',
               'wavelengths_nm', 'photon_weights'}


def _annular_psf(parameters, aperture_radius):
    """Return counts/pixel for unit total incident detected flux, plus sampling."""
    diameter = float(parameters['diameter_m'])
    obstruction = float(parameters['obscuration'])
    scale = np.asarray(parameters['pixel_scale_arcsec'], dtype=float)
    if scale.ndim == 0:
        scale = np.repeat(scale, 2)
    if (scale.shape != (2,) or not np.all(np.isfinite(scale) & (scale > 0))
            or not np.isfinite(diameter) or diameter <= 0
            or not np.isfinite(obstruction) or not 0 <= obstruction < 1):
        raise ValueError('Invalid diameter, obstruction or pixel scale')
    if 'wavelength_nm' in parameters and 'wavelengths_nm' in parameters:
        raise ValueError('Specify wavelength_nm or wavelengths_nm, not both')
    if 'wavelength_nm' in parameters:
        waves = np.array([float(parameters['wavelength_nm'])])
        if 'photon_weights' in parameters:
            raise ValueError('photon_weights requires wavelengths_nm')
        weights = np.ones(1)
    else:
        waves = np.asarray(parameters['wavelengths_nm'], dtype=float)
        weights = np.asarray(parameters.get('photon_weights'), dtype=float)
    if (waves.ndim != 1 or not 1 <= waves.size <= 256 or weights.shape != waves.shape
            or not np.all(np.isfinite(waves) & (waves > 0))
            or not np.all(np.isfinite(weights) & (weights >= 0)) or weights.max() <= 0):
        raise ValueError('Provide 1–256 positive wavelengths and matching nonnegative photon_weights')
    weights = weights/weights.max()
    weights /= weights.sum()
    waves_m = waves*1e-9
    angular = scale*_RAD_PER_ARCSEC
    # At least eight integration points per pixel and per lambda/D, using the
    # shortest contributing wavelength. Bound allocations for malformed scales.
    resolution = angular.max()*diameter/waves_m[weights > 0].min()
    if not np.isfinite(resolution) or resolution > 32:
        raise ValueError('PSF is too undersampled for automatic pixel integration')
    oversample = max(8, int(np.ceil(8*resolution)))
    size = 2*int(np.ceil(aperture_radius))+5
    if (size*oversample)**2 > 4_000_000:
        raise ValueError('Automatic PSF sampling exceeds memory limit; supply ideal_psf')
    coord = (np.arange(size*oversample)+.5)/oversample-size/2
    radius = np.hypot(coord[:, None]*angular[1], coord[None, :]*angular[0])
    image = np.zeros((size, size))
    for wavelength, weight in zip(waves_m, weights):
        if weight == 0:
            continue
        x = np.pi*diameter*radius/wavelength
        amplitude = np.ones_like(x)
        np.divide(2*(j1(x)-obstruction*j1(obstruction*x)),
                  (1-obstruction**2)*x, out=amplitude, where=x != 0)
        # Unit-total-flux normalization on the angular plane. Each wavelength
        # carries its specified photon fraction, not an equal peak intensity.
        intensity = amplitude**2 * np.pi*diameter**2*(1-obstruction**2)/(4*wavelength**2)
        pixels = intensity.reshape(size, oversample, size, oversample).mean(axis=(1, 3))
        image += weight*pixels*np.prod(angular)
    if not np.isfinite(image).all() or image.max() <= 0:
        raise ValueError('Theoretical PSF could not be evaluated reliably')
    info = {'diameter_m': diameter, 'obscuration': obstruction,
            'pixel_scale_arcsec': scale.tolist(), 'wavelengths_nm': waves.tolist(),
            'photon_weights': weights.tolist(), 'pixel_integration_samples': oversample,
            'aperture_radius_pixels': float(aperture_radius),
            'spectral_model': 'monochromatic' if len(waves) == 1 else 'photon_weighted'}
    return image, info


def _automatic_psf(source, header, instrument, aperture_radius, header_info):
    info = {'status': 'fallback', 'model': None, 'profile': None}
    try:
        if header_info['issues']:
            raise ValueError('; '.join(header_info['issues']))
        profile = instrument
        if profile is None:
            paths = sorted({root/'instrument.json' for root in _observation_roots(source)
                            if (root/'instrument.json').is_file()})
            if len(paths) > 1:
                raise ValueError('Multiple instrument.json profiles found; specify instrument explicitly')
            profile = paths[0] if paths else {}
        if isinstance(profile, (str, Path)):
            path = Path(profile).expanduser().resolve()
            profile = json.loads(path.read_text())
            info['profile'] = {'path': str(path), 'sha256': _digest(path)}
        elif isinstance(profile, Mapping):
            info['profile'] = {'source': 'argument'} if instrument is not None else None
        if not isinstance(profile, Mapping):
            raise ValueError('instrument must be a mapping or a JSON profile path')
        unknown = set(profile)-_MODEL_KEYS-{'name', 'filters'}
        if unknown:
            raise ValueError(f'Unknown instrument fields: {sorted(unknown)}')
        info['name'] = profile.get('name')
        parameters = {}
        for key, field in [('DIAM_M', 'diameter_m'), ('OBSCFRAC', 'obscuration'),
                           ('PIXSCALE', 'pixel_scale_arcsec'), ('WAVE_NM', 'wavelength_nm')]:
            if key in header:
                parameters[field] = header[key]
        if ('pixel_scale_arcsec' not in parameters and 'CTYPE1' in header
                and profile.get('pixel_scale_arcsec') is None):
            from .single_image import header_pixel_scale
            value = header_pixel_scale(header)
            if value is not None:
                parameters['pixel_scale_arcsec'] = value
        # Explicit profile values override header values, with no automatic
        # binning multiplication: scale always describes an actual input pixel.
        spectral_keys = {'wavelength_nm', 'wavelengths_nm', 'photon_weights'}
        def overlay(values):
            if any(values.get(key) is not None for key in spectral_keys):
                for key in spectral_keys:
                    parameters.pop(key, None)
            parameters.update({key: value for key, value in values.items()
                               if key in _MODEL_KEYS and value is not None})
        overlay(profile)
        if 'filters' in profile:
            if isinstance(source, (str, Path)):
                from .auto_calibration import _effective_header
                header = _effective_header(header, Path(source))
            filters = profile['filters']
            if not isinstance(filters, Mapping):
                raise ValueError('instrument.filters must map filter names to wavelength definitions')
            filter_name = header.get('FILTER', header.get('FILTER1'))
            if filter_name is None:
                raise ValueError('Missing FILTER for instrument filter profile')
            normalize = lambda name: ''.join(str(name).split()).casefold()
            matches = [v for k, v in filters.items() if normalize(k) == normalize(filter_name)]
            if len(matches) != 1 or not isinstance(matches[0], Mapping):
                raise ValueError(f'No unique wavelength definition for filter {filter_name!r}')
            if set(matches[0])-spectral_keys:
                raise ValueError('Filter definitions support only wavelengths and photon_weights')
            overlay(matches[0])
            info['filter'] = str(filter_name)
        required = ['diameter_m', 'obscuration', 'pixel_scale_arcsec']
        missing = [key for key in required if key not in parameters]
        if 'wavelength_nm' not in parameters and 'wavelengths_nm' not in parameters:
            missing.append('wavelength_nm (or wavelengths_nm with photon_weights)')
        if missing:
            raise ValueError('Missing PSF information: '+', '.join(missing))
        image, resolved = _annular_psf(parameters, aperture_radius)
        info.update(status='generated', model='annular_aperture', parameters=resolved,
                    reason=None, assumptions=['circular pupil with concentric central obstruction',
                                              'uniform intra-pixel response',
                                              'no spider diffraction or other pupil structures'])
        return image, info
    except (ValueError, TypeError, KeyError, OSError, OverflowError) as exc:
        info['reason'] = str(exc)
        return None, info


def _save_psf(path, image, info, peak_fraction):
    """Store the actual ideal image and the model used to normalize quality."""
    header = fits.Header({'PSFSRC': info['status'], 'PSFMODEL': info['model'],
                          'PEAKFRAC': peak_fraction})
    if info.get('measurement_filter'):
        header.add_history(info['measurement_filter'])
        header.add_history('PEAKFRAC uses the filtered/interpolated peak over ORIGINAL aperture flux.')
    extensions = []
    if info['status'] == 'generated':
        p = info['parameters']
        header['DIAM_M'] = (p['diameter_m'], 'Pupil outer diameter [m]')
        header['OBSCFRAC'] = (p['obscuration'], 'Inner/outer pupil diameter ratio')
        header['PIXSCLX'] = (p['pixel_scale_arcsec'][0], 'Input x pixel width [arcsec]')
        header['PIXSCLY'] = (p['pixel_scale_arcsec'][1], 'Input y pixel width [arcsec]')
        header['APRAD'] = (p['aperture_radius_pixels'], 'Quality aperture radius [input pixels]')
        header['INTEGSMP'] = p['pixel_integration_samples']
        header['SPECTRAL'] = p['spectral_model']
        header.add_history('Ideal circular/annular pupil; no spider diffraction; uniform pixel response.')
        header.add_history('Pixel-integrated intensity normalized to unit flux over the infinite image plane.')
        extensions.append(fits.BinTableHDU.from_columns([
            fits.Column(name='wavelength', format='D', unit='nm', array=p['wavelengths_nm']),
            fits.Column(name='photon_weight', format='D', array=p['photon_weights']),
        ], name='SPECTRUM'))
    fits.HDUList([fits.PrimaryHDU(np.asarray(image, dtype=float), header), *extensions]).writeto(path)
