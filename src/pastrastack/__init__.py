"""PastraStack: alignment and ranked stacking for FITS cubes and SER recordings."""

from importlib import import_module

# Launching the desktop/worker protocol should not import scipy before a window
# can appear. Public scientific objects keep their original implementations.
_EXPORTS = {
    **dict.fromkeys(('AlignmentConfig', 'AlignmentResult', 'FrameAlignment', 'align'), 'alignment'),
    **dict.fromkeys(('DetectionConfig', 'detect_stars'), 'detection'),
    'AlignedStack': 'resampling', 'CoreConfig': 'core', 'ProcessingConfig': 'processing',
    **dict.fromkeys(('StackImage', 'StackResult', 'pastraPlot', 'stack'), 'pipeline'),
    **dict.fromkeys(('BinaryFit', 'fit_binary'), 'binary_psf'),
    'measure_wide': 'wide_pairs', 'run_measurements': 'measurement_batch',
}


def __getattr__(name):
    if name not in _EXPORTS:
        raise AttributeError(f'module {__name__!r} has no attribute {name!r}')
    value = getattr(import_module('.'+_EXPORTS[name], __name__), name)
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(__all__))

__all__ = [
    "align", "AlignmentConfig", "AlignmentResult", "FrameAlignment",
    "DetectionConfig", "detect_stars", "AlignedStack",
    "ProcessingConfig", "CoreConfig", "StackImage", "StackResult", "stack", "pastraPlot",
    "BinaryFit", "fit_binary",
    "measure_wide", "run_measurements",
]
