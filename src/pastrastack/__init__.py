"""PastraStack: alignment and ranked stacking for FITS exposure cubes."""

from .alignment import AlignmentConfig, AlignmentResult, FrameAlignment, align
from .detection import DetectionConfig, detect_stars
from .resampling import AlignedStack
from .core import CoreConfig
from .processing import ProcessingConfig
from .pipeline import StackImage, StackResult, pastraPlot, stack
from .binary_psf import BinaryFit, fit_binary
from .wide_pairs import measure_wide
from .measurement_batch import run_measurements

__all__ = [
    "align", "AlignmentConfig", "AlignmentResult", "FrameAlignment",
    "DetectionConfig", "detect_stars", "AlignedStack",
    "ProcessingConfig", "CoreConfig", "StackImage", "StackResult", "stack", "pastraPlot",
    "BinaryFit", "fit_binary",
    "measure_wide", "run_measurements",
]
