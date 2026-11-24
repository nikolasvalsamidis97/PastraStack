"""PastraStack: alignment and ranked stacking for FITS exposure cubes."""

from .alignment import AlignmentConfig, AlignmentResult, FrameAlignment, align
from .detection import DetectionConfig, detect_stars
from .resampling import AlignedStack
from .core import CoreConfig
from .pipeline import StackImage, StackResult, pastraPlot, stack

__all__ = [
    "align", "AlignmentConfig", "AlignmentResult", "FrameAlignment",
    "DetectionConfig", "detect_stars", "AlignedStack",
    "CoreConfig", "StackImage", "StackResult", "stack", "pastraPlot",
]
