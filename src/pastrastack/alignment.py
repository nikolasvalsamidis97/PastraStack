"""Public alignment API; estimates transforms without modifying the input."""

from dataclasses import dataclass, field

import numpy as np

from .detection import DetectionConfig, detect_stars
from .io import read_cube
from .registration import match_rigid, match_translation, rotation_degrees
from .resampling import combine
from .core import CoreConfig, core_translation, locate_core


@dataclass(frozen=True)
class AlignmentConfig:
    model: str = "rigid"
    detection: DetectionConfig = field(default_factory=DetectionConfig)
    min_matches: int = 3
    match_tolerance: float = 2.0
    max_rms: float = 1.0
    max_rotation_deg: float = 180.0
    min_correlation: float = 0.2
    core: CoreConfig = field(default_factory=CoreConfig)

    def __post_init__(self):
        if self.model not in ("rigid", "translation", "core"):
            raise ValueError("model must be 'rigid', 'translation', or 'core'")
        if not isinstance(self.min_matches, (int, np.integer)) or self.min_matches < 2:
            raise ValueError("min_matches must be an integer >= 2")
        for name in ("match_tolerance", "max_rms"):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive and finite")
        if not 0 < self.max_rotation_deg <= 180:
            raise ValueError("max_rotation_deg must be in (0, 180]")
        if not 0 < self.min_correlation <= 1:
            raise ValueError("min_correlation must be in (0, 1]")


@dataclass
class FrameAlignment:
    frame_index: int
    accepted: bool
    method: str
    matrix: np.ndarray | None
    n_detected: int
    n_matched: int = 0
    rms_pixels: float = np.nan
    correlation: float = np.nan
    reason: str = ""
    matched_xy: np.ndarray = field(default_factory=lambda: np.empty((0, 2)))
    reference_xy: np.ndarray = field(default_factory=lambda: np.empty((0, 2)))
    core_snr: float = np.nan
    peak_ratio: float = np.nan
    quality: float = np.nan
    peak: float = np.nan
    flux: float = np.nan
    background: float = np.nan

    @property
    def rotation_deg(self):
        return rotation_degrees(self.matrix) if self.matrix is not None else np.nan

    @property
    def shift_xy(self):
        return self.matrix[:2, 2].copy() if self.matrix is not None else np.full(2, np.nan)


@dataclass
class AlignmentResult:
    frames: np.ndarray
    frame_indices: np.ndarray
    reference_index: int
    diagnostics: list[FrameAlignment]
    catalogs: list
    config: AlignmentConfig

    @property
    def accepted(self):
        return np.array([d.accepted for d in self.diagnostics])

    def stack(self, *, max_output_pixels=100_000_000, method='mean',
              output_scale=None, pixfrac=None):
        """Mean of accepted exposures on their full union canvas; no trimming.

        This diagnostic combination performs no Strehl ranking or selection.
        Uncovered pixels are NaN, and partial edges have validity weights.
        """
        return combine(self.frames, self.diagnostics, max_output_pixels=max_output_pixels,
                       method=method, output_scale=output_scale, pixfrac=pixfrac)


def align(source, *, frame_indices=None, reference_index=None, config=None, hdu=0):
    """Estimate exposure-to-reference rotation/translation transforms.

    Parameters
    ----------
    source : path or ndarray
        FITS cube or array shaped (exposures, height, width). Selected frames
        are held in memory. Use frame_indices for large cubes.
    frame_indices : sequence of int, optional
        Original zero-based cube indices to process, preserving supplied order.
    reference_index : int, optional
        Original cube index, which must be among selected frames. By default
        prefer the frame with the most detected stars, then highest peak S/N.
    config : AlignmentConfig, optional
        Default fits rotation plus translation using >=3 matched stars.
        Set min_matches=2 for known two-star fields (less independently
        constrained). model='translation' explicitly assumes zero rotation.
        model='core' uses coarse correlation followed by local sharp-template
        registration, with core-confidence checks; it also assumes zero rotation.

    Returns
    -------
    AlignmentResult
        Forward 3x3 matrices in zero-based (x,y), masks and per-frame diagnostics.
        Failed fits are retained with accepted=False; no silent model fallback.
    """
    config = config or AlignmentConfig()
    frames, indices = read_cube(source, frame_indices, hdu)
    catalogs = [detect_stars(frame, config.detection) for frame in frames]
    required = config.min_matches if config.model == "rigid" else 1
    if reference_index is not None:
        if not isinstance(reference_index, (int, np.integer)):
            raise ValueError("reference_index must be an original integer cube index")
        matches = np.flatnonzero(indices == reference_index)
        if not len(matches):
            raise ValueError("reference_index must be one of the selected frame_indices")
        ref = int(matches[0])
    else:
        candidates = [i for i, cat in enumerate(catalogs) if len(cat) >= required]
        if not candidates:
            raise ValueError(
                f"No reference has {required} usable stars for {config.model} alignment. "
                "Inspect detections; use model='translation' explicitly only if rotation can be ignored."
            )
        ref = max(candidates, key=lambda i: (
            len(catalogs[i]),
            (np.nanmax(frames[i]) - catalogs[i].background) / max(catalogs[i].noise, 1e-12),
        ))
    reference = catalogs[ref]
    if len(reference) < required:
        raise ValueError(f"Selected reference needs at least {required} usable stars")
    reference_core = None
    if config.model == "core":
        anchor = config.core.reference_xy
        if anchor is None:
            anchor = reference.xy[0]
        reference_core = locate_core(frames[ref], anchor, config.core)
    diagnostics = []
    for i, (frame, cat) in enumerate(zip(frames, catalogs)):
        d = FrameAlignment(int(indices[i]), False, config.model, None, len(cat))
        try:
            if i == ref:
                d.matrix, d.n_matched, d.rms_pixels = np.eye(3), len(cat), 0.0
                d.method, d.reason = "reference", "Reference exposure"
                d.matched_xy = cat.xy.copy()
                d.reference_xy = cat.xy.copy()
            elif config.model == "core":
                d.matrix, d.correlation, measured = core_translation(
                    frame, frames[ref], reference_core, config.core, config.min_correlation,
                )
                d.n_matched = 1
                d.matched_xy = measured.xy[None, :]
                d.reference_xy = reference_core.xy[None, :]
                d.reason = "Local core translation: rotation was not measured"
            elif config.model == "rigid":
                matrix, si, ri, rms = match_rigid(
                    cat, reference, min_matches=config.min_matches,
                    tolerance=config.match_tolerance, max_rms=config.max_rms,
                    max_rotation=config.max_rotation_deg,
                )
                d.matrix, d.n_matched, d.rms_pixels = matrix, len(si), rms
                d.matched_xy, d.reference_xy = cat.xy[si], reference.xy[ri]
                if len(si) == 2:
                    d.reason = "Two-star fit: no third-star cross-check; identity may be ambiguous"
            else:
                if not len(cat):
                    raise ValueError("No usable star detected")
                d.matrix, d.correlation = match_translation(
                    frame, frames[ref], cat.background, reference.background,
                    config.min_correlation,
                )
                d.reason = "Translation only: rotation was not measured"
            if config.model == "core":
                measured = reference_core if i == ref else measured
                d.core_snr, d.peak_ratio = measured.snr, measured.peak_ratio
                d.quality, d.peak, d.flux = measured.quality, measured.peak, measured.flux
                d.background = measured.background
            d.accepted = True
        except ValueError as exc:
            d.reason = str(exc)
        diagnostics.append(d)
    return AlignmentResult(frames, indices, int(indices[ref]), diagnostics, catalogs, config)
