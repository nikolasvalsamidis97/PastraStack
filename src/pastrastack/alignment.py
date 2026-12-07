"""Public alignment API; estimates transforms without modifying the input."""

from dataclasses import dataclass, field

import numpy as np

from .detection import DetectionConfig, StarCatalog, detect_stars
from .io import read_cube, _frame_rejection_reason
from .registration import match_rigid, match_translation, rotation_degrees
from .resampling import combine
from .core import CoreConfig, core_translation, locate_core, _filter_for_tracking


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
    reference_anchors: tuple[tuple[float, float], ...] | None = None

    def __post_init__(self):
        if self.model not in ("rigid", "translation", "core", "none"):
            raise ValueError("model must be 'rigid', 'translation', 'core', or 'none'")
        if not isinstance(self.min_matches, (int, np.integer)) or self.min_matches < 2:
            raise ValueError("min_matches must be an integer >= 2")
        for name in ("match_tolerance", "max_rms"):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive and finite")
        if not 0 < self.max_rotation_deg <= 180:
            raise ValueError("max_rotation_deg must be in (0, 180]")
        if not 0 < self.min_correlation <= 1:
            raise ValueError("min_correlation must be in (0, 1]")
        if self.reference_anchors is not None:
            points = np.asarray(self.reference_anchors, dtype=float)
            if (self.model != 'rigid' or points.ndim != 2 or points.shape[1] != 2
                    or len(points) < self.min_matches or not np.isfinite(points).all()):
                raise ValueError('reference_anchors requires rigid alignment and at least min_matches finite (x, y) points')


def _selected_catalog(catalog, config):
    """Restrict the reference catalogue to distinct user-selected detected stars."""
    if config.reference_anchors is None:
        return catalog
    selected = []
    for point in config.reference_anchors:
        distances = np.linalg.norm(catalog.xy - point, axis=1)
        if not len(distances) or distances.min() > config.core.search_radius:
            raise ValueError('A selected anchor has no detected star within the search radius')
        index = int(distances.argmin())
        if index in selected:
            raise ValueError('Selected anchors must correspond to different stars')
        selected.append(index)
    return StarCatalog(catalog.xy[selected], catalog.flux[selected], catalog.background, catalog.noise)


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

    def stack(self, *, method='mean', max_output_pixels=100_000_000):
        """Mean of accepted exposures on their full union canvas; no trimming.

        This diagnostic combination performs no Strehl ranking or selection.
        Uncovered pixels are NaN, and partial edges have validity weights.
        method=('drizzle', 0.8, 0.5) sets footprint and output pixel widths
        relative to the original pixels; 'mean' uses native-scale bilinear pixels.
        """
        return combine(self.frames, self.diagnostics, max_output_pixels=max_output_pixels,
                       method=method)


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
        model='none' retains input pixel positions with identity transforms and
        needs no stars. Raw integrity checks still reject empty exposures.

    Returns
    -------
    AlignmentResult
        Forward 3x3 matrices in zero-based (x,y), masks and per-frame diagnostics.
        Failed fits are retained with accepted=False; no silent model fallback.
    """
    config = config or AlignmentConfig()
    frames, indices = read_cube(source, frame_indices, hdu)
    rejections = [_frame_rejection_reason(frame) for frame in frames]
    return _align_frames(frames, indices, reference_index, config, rejections)


def _align_frames(frames, indices, reference_index, config, rejections):
    """Align prepared frames with integrity decisions made on raw exposures."""
    if config.model == 'none':
        reasons = [reason or _frame_rejection_reason(frame)
                   for frame, reason in zip(frames, rejections)]
        usable = [i for i, reason in enumerate(reasons) if reason is None]
        if not usable:
            raise ValueError('No usable exposures to combine without alignment')
        if reference_index is None:
            ref = usable[0]
        else:
            if not isinstance(reference_index, (int, np.integer)) or reference_index not in indices:
                raise ValueError('reference_index must be an original selected integer cube index')
            ref = int(np.flatnonzero(indices == reference_index)[0])
            if reasons[ref] is not None:
                raise ValueError(f'Selected reference {reference_index} rejected: {reasons[ref]}')
        diagnostics = [FrameAlignment(int(index), reason is None, 'none',
                       np.eye(3) if reason is None else None, 0,
                       reason=reason or 'Alignment skipped; original pixel positions retained')
                       for index, reason in zip(indices, reasons)]
        return AlignmentResult(frames, indices, int(indices[ref]), diagnostics, [], config)
    catalogs = [detect_stars(frame, config.detection) if rejection is None else
                StarCatalog(np.empty((0, 2)), np.empty(0), np.nan, np.nan)
                for frame, rejection in zip(frames, rejections)]
    required = config.min_matches if config.model == "rigid" else 1
    if reference_index is not None:
        if not isinstance(reference_index, (int, np.integer)):
            raise ValueError("reference_index must be an original integer cube index")
        matches = np.flatnonzero(indices == reference_index)
        if not len(matches):
            raise ValueError("reference_index must be one of the selected frame_indices")
        ref = int(matches[0])
        if rejections[ref] is not None:
            raise ValueError(f'Selected reference {reference_index} rejected: {rejections[ref]}')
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
    reference = _selected_catalog(catalogs[ref], config)
    if len(reference) < required:
        raise ValueError(f"Selected reference needs at least {required} usable stars")
    reference_core = None
    if config.model == "core":
        anchor = config.core.reference_xy
        if anchor is None:
            anchor = reference.xy[0]
        reference_core = locate_core(frames[ref], anchor, config.core,
                                     background=reference.background, noise=reference.noise)
        filtered_reference = _filter_for_tracking(frames[ref], reference_core.background)
    diagnostics = []
    for i, (frame, cat) in enumerate(zip(frames, catalogs)):
        d = FrameAlignment(int(indices[i]), False, config.model, None, len(cat))
        if rejections[i] is not None:
            d.reason = rejections[i]
            diagnostics.append(d)
            continue
        try:
            if i == ref:
                d.matrix, d.n_matched, d.rms_pixels = np.eye(3), len(reference), 0.0
                d.method, d.reason = "reference", "Reference exposure"
                d.matched_xy = reference.xy.copy()
                d.reference_xy = reference.xy.copy()
            elif config.model == "core":
                d.matrix, d.correlation, measured = core_translation(
                    frame, frames[ref], reference_core, config.core, config.min_correlation,
                    _background_stats=(cat.background, cat.noise),
                    _filtered_reference=filtered_reference,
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
