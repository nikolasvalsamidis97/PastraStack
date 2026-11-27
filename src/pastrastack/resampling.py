"""Resample onto the union of full exposure footprints, without cropping."""

from dataclasses import dataclass, field
import math
from numbers import Real

import numpy as np
from scipy.ndimage import affine_transform

from .registration import transform_points


@dataclass
class AlignedStack:
    data: np.ndarray
    coverage: np.ndarray
    weight: np.ndarray
    origin_xy: tuple[float, float]
    frame_indices: np.ndarray
    pixel_scale: float = field(default=1., kw_only=True)
    method: str = field(default='mean', kw_only=True)
    pixfrac: float | None = field(default=None, kw_only=True)


def resolve_method(method, output_scale=None, pixfrac=None):
    """Normalize a name or ('drizzle', footprint_width, output_pixel_width).

    Keep separate keyword options working for earlier callers, but reject
    mixing them with the tuple so no setting is silently ignored.
    """
    if isinstance(method, tuple):
        if len(method) != 3 or not isinstance(method[0], str) or method[0] != 'drizzle':
            raise ValueError("Use method=('drizzle', pixfrac, output_scale), e.g. ('drizzle', 0.8, 0.5)")
        if output_scale is not None or pixfrac is not None:
            raise ValueError('Put pixfrac and output_scale in the method tuple, not in separate arguments too')
        method, pixfrac, output_scale = method
        if pixfrac is None or output_scale is None:
            raise ValueError('The Drizzle tuple requires numeric pixfrac and output_scale values')
    output_scale, pixfrac = stacking_options(method, output_scale, pixfrac)
    return method, output_scale, pixfrac


def stacking_options(method, output_scale, pixfrac):
    """Validate options before doing expensive alignment or allocating files."""
    if not isinstance(method, str) or method not in ('mean', 'drizzle'):
        raise ValueError("method must be 'mean' or 'drizzle'")
    if method == 'mean':
        if output_scale is not None and output_scale != 1:
            raise ValueError("output_scale is only configurable for method='drizzle'")
        if pixfrac is not None:
            raise ValueError("pixfrac is only supported for method='drizzle'")
        return 1., None
    output_scale = .5 if output_scale is None else output_scale
    pixfrac = .8 if pixfrac is None else pixfrac
    if (not isinstance(output_scale, Real) or isinstance(output_scale, (bool, np.bool_))
            or not np.isfinite(output_scale) or output_scale <= 0):
        raise ValueError('output_scale must be positive and finite')
    if (not isinstance(pixfrac, Real) or isinstance(pixfrac, (bool, np.bool_))
            or not np.isfinite(pixfrac) or not 0 < pixfrac <= 1):
        raise ValueError('pixfrac must be finite and in (0, 1]')
    from .drizzling import drizzle_backend
    drizzle_backend()
    return float(output_scale), float(pixfrac)


def union_canvas(shape, matrices):
    height, width = shape
    corners = np.array([[-0.5, -0.5], [width-0.5, -0.5],
                        [width-0.5, height-0.5], [-0.5, height-0.5]])
    # Include the original reference-sized footprint for direct comparison.
    points = np.concatenate([corners] + [transform_points(corners, m) for m in matrices])
    low = np.floor(points.min(axis=0) + 0.5).astype(int)
    high = np.ceil(points.max(axis=0) + 0.5).astype(int)
    return tuple(int(v) for v in (high - low)[::-1]), tuple(int(v) for v in low)


def output_canvas(shape, matrices, output_scale):
    """Cover the native union at a new sampling, preserving its lower edges.

    origin_xy is the centre of output pixel (0,0) in reference/input pixels.
    For scale=.5, that centre is .25 input pixels below the native grid origin.
    """
    native_shape, native_origin = union_canvas(shape, matrices)
    try:
        output_shape = tuple(math.ceil(size / output_scale) for size in native_shape)
    except OverflowError:
        raise ValueError('Expanded canvas is too large; increase output_scale') from None
    origin = tuple(value - .5 + output_scale/2 for value in native_origin)
    return output_shape, origin


def resample_frame(frame, matrix, output_shape, origin_xy):
    """Return a bilinearly interpolated numerator and validity weight.

    Matrices map input (x,y) to reference (x,y). SciPy expects the inverse map
    in (row,column) order. Invalid/padded pixels carry zero weight, not data.
    """
    inverse = np.linalg.inv(matrix)
    swap = np.array([[0, 1], [1, 0]])
    pull_matrix = swap @ inverse[:2, :2] @ swap
    offset = swap @ (inverse[:2, :2] @ np.asarray(origin_xy) + inverse[:2, 2])
    valid = np.isfinite(frame)
    kwargs = dict(matrix=pull_matrix, offset=offset, output_shape=output_shape,
                  order=1, mode="grid-constant", cval=0.0, prefilter=False)
    numerator = affine_transform(np.where(valid, frame, 0.0).astype(float), **kwargs)
    weight = affine_transform(valid.astype(float), **kwargs)
    return numerator, weight


def integer_translation_matrix(matrix):
    """Round a translation to whole pixels, without approximating any rotation.

    Whole-pixel placement preserves the original detector samples. Rounding
    introduces at most half a pixel of translation error along each axis.
    """
    matrix = np.asarray(matrix, dtype=float)
    if matrix.shape != (3, 3) or not np.isfinite(matrix).all():
        raise ValueError('Expected a finite 3x3 translation matrix')
    if (not np.allclose(matrix[:2, :2], np.eye(2), atol=1e-10, rtol=0)
            or not np.allclose(matrix[2], [0, 0, 1], atol=1e-10, rtol=0)):
        raise ValueError('Whole-pixel alignment supports translations only; rotation needs resampling')
    rounded = np.eye(3)
    rounded[:2, 2] = np.rint(matrix[:2, 2])
    return rounded


def shift_frame_integer(frame, matrix, output_shape, origin_xy):
    """Place original pixel values on a padded canvas by whole-pixel copying.

    No interpolation, smoothing, wrap-around or image combination is performed.
    Return values and a binary validity mask. Outside/invalid pixels have zero
    validity and zero numerator; display them as NaN using the mask.
    """
    rounded = integer_translation_matrix(matrix)
    offset = rounded[:2, 2] - np.asarray(origin_xy)
    if not np.allclose(offset, np.rint(offset), atol=1e-10, rtol=0):
        raise ValueError('Whole-pixel placement requires an integer canvas origin')
    x, y = np.rint(offset).astype(int)
    height, width = frame.shape
    if x < 0 or y < 0 or x+width > output_shape[1] or y+height > output_shape[0]:
        raise ValueError('Canvas does not contain the full shifted exposure')
    valid = np.isfinite(frame)
    values, weight = np.zeros(output_shape), np.zeros(output_shape)
    values[y:y+height, x:x+width] = np.where(valid, frame, 0.)
    weight[y:y+height, x:x+width] = valid
    return values, weight


def combine(frames, diagnostics, *, max_output_pixels=100_000_000,
            method='mean', output_scale=None, pixfrac=None):
    method, output_scale, pixfrac = resolve_method(method, output_scale, pixfrac)
    accepted = [(i, d) for i, d in enumerate(diagnostics) if d.accepted]
    if not accepted:
        raise ValueError("No accepted exposures to stack")
    output_shape, origin = output_canvas(frames.shape[1:], [d.matrix for _, d in accepted], output_scale)
    if math.prod(output_shape) > max_output_pixels:
        raise ValueError("Expanded canvas exceeds max_output_pixels; inspect alignment shifts")
    total = np.zeros(output_shape)
    weight = np.zeros(output_shape)
    coverage = np.zeros(output_shape, dtype=np.int32)
    for i, d in accepted:
        if method == 'drizzle':
            from .drizzling import drizzle_frame
            values, valid_weight = drizzle_frame(
                frames[i], d.matrix, output_shape, origin, output_scale, pixfrac,
            )
        else:
            values, valid_weight = resample_frame(frames[i], d.matrix, output_shape, origin)
        total += values
        weight += valid_weight
        coverage += valid_weight > 1e-8
    mean = np.full(output_shape, np.nan)
    np.divide(total, weight, out=mean, where=weight > 1e-8)
    return AlignedStack(mean, coverage, weight, origin,
                        np.array([d.frame_index for _, d in accepted], dtype=int),
                        pixel_scale=output_scale, method=method, pixfrac=pixfrac)
