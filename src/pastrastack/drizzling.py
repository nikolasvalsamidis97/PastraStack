"""Square-drop Drizzle of original detector pixels using STScI's implementation.

No bilinear pre-shifting is performed. Matrices map input pixel centres into
reference coordinates; the pixmap maps those centres directly to the output
array. Counts are scaled by output_scale**2, preserving the flux convention
when changing pixel area. Missing input pixels carry zero statistical weight.
"""

import numpy as np


def drizzle_backend():
    try:
        import drizzle
        from drizzle.resample import Drizzle
    except ImportError as exc:
        raise ImportError(
            "Drizzle stacking requires the optional dependency: "
            "install pastrastack[drizzle] (or install this checkout with '.[drizzle]')."
        ) from exc
    return Drizzle, drizzle.__version__


def drizzle_frame(frame, matrix, output_shape, origin_xy, output_scale, pixfrac):
    """Return weighted numerator and overlap weights for one original exposure.

    Multiplying Drizzle's mean by its weights preserves the sufficient statistics
    needed to combine any later selection without drizzling that frame again.
    Coverage is obtained from weight > 0, not from the values of science pixels.
    The library operates in float32; subsequent pipeline sums use float64.
    """
    Drizzle, _ = drizzle_backend()
    # Broadcast coordinate vectors instead of allocating two full-sized grids.
    # Keep the arithmetic order identical to the dense-grid implementation.
    yy = np.arange(frame.shape[0], dtype=np.float64)[:, None]
    xx = np.arange(frame.shape[1], dtype=np.float64)[None, :]
    pixmap = np.empty((*frame.shape, 2), dtype=np.float64)
    pixmap[..., 0] = (matrix[0, 0]*xx + matrix[0, 1]*yy + matrix[0, 2] - origin_xy[0]) / output_scale
    pixmap[..., 1] = (matrix[1, 0]*xx + matrix[1, 1]*yy + matrix[1, 2] - origin_xy[1]) / output_scale
    valid = np.isfinite(frame)
    drizzled = Drizzle(kernel='square', out_shape=output_shape, fillval=0., disable_ctx=True)
    drizzled.add_image(
        data=np.where(valid, frame, 0.).astype(np.float32),
        exptime=1., in_units='cps', pixmap=pixmap,
        weight_map=valid.astype(np.float32), wht_scale=1.,
        pixfrac=pixfrac, pixel_scale_ratio=output_scale, iscale=output_scale**2,
    )
    weight = drizzled.out_wht
    numerator = np.where(weight > 0, drizzled.out_img, 0.) * weight
    return numerator, weight
