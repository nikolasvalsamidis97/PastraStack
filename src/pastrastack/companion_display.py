"""Display-only faint detail filtering and sampling in original image coordinates."""
import numpy as np


def preview_bounds(shape, xlim, ylim, maximum=512):
    """Visible pixel centres, capped around the viewport centre (also mirrored)."""
    slices = []
    for size, limits in zip(shape, (ylim, xlim)):
        lo, hi = sorted(limits)
        start, stop = max(0, int(np.ceil(lo))), min(size, int(np.floor(hi))+1)
        if stop <= start:
            return None
        if stop-start > maximum:
            start = max(start, int((start+stop-maximum)//2))
            stop = start+maximum
        slices.append(slice(start, stop))
    return tuple(slices)


def preview_pixels(data, bounds, sigma=None):
    """Original samples or NaN-aware high-pass, with sufficient convolution halo.

    No input writes, resampling, centroiding or fit-setting changes.
    """
    ys, xs = bounds
    if sigma is None:
        return np.ma.masked_invalid(np.ma.array(data[ys, xs], dtype=float, copy=True))
    from scipy.ndimage import gaussian_filter
    if not np.isfinite(sigma) or not .5 <= sigma <= 12:
        raise ValueError('Display detail size must be between 0.5 and 12 pixels.')
    pad = int(np.ceil(4*sigma))
    y0, x0 = max(0, ys.start-pad), max(0, xs.start-pad)
    y1, x1 = min(data.shape[0], ys.stop+pad), min(data.shape[1], xs.stop+pad)
    cut = np.ma.asarray(data[y0:y1, x0:x1], dtype=float).filled(np.nan)
    valid = np.isfinite(cut)
    weighted = gaussian_filter(np.where(valid, cut, 0.), sigma, mode='reflect')
    weights = gaussian_filter(valid.astype(float), sigma, mode='reflect')
    smooth = np.divide(weighted, weights, out=np.zeros_like(weighted), where=weights>1e-12)
    result = np.where(valid, cut-smooth, np.nan)
    return np.ma.masked_invalid(result[ys.start-y0:ys.stop-y0, xs.start-x0:xs.stop-x0])


def display_limits(data, signed=False):
    """Bounded finite sample; return None for an empty viewport."""
    array = np.ma.asarray(data)
    step = max(1, int(np.ceil(np.sqrt(array.size/200000))))
    values = array[::step, ::step].compressed()
    values = values[np.isfinite(values)]
    if not values.size:
        return None
    if signed:
        limit = max(float(np.percentile(abs(values), 99)), 1e-8)
        return -limit, limit
    lo, hi = np.percentile(values, [5, 99.9])
    return float(lo), float(max(hi, lo+max(abs(lo), 1)*1e-8))


def filtered_frames(arrays, sigma, cancelled):
    """Filter at native resolution in cancellable tiles with overlapping halos."""
    frames = []
    for data in arrays:
        height, width = data.shape
        frame = np.empty(data.shape, dtype=np.float32)
        for y in range(0, height, 512):
            for x in range(0, width, 512):
                if cancelled.is_set():
                    return []
                bounds = (slice(y, min(y+512, height)), slice(x, min(x+512, width)))
                frame[bounds] = preview_pixels(data, bounds, sigma).filled(np.nan)
        frames.append(frame)
    return frames


def visible_samples(data, transform, xlim, ylim):
    """Sample finite pixel centres inside the viewport, including rotated images."""
    corners = transform.inverted().transform([(x, y) for x in xlim for y in ylim])
    bounds = preview_bounds(data.shape, *zip(corners.min(0), corners.max(0)), maximum=max(data.shape))
    if bounds is None:
        return np.empty(0)
    ys, xs = bounds
    view = data[bounds]
    step = max(1, int(np.ceil(np.sqrt(view.size/200000))))
    sample = np.ma.masked_invalid(view[::step, ::step])
    if transform.get_matrix()[0, 1] or transform.get_matrix()[1, 0]:
        y, x = np.indices(sample.shape)
        xy = np.column_stack((xs.start+x.ravel()*step, ys.start+y.ravel()*step))
        u, v = transform.transform(xy).T
        outside = (u < min(xlim)) | (u > max(xlim)) | (v < min(ylim)) | (v > max(ylim))
        sample = np.ma.masked_where(outside.reshape(sample.shape), sample)
    return sample.compressed()
