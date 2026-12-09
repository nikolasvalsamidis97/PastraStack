"""Conservative detector cleanup and bounded-memory science rejection."""
from dataclasses import dataclass
import warnings
import numpy as np
from scipy.ndimage import median_filter, maximum_filter

@dataclass(frozen=True)
class ProcessingConfig:
    """Optional processing settings; defaults mask persistent isolated defects.

    bayer='auto' makes a green superpixel image when BAYERPAT is present;
    'none' leaves the input untouched. crop=(x0,y0,x1,y1) uses the resulting
    input grid, before alignment. Science clipping is recomputed per group;
    set clip_sigma=None to retain a plain weighted mean.
    """
    bad_pixels: bool = True
    bad_pixel_sigma: float = 10.0
    bad_pixel_persistence: float = .8
    clip_sigma: float | None = None
    clip_min_frames: int = 8
    bayer: str = 'auto'
    crop: tuple[int, int, int, int] | None = None
    saturation: float | None = None

    def __post_init__(self):
        if not isinstance(self.bad_pixels, bool):
            raise ValueError('bad_pixels must be True or False')
        if self.bayer not in ('auto', 'green', 'none'):
            raise ValueError("bayer must be 'auto', 'green' or 'none'")
        if not np.isfinite(self.bad_pixel_sigma) or self.bad_pixel_sigma <= 0:
            raise ValueError('bad_pixel_sigma must be positive')
        if not 0 < self.bad_pixel_persistence <= 1:
            raise ValueError('bad_pixel_persistence must be in (0,1]')
        if self.clip_sigma is not None and (not np.isfinite(self.clip_sigma) or self.clip_sigma <= 0):
            raise ValueError('clip_sigma must be positive or None')
        if isinstance(self.clip_min_frames, bool) or not isinstance(self.clip_min_frames, int) or self.clip_min_frames < 3:
            raise ValueError('clip_min_frames must be an integer >= 3')
        if self.saturation is not None and not np.isfinite(self.saturation):
            raise ValueError('saturation must be finite')
        if self.crop is not None and (len(self.crop) != 4 or any(isinstance(x,bool) or not isinstance(x,(int,np.integer)) for x in self.crop)):
            raise ValueError('crop must contain four integer bounds')


def prepare(frames, header, config, *, _copy=True):
    # Internal readers already own their fresh arrays. Avoid copying those
    # large batches again; other callers retain the input-isolation guarantee.
    data = np.array(frames, dtype=float, copy=True) if _copy else np.asarray(frames, dtype=float)
    pattern = str(header.get('BAYERPAT', '')).strip().upper()
    if config.bayer == 'green' and not pattern:
        raise ValueError('Green conversion needs BAYERPAT in the FITS header')
    if config.bayer != 'none' and pattern:
        if pattern not in ('RGGB','BGGR','GRBG','GBRG') or any(n % 2 for n in data.shape[-2:]):
            raise ValueError('Bayer conversion needs an even image shape and a supported BAYERPAT')
        if header.get('XBAYROFF',0) != 0 or header.get('YBAYROFF',0) != 0:
            raise ValueError('Nonzero Bayer offsets require an explicitly corrected BAYERPAT')
        green = [data[:,i//2::2,i%2::2] for i,c in enumerate(pattern) if c == 'G']
        data = (green[0]+green[1])/2  # NaN in either sample invalidates the superpixel.
    if config.crop is not None:
        x0,y0,x1,y1 = config.crop
        if not (0 <= x0 < x1 <= data.shape[2] and 0 <= y0 < y1 <= data.shape[1]):
            raise ValueError('crop lies outside the prepared image')
        data = data[:,y0:y1,x0:x1]
    return data


def persistent_bad_pixels(read, indices, shape, config, report):
    mask = np.zeros(shape, bool)
    if not config.bad_pixels or len(indices) < 5:
        return mask
    ids = indices[np.unique(np.linspace(0,len(indices)-1,min(25,len(indices))).astype(int))]
    votes = np.zeros(shape, np.uint16)
    footprint = np.ones((3,3), bool); footprint[1,1] = False
    report('Detecting persistent bad pixels', 0, len(ids))
    for j,index in enumerate(ids):
        data = read([index])[0]
        finite = np.isfinite(data)
        background = np.nanmedian(data)
        clean = np.where(finite, data, background)
        local = median_filter(clean, size=5)
        residual = clean-local
        sigma = max(1.4826*np.median(np.abs(residual[finite]-np.median(residual[finite]))), 1e-6) if finite.any() else 1
        # An isolated spike must dominate *every* immediate neighbour. This
        # deliberately leaves smooth stellar cores and extended structure alone.
        neighbours = maximum_filter(np.maximum(residual,0), footprint=footprint)
        sharp = residual > np.maximum(config.bad_pixel_sigma*sigma, 5*neighbours)
        cold = -residual > np.maximum(config.bad_pixel_sigma*sigma,
                    5*maximum_filter(np.maximum(-residual,0),footprint=footprint))
        votes += finite & (sharp | cold)
        report('Detecting persistent bad pixels', j+1, len(ids))
    return votes >= max(5, int(np.ceil(config.bad_pixel_persistence*len(ids))))


def _sample_median(samples):
    """Exact NaN median, using partition on fully covered pixel columns.

    NumPy's masked-median path sorts even columns with no missing samples.
    Interior science pixels can use the faster ordinary median; retain the
    original NaN handling at detector defects and padded image boundaries.
    """
    complete = np.isfinite(samples).all(axis=0)
    if complete.all():
        return np.median(samples, axis=0)
    if not complete.any():
        return np.nanmedian(samples, axis=0)
    result = np.empty(samples.shape[1:], dtype=samples.dtype)
    result[complete] = np.median(samples[:, complete], axis=0, overwrite_input=True)
    result[~complete] = np.nanmedian(samples[:, ~complete], axis=0, overwrite_input=True)
    return result


def _calibrated_quantization_step(step, masters):
    """Conservative upper bound on one input count after calibration.

    Bias/dark subtraction leaves the input increment unchanged. Use the largest
    valid flat-field amplification. Bayer averaging and the nonnegative mean/
    drizzle overlap kernels cannot increase this bound. This is a safeguard,
    not an estimate of detector read noise or a propagated variance model.
    """
    if step and masters is not None and masters.flat is not None:
        good = ~masters.invalid & np.isfinite(masters.flat) & (masters.flat > 0)
        if good.any():
            step /= float(np.min(masters.flat[good]))
    return float(step)


def clipped_combine(values, weights, start, stop, sigma, min_frames, report,
                    *, quantization_step=0.0):
    """Clip normalized samples; sum their original numerator/overlap weights.

    A tied/quantized distribution can have zero MAD despite ordinary noise.
    When the input encoding is known, never clip within sigma input intensity
    steps of the median. Preserve the MAD rule for broader distributions and
    floating-point inputs of unknown quantization.
    """
    if not np.isfinite(quantization_step) or quantization_step < 0:
        raise ValueError('quantization_step must be finite and nonnegative')
    n,h,w = stop-start,*values.shape[1:]
    rows=max(1,min(h,64*1024**2//max(n*w*8*6,1)))
    total=np.zeros((h,w)); weight=total.copy(); coverage=np.zeros((h,w),np.int32)
    rejected=np.zeros((h,w),np.int32)
    for y in range(0,h,rows):
        ys=slice(y,min(y+rows,h))
        nums=np.array(values[start:stop,ys],dtype=float)
        ws=np.array(weights[start:stop,ys],dtype=float)
        valid=(ws>1e-8)&np.isfinite(nums)&np.isfinite(ws)
        samples=np.divide(nums,ws,out=np.full_like(nums,np.nan),where=valid)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            centre=_sample_median(samples)
            scatter=1.4826*_sample_median(np.abs(samples-centre))
        # Retain numerical roundoff when an otherwise noiseless distribution has MAD=0.
        floor=np.maximum(sigma*quantization_step,
                         32*np.finfo(np.float32).eps*np.maximum(1,np.abs(centre)))
        reject=valid & (np.abs(samples-centre)>np.maximum(sigma*scatter,floor))
        reject &= valid.sum(axis=0)>=min_frames
        reject &= (valid & ~reject).sum(axis=0)>=3
        keep=valid & ~reject
        total[ys]=np.sum(np.where(keep,nums,0),axis=0)
        weight[ys]=np.sum(np.where(keep,ws,0),axis=0)
        coverage[ys]=keep.sum(axis=0);rejected[ys]=reject.sum(axis=0)
        if y == 0 or ys.stop == h or y//rows % 25 == 0:
            report('Rejecting science outliers',ys.stop,h)
    return total,weight,coverage,rejected
