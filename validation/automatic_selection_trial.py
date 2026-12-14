"""Research only. Run from the repository root with Python and PastraStack dependencies.

Use real production alignment, ranking, cached native means and PSF fitting.
All reduction folders are temporary. No stored user results are modified.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import sys
import tempfile
import time

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "src"))
import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares
from pastrastack import stack
from pastrastack.core import CoreConfig
from pastrastack.alignment import AlignmentConfig
from pastrastack.binary_psf import fit_binary, PSFFitError
from pastrastack.processing import ProcessingConfig

CASES = ("90 good", "30 good", "10 good", "gradual", "uniform", "90 good noisy")
PAIRS = ((5.2, .60), (4.5, .85), (6., .15))
FIXED = (5, 10, 20, 30, 50, 70, 90, 100)
A = np.array([31., 36.])
REF = np.array([72., 39.])


def generate(case, pair, seed):
    """Variable anisotropic core + halo + asymmetric speckle. 2x2 subpixel integration."""
    rng = np.random.default_rng(seed)
    sep, ratio = PAIRS[pair]
    direction = np.array([.6, -.8]) * sep
    n = 100
    if case == "gradual":
        width = np.linspace(1.35, 3.15, n)
    else:
        good = 100 if case == "uniform" else int(case.split()[0])
        width = np.where(np.arange(n) < good, 1.55, 2.95)
    rng.shuffle(width)
    shifts = rng.uniform(-1.6, 1.6, (n, 2))
    cube = np.empty((n, 76, 96), np.float32)
    y, x = np.indices((72,72), dtype=float) / 2 - 18.25
    # Draw only local source patches. Stars in the same frame share the instantaneous PSF.
    for i, w in enumerate(width):
        sx = w * rng.uniform(.97, 1.03)
        sy = sx * rng.uniform(.91, 1.09)
        theta = rng.uniform(0, np.pi)
        a,b = np.cos(theta),np.sin(theta)
        hx,hy = rng.normal(0, 2, 2)
        halo = rng.uniform(.13,.21)
        speckle = rng.uniform(0,.055)
        photons = (5500 if case.endswith("noisy") else 45000) * rng.uniform(.9,1.1)
        scene = np.full(cube.shape[1:], 80.)
        for pos, strength in ((A,1.),(A+direction,ratio),(REF,1.2)):
            cx,cy = np.rint(pos).astype(int)
            dx,dy = pos + shifts[i] - [cx,cy]
            u,v = x-dx, y-dy
            core = np.exp(-.5*(((u*a+v*b)/sx)**2 + ((v*a-u*b)/sy)**2))/(sx*sy)
            skirt = np.exp(-.5*(u*u+v*v)/4.5**2)/4.5**2
            knot = np.exp(-.5*((u-hx)**2+(v-hy)**2)/1.6**2)/1.6**2
            profile = ((1-halo-speckle)*core + halo*skirt + speckle*knot)/(2*np.pi)
            scene[cy-18:cy+18,cx-18:cx+18] += strength*photons*profile.reshape(36,2,36,2).mean((1,3))
        cube[i] = rng.poisson(scene) + rng.normal(0,3,scene.shape)
    return cube, shifts, width, direction


def cutoffs(q):
    """Use only the ranked scores. Ignore gaps in either extreme 5% tail."""
    n = len(q)
    k = int(np.ceil(.05*n))
    baseline = q[:k].mean()
    gaps = (q[:-1]-q[1:])/baseline
    idx = np.arange(1,n)
    cliff = np.where((idx>=k) & (idx<=n-k) & (gaps>=.12))[0]
    edge = int(cliff[np.argmax(gaps[cliff])] + 1) if len(cliff) else n
    mean_ok = np.cumsum(q)/np.arange(1,n+1) >= .9*baseline
    cap = int(np.flatnonzero(mean_ok)[-1]+1)
    return edge, min(edge,cap)


def concentration(image, xy):
    x,y = np.rint(xy).astype(int)
    z = image[y-15:y+16,x-15:x+16].astype(float)
    yy,xx = np.indices(z.shape)
    r = np.hypot(xx-15,yy-15)
    z -= np.nanmedian(z[r>=13])
    return np.nansum(z[r<=3])/np.nansum(z[r<=10])


def core_width(image, xy):
    """Fit a single elliptical Gaussian + floor in a 15px square on the witness star."""
    x,y = np.rint(xy).astype(int)
    z = image[y-7:y+8,x-7:x+8].astype(float)
    z = (z-np.nanmedian(z))/np.ptp(z)
    yy,xx = np.indices(z.shape)-7
    def residual(p):
        u,v = (xx-p[0])/p[2], (yy-p[1])/p[3]
        return (p[5]*np.exp(-.5*(u*u+v*v-2*p[4]*u*v)/(1-p[4]**2))+p[6]-z).ravel()
    f = least_squares(residual, [0,0,1.7,1.7,0,1,0],
                      bounds=([-4,-4,.5,.5,-.85,0,-1],[4,4,6,6,.85,3,1]))
    assert f.success
    dx,dy,sx,sy,rho = f.x[:5]
    return float(2.35482*np.sqrt(sx*sy)*(1-rho*rho)**.25), (x+dx,y+dy)


def sky_snr(image, xy, real):
    """Fixed 5x5 source box / scatter in 5x5 blank boxes. Background-limited proxy."""
    x,y = np.rint(xy).astype(int)
    if real:
        patch = image[y-55:y+55,x-55:x+55]
        blocks = patch.reshape(22,5,22,5).sum((1,3))
        yy,xx = np.indices(blocks.shape)
        boxes = blocks[np.hypot(xx-10.5,yy-10.5)>7]
    else:
        # Fixed sky strips in the fully covered detector interior, far from all sources.
        patch = np.vstack([image[8:18,8:88],image[59:69,8:88]])
        boxes = patch.reshape(4,5,16,5).sum((1,3)).ravel()
    med = np.nanmedian(boxes)
    noise = (1.4826*np.nanmedian(np.abs(boxes-med)) if real else np.std(boxes,ddof=1))
    return float((image[y-2:y+3,x-2:x+3].sum()-med)/noise)


def background_check(result, k, xy, image):
    """Compare far-field spatial scatter with a difference of interleaved ranked halves."""
    x,y = np.rint(xy).astype(int)
    window = np.s_[:, y-125:y+125, x-125:x+125]
    yy,xx = np.indices((50,50))
    use = np.hypot(xx-24.5,yy-24.5)>19
    def boxes(a):
        return a.reshape(50,5,50,5).sum((1,3))[use]
    def scatter(a):
        return 1.4826*np.nanmedian(np.abs(a-np.nanmedian(a)))
    def half(start):
        w = result._weights[window][start:k:2].sum(0,dtype=float)
        total = result._values[window][start:k:2].sum(0,dtype=float)
        return np.divide(total,w,out=np.full_like(total,np.nan),where=w>0)
    sky = boxes(image[y-125:y+125,x-125:x+125])
    signal = image[y-2:y+3,x-2:x+3].sum()-np.nanmedian(sky)
    # Scale the difference RMS to the mean of k equally noisy independent frames.
    diff = boxes(half(0)-half(1))*np.sqrt((k//2)*(k-k//2))/k
    return dict(far_snr=float(signal/scatter(sky)), split_snr=float(signal/scatter(diff)))


def independent_reference():
    """Alternative to a same-field witness. Fixed, symmetric, no speckle or photon noise."""
    y,x = np.indices((25,25))-12
    r2 = x*x+y*y
    return sum(f*np.exp(-.5*r2/s**2)/s**2 for f,s in ((.83,1.65),(.17,4.5)))


def evaluate(task):
    case, pair, repeat, base = task
    real = case == 'GJ2060'
    seed = 420000 + 10000*(CASES.index(case) if not real else 7) + 1000*pair + repeat
    if real:
        source = sorted((Path(base)/'GJ2060_AB/2012-11-25/science').glob('*.fits'))[repeat]
        psf = fits.getdata(next((Path(base)/'Test_data-selected/PSF_references').glob('GJ3305A*fits')))
        options = {}
    else:
        source, shifts, width, direction = generate(case,pair,seed)
        options = dict(config=AlignmentConfig(model='core', core=CoreConfig(reference_xy=tuple(A))),
                       processing=ProcessingConfig(bad_pixels=False))
    with tempfile.TemporaryDirectory() as work, stack(source, output_dir=work, storage='cached',
            method='mean', groups=[], verbose=False, **options) as result:
        ids = result.ranked_indices
        q = np.array(result.diagnostics['quality'][ids],float)
        assert np.all(np.isfinite(q)) and np.all(np.diff(q)<=0)
        n = len(ids)
        edge,guard = cutoffs(q)
        origin = np.array(result._metadata['origin_xy'])
        anchor = np.array(result._metadata['reference_xy'])-origin
        if not real:
            centre = A + shifts[result.reference_index] - origin
            witness = centre + REF - A
            # Fixed slightly imprecise initial clicks, common to every selection.
            guesses = np.array([centre+[-.3,.25],centre+direction+[.45,-.3]])
        else:
            guesses = np.array([anchor,anchor+[4.,-3.]])
        counts = {str(p): int(np.ceil(p*n/100)) for p in FIXED}
        counts.update(cliff=edge,score_guard=guard)
        # Inspect a small aligned central patch every five percentage points.
        x,y = np.rint(anchor).astype(int)
        sl = np.s_[:, y-15:y+16, x-15:x+16]
        sums = np.cumsum(result._values[sl],axis=0,dtype=float)
        weights = np.cumsum(result._weights[sl],axis=0,dtype=float)
        cs = {}
        for k in sorted({int(np.ceil(p*n/100)) for p in range(5,101,5)}|{edge}):
            patch = np.divide(sums[k-1],weights[k-1],out=np.full((31,31),np.nan),where=weights[k-1]>1e-8)
            cs[k] = float(concentration(patch,(15,15)))
        counts['core_guard'] = max(k for k,c in cs.items() if k<=edge and c>=.95*cs[counts['5']])
        rows = {}
        for k in sorted(set(counts.values())):
            # Choose a percentile inside the count interval to avoid rounding up by one.
            im = result.group[str(100*(k-.5)/n)]
            assert np.array_equal(im.frame_indices, ids[:k])
            image = im.data
            if real:
                from close_binary_alignment_trial import fit_pair
                desc = fit_pair(image[y-24:y+25,x-24:x+25])
                fwhm = desc['fwhm_px']
                refxy = (12.,12.)
                refimage = psf
            else:
                fwhm,refxy = core_width(image,witness)
                refimage = image
            row = dict(k=k, fwhm=fwhm, snr=sky_snr(image,anchor if real else refxy,real),
                       concentration=float(concentration(image,anchor)))
            if not real:
                row['broad'] = int(np.sum(width[ids[:k]]>2.5))
                if k in {counts[m] for m in ('5','30','100','core_guard')}:
                    try:
                        alt = fit_binary(image, guesses, (12,12), psf_image=independent_reference(),
                                         radius=10, fit_psf_width=True, search_radius=4., highpass_fwhm=10.)
                        row['external_sep_error'] = abs(float(np.linalg.norm(alt.positions[1]-alt.positions[0]))-PAIRS[pair][0])
                        row['external_ratio_error'] = abs(float(alt.amplitudes[1]/alt.amplitudes[0])-PAIRS[pair][1])
                    except PSFFitError as exc:
                        row['external_failure'] = str(exc)
            else:
                row.update(background_check(result,k,anchor,image))
            try:
                fit = fit_binary(image, guesses, refxy, psf_image=refimage, radius=10,
                                 fit_psf_width=real, search_radius=4., highpass_fwhm=10.)
                sep = float(np.linalg.norm(fit.positions[1]-fit.positions[0]))
                ratio = float(fit.amplitudes[1]/fit.amplitudes[0])
                row.update(separation=sep, ratio=ratio)
                if not real:
                    row.update(sep_error=abs(sep-PAIRS[pair][0]), ratio_error=abs(ratio-PAIRS[pair][1]))
            except PSFFitError as exc:
                row['failure'] = str(exc)
            rows[k] = row
        return dict(case=case,pair=pair,repeat=repeat,seed=None if real else seed,accepted=n,
                    scores=q.tolist(), selections=counts, metrics=list(rows.values()),
                    source=source.name if real else None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--repeats',type=int,default=12)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--data',type=Path,default=OUT.parents[1]/'Test_files')
    parser.add_argument('--output',type=Path,default=OUT/'automatic-selection.json')
    args = parser.parse_args()
    tasks = [(case,pair,i,None) for i in range(args.repeats) for case in CASES for pair in range(len(PAIRS))]
    if args.data.exists():
        tasks += [('GJ2060',0,i,str(args.data)) for i in range(4)]
    start = time.perf_counter()
    results = []
    with ProcessPoolExecutor(args.workers) as pool:
        for i,row in enumerate(pool.map(evaluate,tasks)):
            results.append(row)
            if i%12==0 or row['source']:
                print(i+1, row['case'],row['selections'], round(time.perf_counter()-start,1), flush=True)
    args.output.write_text(json.dumps(results,allow_nan=False,indent=1)+'\n')

if __name__ == '__main__':
    main()
