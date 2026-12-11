"""Close-binary alignment audit; production algorithms and data are unchanged.

Compare production local-peak shifts against independent whole-cutout fits,
using a single reference or a reference built from ten training exposures.
Odd frames are held out of reference construction. Selection/ranking and science
resampling are shared by all methods. Synthetic shifts provide absolute truth;
real-data Gaussian widths/separations are descriptive, not calibrated astrometry.
Run from the repo root: .venv-app-tk9/bin/python validation/close_binary_alignment_trial.py
"""
from pathlib import Path
import sys, json, time, tempfile, argparse, hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates, maximum_filter
from scipy.optimize import least_squares
from pastrastack.alignment import AlignmentConfig, _align_frames
from pastrastack.pipeline import _reference
from pastrastack.registration import match_translation
from pastrastack.resampling import resample_frame

OUT=Path(__file__).resolve().parent
METHODS=('peak','pair_single','pair_multi')


def matrix(shift):
    m=np.eye(3);m[:2,2]=shift;return m


def combine(frames, shifts, ids):
    total=np.zeros(frames.shape[1:]);weight=total.copy()
    for i in ids:
        a,w=resample_frame(frames[i],matrix(shifts[i]),total.shape,(0,0));total+=a;weight+=w
    return np.divide(total,weight,out=np.full_like(total,np.nan),where=weight>1e-8)


def template_shift(frame, template, radius=18):
    """Independent coarse linear correlation + mask-aware local image fit."""
    bg=np.nanmedian(frame);tb=np.nanmedian(template)
    a=np.where(np.isfinite(frame),frame-bg,0.)
    b=np.where(np.isfinite(template),template-tb,0.)
    coarse,_=match_translation(a,b,0.,0.,.1);initial=coarse[:2,2]
    h,w=frame.shape;cx=(w-1)/2;cy=(h-1)/2
    yy,xx=np.indices(frame.shape,dtype=float)
    use=(np.abs(xx-cx)<=radius)&(np.abs(yy-cy)<=radius)&np.isfinite(template)
    # Fixed support throughout the +/-2-pixel refinement. Exclude every pixel
    # whose interpolation stencil could intersect a moving detector defect.
    danger=maximum_filter((~np.isfinite(frame)).astype(float),size=9,mode='constant',cval=1)
    use &= map_coordinates(danger,[yy-initial[1],xx-initial[0]],order=0,mode='constant',cval=1)<.5
    use &= (xx-initial[0]>3)&(xx-initial[0]<w-4)&(yy-initial[1]>3)&(yy-initial[1]<h-4)
    xx,yy=xx[use],yy[use];scale=np.max(b)
    if len(xx)<50 or scale<=0:raise ValueError('Insufficient fitting support')
    target=b[use]/scale;a/=scale
    def residual(p):
        return p[2]*map_coordinates(a,[yy-p[1],xx-p[0]],order=1,mode='constant')+p[3]-target
    fit=least_squares(residual,[*initial,1,0],bounds=([*(initial-2),.15,-.3],[*(initial+2),6,.3]),loss='soft_l1',f_scale=.03,max_nfev=100)
    if not fit.success or np.max(np.abs(fit.x[:2]-initial))>1.98:raise ValueError('Unconverged template refinement')
    return fit.x[:2]


def shifts_for(frames, peak, quality, ref, radius=18):
    train=np.arange(len(frames))[::2]
    training=sorted([i for i in train if np.isfinite(peak[i]).all()],key=lambda i:-quality[i])[:10]
    if ref not in train:raise ValueError('Reference must be a training frame')
    refs={'pair_single':frames[ref], 'pair_multi':combine(frames,peak,training)}
    result={'peak':peak};timing={};failures={}
    for name,template in refs.items():
        t=time.perf_counter();s=np.full_like(peak,np.nan);errors=[]
        for i,frame in enumerate(frames):
            try:s[i]=template_shift(frame,template,radius)
            except ValueError as exc:errors.append({'frame':i,'reason':str(exc)})
        result[name]=s;timing[name]=time.perf_counter()-t;failures[name]=errors
    return result,timing,failures,training


def scatter(d):
    centred=d-np.median(d,axis=0);r=np.linalg.norm(centred,axis=1)
    return dict(offset_xy=np.median(d,axis=0).tolist(),rms=float(np.sqrt(np.mean(r*r))),median=float(np.median(r)),p95=float(np.percentile(r,95)),maximum=float(r.max()))


def fit_pair(image):
    """Shared elliptical Gaussian cores, fitted only for descriptive comparison."""
    h,w=image.shape;yy,xx=np.indices(image.shape,dtype=float);cx=(w-1)/2;cy=(h-1)/2
    use=(np.abs(xx-cx)<=12)&(np.abs(yy-cy)<=12)&np.isfinite(image)
    x,y=xx[use],yy[use];bg=np.nanmedian(image);scale=np.nanmax(image)-bg;z=(image[use]-bg)/scale
    def model(p):
        xa,ya,xb,yb,aa,ab,sx,sy,rho,c=p
        def g(xc,yc):
            dx=(x-xc)/sx;dy=(y-yc)/sy
            return np.exp(-.5/(1-rho*rho)*(dx*dx+dy*dy-2*rho*dx*dy))
        return aa*g(xa,ya)+ab*g(xb,yb)+c
    best=None
    # Multiple starts avoid making the chosen component orientation a constraint.
    for dx,dy in ((3,-4),(-3,4),(5,0),(0,5)):
        p=[cx-1,cy+1,cx-1+dx,cy+1+dy,1,.6,1.8,1.8,0,0]
        lo=[cx-9,cy-9,cx-9,cy-9,0,0,.7,.7,-.85,-.1]
        hi=[cx+9,cy+9,cx+9,cy+9,3,3,5,5,.85,.3]
        f=least_squares(lambda p:model(p)-z,p,bounds=(lo,hi),loss='soft_l1',f_scale=.025,max_nfev=150)
        if best is None or f.cost<best.cost:best=f
    p=best.x
    return dict(separation_px=float(np.hypot(p[2]-p[0],p[3]-p[1])),fwhm_px=float(2.35482*np.sqrt(p[6]*p[7])*(1-p[8]**2)**.25),secondary_primary_ratio=float(min(p[4:6])/max(p[4:6])),residual_rms=float(np.sqrt(np.mean((model(p)-z)**2))),success=bool(best.success))


def real_trials(base):
    rows=[];images=[]
    for folder in sorted(base.glob('GJ*')):
        m=json.loads((folder/'data/processing.json').read_text());tab=fits.getdata(folder/'data/ranking.fits')
        bad=fits.getdata(folder/'data/bad_pixels.fits').astype(bool)
        raw=fits.getdata(m['source']).astype(float);raw[:,bad]=np.nan
        # Pick highest-production-quality training frame and reset all relative
        # translations to it (a constant offset changes neither alignment nor blur).
        peak=np.asarray(tab['matrix'])[:,:2,2].copy();q=np.asarray(tab['quality'])
        train=np.arange(len(raw))[::2];ref=max(train,key=lambda i:q[i])
        centre=np.asarray(m['reference_xy'])-peak[ref];x,y=np.rint(centre).astype(int)
        frames=raw[:,y-36:y+37,x-36:x+37].copy();peak-=peak[ref].copy()
        methods,timing,failures,training=shifts_for(frames,peak,q,ref)
        test=np.arange(len(frames))[1::2];common=np.array([i for i in test if all(np.isfinite(s[i]).all() for s in methods.values())])
        ranked=sorted(common,key=lambda i:-q[i]);entry=dict(cube=folder.name,source=m['source'],source_sha256=hashlib.sha256(Path(m['source']).read_bytes()).hexdigest(),reference=ref,training=training,held_out=len(common),timing_seconds=timing,failures=failures,disagreement={},groups={})
        for method in METHODS[1:]:entry['disagreement'][method]=scatter(methods[method][common]-peak[common])
        for pct in (10,30,50,100):
            ids=ranked[:max(1,int(np.ceil(len(ranked)*pct/100)))];group={}
            for method in METHODS:
                # Fix arbitrary image position before comparing morphology.
                s=methods[method].copy();s-=np.median((s-peak)[common],axis=0)
                stack=combine(frames,s,ids);group[method]=fit_pair(stack)
                if pct==100:images.append((folder.name,method,stack))
            entry['groups'][str(pct)]=group
        rows.append(entry);print('REAL',folder.name,'disagreement',entry['disagreement'],'100%',entry['groups']['100'],flush=True)
    return rows,images


def simulated(case, binary=True, n=160, repeat=0):
    seed=9100+case+repeat*100;rng=np.random.default_rng(seed);noise_rng=np.random.default_rng(seed+10000);size=72
    yy,xx=np.indices((size*3,size*3),dtype=float);xx=(xx+.5)/3-.5;yy=(yy+.5)/3-.5
    separation,ratio=[(5.2,.6),(4.5,.95),(6.,.15)][case]
    direction=np.array([.6,-.8])*separation
    shifts=rng.uniform(-2.2,2.2,(n,2));frames=[]
    for i,shift in enumerate(shifts):
        sx=rng.uniform(*( (1.8,3.4) if case==0 else (1.3,2.4) ));sy=sx*rng.uniform(.85,1.15);angle=rng.uniform(0,np.pi)
        halo=rng.uniform(.12,.25);skew=rng.uniform(0,.08) if case else 0.
        sxoff,syoff=rng.normal(0,2,2)
        def psf(x,y):
            dx=xx-x;dy=yy-y;u=dx*np.cos(angle)+dy*np.sin(angle);v=-dx*np.sin(angle)+dy*np.cos(angle)
            g=np.exp(-.5*((u/sx)**2+(v/sy)**2))/(2*np.pi*sx*sy)
            h=np.exp(-.5*(dx*dx+dy*dy)/(4.5**2))/(2*np.pi*4.5**2)
            k=np.exp(-.5*((dx-sxoff)**2+(dy-syoff)**2)/(1.7**2))/(2*np.pi*1.7**2)
            return (1-halo-skew)*g+halo*h+skew*k
        xy=np.array([35.,36.])+shift
        photons=45000*rng.uniform(.9,1.1)
        scene=photons*psf(*xy)
        if binary:scene+=photons*ratio*psf(*(xy+direction))
        scene=scene.reshape(size,3,size,3).mean(axis=(1,3))+80
        frames.append(noise_rng.poisson(scene).astype(float)+noise_rng.normal(0,3,scene.shape))
    return np.stack(frames),shifts,separation,ratio


def simulation_trials(repeat=0):
    rows=[]
    for case in range(3):
      for binary in (True,False):
        frames,truth,sep,ratio=simulated(case,binary,repeat=repeat);config=AlignmentConfig(model='core')
        train=np.arange(len(frames))[::2];sample=train[np.linspace(0,len(train)-1,32).astype(int)]
        _,offset,_=_reference(frames[sample],config);ref=int(sample[offset])
        t=time.perf_counter();aligned=_align_frames(frames,np.arange(len(frames)),ref,config,[None]*len(frames));peak_time=time.perf_counter()-t
        peak=np.array([d.matrix[:2,2] if d.accepted else [np.nan,np.nan] for d in aligned.diagnostics]);quality=np.array([d.quality for d in aligned.diagnostics])
        methods,timing,failures,training=shifts_for(frames,peak,quality,ref)
        truth_shift=truth[ref]-truth
        test=np.arange(len(frames))[1::2];common=np.array([i for i in test if all(np.isfinite(s[i]).all() for s in methods.values())]);ranked=sorted(common,key=lambda i:-quality[i])
        row=dict(case=case,repeat=repeat,seed=9100+case+repeat*100,binary=binary,separation=sep,ratio=ratio,reference=ref,held_out=len(common),total_held_out=len(test),peak_rejected=sum(not d.accepted for d in aligned.diagnostics),timing_seconds=dict(peak=peak_time,**timing),failures=failures,metrics={})
        for method,s in methods.items():
            error=s[common]-truth_shift[common];metrics=scatter(error)
            corrected=s-np.median(error,axis=0)
            ids=ranked[:max(1,int(np.ceil(.5*len(ranked))))]
            oracle=combine(frames,truth_shift,ids);measured=combine(frames,corrected,ids)
            sl=np.s_[22:51,22:51];a=oracle[sl];b=measured[sl]
            metrics['stack_nrmse_vs_oracle']=float(np.sqrt(np.nanmean((a-b)**2))/np.sqrt(np.nanmean((a-80)**2)))
            metrics['errors_above_half_separation']=int(np.sum(np.linalg.norm(error-np.median(error,axis=0),axis=1)>sep/2))
            row['metrics'][method]=metrics
        rows.append(row);print('SIM',case,'binary',binary,'heldout',len(common),'metrics',row['metrics'],flush=True)
    return rows


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--baseline-dir',type=Path);args=parser.parse_args()
    t=time.perf_counter()
    if args.baseline_dir is None:
        from pastrastack import stack
        args.baseline_dir=Path(tempfile.mkdtemp(prefix='gj2060-binary-audit-'))
        for path in sorted((OUT.parents[1]/'Test_files/GJ2060_AB/2012-11-25/science').glob('*.fits')):
            stack(path,output_dir=args.baseline_dir/path.stem,method='mean',verbose=False,groups=[])
    real,images=real_trials(args.baseline_dir);sim=[]
    for repeat in range(3):sim.extend(simulation_trials(repeat))
    report=dict(real=real,simulations=sim,total_seconds=time.perf_counter()-t,notes=['No production changes','Odd frames held out from reference construction','Identical accepted frames/ranking and bilinear resampling across compared methods','Real-data widths/separations use a descriptive Gaussian model, not ground truth','Remove constant offsets before shift scatter or morphology comparisons'])
    (OUT/'close-binary-alignment-report.json').write_text(json.dumps(report,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else v)+'\n')
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(4,3,figsize=(10,12))
    for ax,(name,method,image) in zip(axes.ravel(),images):
        cut=image[23:50,23:50];lo=np.nanmedian(image);hi=np.nanpercentile(cut,99.5)
        # Same scale for all three versions of each cube.
        if method=='peak':row_limits=(lo,hi)
        ax.imshow(cut,origin='lower',cmap='gray',vmin=row_limits[0],vmax=row_limits[1],interpolation='nearest')
        ax.set_title(name+' / '+method);ax.set_xticks([]);ax.set_yticks([])
    fig.suptitle('GJ 2060: same 50 held-out exposures per cube; matched display limits')
    fig.tight_layout();fig.savefig(OUT/'close-binary-alignment-comparison.png',dpi=150)
    print('Finished in',round(time.perf_counter()-t,1),'seconds',flush=True)

if __name__=='__main__':main()
