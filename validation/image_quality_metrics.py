"""Fixed-aperture, fixed-feature and detrended-background comparison metrics."""
import numpy as np
from scipy.optimize import least_squares


def gaussian_fit(data,xx,yy,initial,background,noise,radius=7):
    valid=np.isfinite(data)&(abs(xx-initial[0])<=radius)&(abs(yy-initial[1])<=radius)
    x,y,z=xx[valid],yy[valid],data[valid]
    amp=max(float(z.max()-background),1.)
    p0=[amp,initial[0],initial[1],np.log(2.),np.log(2.),0.,background]
    lo=[0.,initial[0]-2,initial[1]-2,np.log(.6),np.log(.6),-.8,background-5*max(noise,1.)]
    hi=[amp*5+10,initial[0]+2,initial[1]+2,np.log(6.),np.log(6.),.8,background+5*max(noise,1.)]
    def residual(p):
        a,cx,cy,ls1,ls2,rho,bg=p;s1,s2=np.exp(ls1),np.exp(ls2)
        # Center-sampled Gaussian diagnostic; atmospheric PSFs are not assumed exactly Gaussian.
        dx=(x-cx)/s1;dy=(y-cy)/s2
        model=a*np.exp(-.5*(dx*dx+dy*dy-2*rho*dx*dy)/(1-rho*rho))+bg
        return model-z
    result=least_squares(residual,p0,bounds=(lo,hi),max_nfev=60,ftol=1e-7,xtol=1e-7,gtol=1e-7)
    if not result.success or not np.isfinite(result.x).all():raise ValueError('Gaussian fit did not converge')
    a,cx,cy,ls1,ls2,rho,bg=result.x;s1,s2=np.exp(ls1),np.exp(ls2)
    eigen=np.linalg.eigvalsh([[s1*s1,rho*s1*s2],[rho*s1*s2,s2*s2]])
    return dict(x=float(cx),y=float(cy),peak=float(a),background=float(bg),
                major_fwhm=float(2.354820045*np.sqrt(eigen[1])),minor_fwhm=float(2.354820045*np.sqrt(eigen[0])),
                ellipticity=float(1-np.sqrt(eigen[0]/eigen[1])))


def star_metrics(data,xx,yy,anchor,scale):
    distance=np.hypot(xx-anchor[0],yy-anchor[1]);finite=np.isfinite(data)
    bg=float(np.median(data[finite&(distance>=10)&(distance<=12)]))
    mask=finite&(distance<=7);weights=np.maximum(data[mask]-bg,0.)
    centre=np.array([(xx[mask]*weights).sum(),(yy[mask]*weights).sum()])/weights.sum()
    dx,dy=xx[mask]-centre[0],yy[mask]-centre[1]
    cov=np.array([[(weights*dx*dx).sum(),(weights*dx*dy).sum()],[(weights*dx*dy).sum(),(weights*dy*dy).sum()]])/weights.sum()
    eigen=np.linalg.eigvalsh(cov)
    result=dict(moment_fwhm=float(2.354820045*np.sqrt(eigen.mean())),
                moment_ellipticity=float(1-np.sqrt(eigen[0]/eigen[1])),
                peak=float(np.max(data[mask])-bg),
                aperture_flux_7=float(np.sum(data[mask]-bg)*scale**2),
                centre=centre.tolist())
    try:result['gaussian']=gaussian_fit(data,xx,yy,centre,bg,max(np.std(data[finite&(distance>=10)&(distance<=12)]),.1))
    except ValueError:result['gaussian']=None
    return result


def feature_masks(name,x,y):
    if name=='original':
        r=np.hypot(x-82,y-76);d=abs(y-(48+3*np.sin((x-43)/4)))
        return {'ring':((abs(r-9)<1.2)&(y>72),(abs(r-9)>3)&(abs(r-9)<5)&(y>72)),
                'filament':((d<1.1)&(x>44)&(x<78),(d>2.5)&(d<4)&(x>44)&(x<78))}
    if name=='double_galaxy':
        dx,dy=x-56,y-65;u,v=.8*dx+.6*dy,-.6*dx+.8*dy
        r=np.hypot(u,v/.55);theta=np.arctan2(v/.55,u);phase=np.cos(2*theta-.45*r)
        d=abs(y-(71+.18*(x-63)**2/10))
        return {'spiral_arms':((r>10)&(r<22)&(phase>.7),(r>10)&(r<22)&(phase<-.7)),
                'bridge':((x>63)&(x<80)&(d<1.2),(x>63)&(x<80)&(d>3)&(d<5))}
    r=np.hypot((x-61)/1.1,(y-65)/.8);d=abs(y-(48+8*np.sin((x-38)/10)))
    return {'ring':(abs(r-19)<1.4,(abs(r-19)>4)&(abs(r-19)<6)),
            'filament':((x>40)&(x<90)&(d<1.2),(x>40)&(x<90)&(d>3)&(d<5))}


def background_metrics(data,x,y,scale):
    # Identical physical sky patches, with a fitted plane removed per patch.
    # This measures background texture, including any residual faint signal.
    residual=np.full_like(data,np.nan)
    for cx,cy in ((14,64),(114,64),(64,14),(64,114)):
        valid=(abs(x-cx)<6)&(abs(y-cy)<6)&np.isfinite(data)
        design=np.column_stack([np.ones(valid.sum()),x[valid]-cx,y[valid]-cy])
        plane=design@np.linalg.lstsq(design,data[valid],rcond=None)[0]
        residual[valid]=data[valid]-plane
    valid=np.isfinite(residual);r=residual[valid]
    output={'rms':float(np.sqrt(np.mean(r*r))),'pixels':int(valid.sum()),'autocorrelation':{}}
    for native_lag in (1,2,3):
        k=max(1,round(native_lag/scale));values=[]
        for a,b in ((residual[:,k:],residual[:,:-k]),(residual[k:,:],residual[:-k,:])):
            mask=np.isfinite(a)&np.isfinite(b)
            values.append(float(np.corrcoef(a[mask],b[mask])[0,1]))
        output['autocorrelation'][str(native_lag)]=float(np.mean(values))
    return output


def measure(data,origin,scale,anchors,name):
    data=np.asarray(data,float)/scale**2
    yy,xx=np.indices(data.shape);xx=xx*scale+origin[0];yy=yy*scale+origin[1]
    background=background_metrics(data,xx,yy,scale)
    features={}
    for label,(on,off) in feature_masks(name,xx,yy).items():
        on&=np.isfinite(data);off&=np.isfinite(data)
        contrast=float(data[on].mean()-data[off].mean())
        features[label]={'contrast':contrast,'contrast_to_background_rms':contrast/background['rms']}
    return {'stars':[star_metrics(data,xx,yy,a,scale) for a in anchors],
            'features':features,'background':background}
