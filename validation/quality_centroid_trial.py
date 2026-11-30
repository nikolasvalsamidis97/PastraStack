"""Measure local image quality and compare predeclared centroid alternatives.

Validation only: source detection, frame selections and production code stay
fixed. Truth is used for assessment and removal of a common coordinate gauge.
"""
import argparse
from pathlib import Path
from time import perf_counter
import json
import numpy as np
from astropy.io import fits
from pastrastack import StackResult
from pastrastack.detection import detect_stars,StarCatalog
from pastrastack.alignment import _selected_catalog
from pastrastack.registration import match_rigid
from pastrastack.resampling import resample_frame,output_canvas
from pastrastack.drizzling import drizzle_frame
from multiframe_reference_trial import config_for,coordinate_score,paired_improvement_ci
from image_quality_metrics import measure,gaussian_fit

METHODS=('signed_5','signed_8','gaussian')
CRITERIA={'minimum_alignment_rms_improvement_fraction':.10,
          'minimum_stack_error_improvement_fraction':.05,
          'minimum_accepted_fraction':.90,'no_extra_rejections':True,
          'require_all_three_scenes':True}


def refine_catalog(frame,catalog,method):
    positions=[];fluxes=[];failures=0
    for initial,flux in zip(catalog.xy,catalog.flux):
        cx,cy=np.rint(initial).astype(int);radius=8 if method=='signed_8' else (7 if method=='gaussian' else 5)
        if min(cx,cy,frame.shape[1]-1-cx,frame.shape[0]-1-cy)<radius:
            failures+=1;continue
        data=frame[cy-radius:cy+radius+1,cx-radius:cx+radius+1]
        yy,xx=np.mgrid[cy-radius:cy+radius+1,cx-radius:cx+radius+1]
        try:
            if method=='gaussian':
                fitted=gaussian_fit(data,xx,yy,initial,catalog.background,catalog.noise,radius)
                position=np.array([fitted['x'],fitted['y']])
            else:
                weights=np.where(np.isfinite(data),data-catalog.background,0.)
                if weights.sum()<=0:raise ValueError('Non-positive aperture signal')
                position=np.array([(xx*weights).sum(),(yy*weights).sum()])/weights.sum()
            if not np.isfinite(position).all() or np.linalg.norm(position-initial)>2:
                raise ValueError('Unreliable centroid refinement')
        except (ValueError,RuntimeError):
            failures+=1;continue
        positions.append(position);fluxes.append(flux)
    return StarCatalog(np.asarray(positions).reshape(-1,2),np.asarray(fluxes),catalog.background,catalog.noise),failures


def centroid_position_score(catalogs,truth,anchors):
    errors=[];missing=0
    for i in range(100,len(catalogs)):
        expected=anchors@truth[i,:2,:2].T+truth[i,:2,2]
        catalog=catalogs[i]
        for position in expected:
            if not len(catalog):missing+=1;continue
            distances=np.linalg.norm(catalog.xy-position,axis=1)
            index=int(distances.argmin())
            if distances[index]>3:missing+=1;continue
            errors.append(catalog.xy[index]-position)
    errors=np.asarray(errors)
    bias=errors.mean(axis=0)
    return {'heldout_star_measurements':len(errors),'missing':missing,
            'rms_pixels':float(np.sqrt(np.mean(np.sum(errors**2,axis=1)))),
            'bias_xy':bias.tolist(),
            'scatter_rms_pixels':float(np.sqrt(np.mean(np.sum((errors-bias)**2,axis=1))))}


def local_metrics(trial):
    result={}
    report=json.loads((trial/'report.json').read_text())
    for name,scene in report['scenes'].items():
        result[name]={}
        for method in ('mean','drizzle'):
            for group in ('all','lucky'):
                with fits.open(trial/name/(method+'_'+group+'.fits')) as f:
                    h=f[0].header;origin=(h['ORIGINX'],h['ORIGINY']);scale=h['OUTSCALE']
                    result[name][method+'_'+group]={label:measure(f[ext].data,origin,scale,scene['anchors'],name)
                        for label,ext in [('single',0),('multi','MULTI'),('exact','EXACT')]}
    return result


def trial_scene(name,trial,original,output):
    scene=json.loads((trial/name/'report.json').read_text());anchors=np.asarray(scene['anchors']);config=config_for(anchors)
    data_root=original if name=='original' else trial/name/'input'
    baseline_dir=original/'atmosphere/mean' if name=='original' else trial/name/'baseline_mean'
    started=perf_counter()
    data=fits.getdata(data_root/'atmosphere/exposures.fits',memmap=False).astype(float)
    flat=fits.getdata(data_root/'detector_masters/flat.fits').astype(float);flat/=np.median(flat)
    data=(data-fits.getdata(data_root/'detector_masters/bias.fits'))/flat
    data[:,fits.getdata(data_root/'detector_masters/bad_pixels.fits').astype(bool)]=np.nan
    load_time=perf_counter()-started
    with StackResult.open(baseline_dir,verbose=False) as r:
        baseline={int(row['frame_index']):np.asarray(row['matrix']).reshape(3,3) for row in r.diagnostics if row['accepted']}
        lucky=set(map(int,r.lucky_image.frame_indices));ranked=r.ranked_indices.copy()
    truth=np.load(data_root/'known_movements.npz')['atmosphere']
    started=perf_counter();catalogs=[detect_stars(frame,config.detection) for frame in data];detect_time=perf_counter()-started
    baseline_centroids=centroid_position_score(catalogs,truth,anchors)
    poses={'baseline':baseline};results={};catalog_failures={};timings={'load_and_calibrate':load_time,'detect_all_sources':detect_time}
    for method in METHODS:
        started=perf_counter();refined=[];failures=0
        for i,(frame,catalog) in enumerate(zip(data,catalogs)):
            new,failed=refine_catalog(frame,catalog,method);refined.append(new);failures+=failed
            if i%250==0:print(name,method,'centroids',i+1,flush=True)
        timings[method+'_refine']=perf_counter()-started
        reference=_selected_catalog(refined[0],config)
        current={};rejected={};started=perf_counter()
        for i,moving in enumerate(refined):
            try:
                matrix,_,_,_=match_rigid(moving,reference,min_matches=config.min_matches,tolerance=config.match_tolerance,
                    max_rms=config.max_rms,max_rotation=config.max_rotation_deg)
                current[i]=matrix
            except ValueError as e:rejected[i]=str(e)
        timings[method+'_match']=perf_counter()-started
        poses[method]=current;catalog_failures[method]=failures
        results[method]={'accepted':len(current),'rejected':rejected,'refinement_source_failures':failures,
                         'centroid_positions':centroid_position_score(refined,truth,anchors)}
    common=sorted(set.intersection(*(set(p) for p in poses.values())))
    calibration_ids=[i for i in common if i<100];heldout=[i for i in common if i>=100]
    gauges={};mse={}
    for name_variant,matrices in poses.items():
        gauge,_=coordinate_score(matrices,truth,anchors,calibration_ids)
        # Use first 100 exposures only to fix the nuisance coordinate system.
        positions=np.array([anchors@(gauge@matrices[i]@truth[i])[:2,:2].T+(gauge@matrices[i]@truth[i])[:2,2] for i in heldout])
        residual=positions-anchors
        mse[name_variant]=np.mean(np.sum(residual**2,axis=2),axis=1);gauges[name_variant]=gauge
        if name_variant!='baseline':
            results[name_variant]['heldout_rms_pixels']=float(np.sqrt(mse[name_variant].mean()))
            results[name_variant]['alignment_improvement_fraction']=1-np.sqrt(mse[name_variant].mean()/mse['baseline'].mean())
            results[name_variant]['paired_95ci']=paired_improvement_ci(mse['baseline'],mse[name_variant],scene['seed'])
    folder=output/name;folder.mkdir()
    matrix_sets={v:{i:gauges[v]@p[i] for i in common} for v,p in poses.items()}
    matrix_sets['exact']={i:np.linalg.inv(truth[i]) for i in common}
    groups={'all':set(common),'lucky':set(common)&lucky};stack_metrics={}
    for method,scale in [('mean',1.),('drizzle',.5)]:
        shape,origin=output_canvas(data.shape[1:],[m for p in matrix_sets.values() for m in p.values()],scale)
        totals={(g,v):[np.zeros(shape),np.zeros(shape)] for g in groups for v in matrix_sets}
        started=perf_counter()
        for j,i in enumerate(common):
            for variant,matrices in matrix_sets.items():
                if method=='mean':n,w=resample_frame(data[i],matrices[i],shape,origin)
                else:n,w=drizzle_frame(data[i],matrices[i],shape,origin,.5,.8)
                for group,ids in groups.items():
                    if i in ids:totals[group,variant][0]+=n;totals[group,variant][1]+=w
            if j%250==0:print(name,method,'five-way stacks',j+1,flush=True)
        timings[method+'_five_way_resampling']=perf_counter()-started
        y,x=np.indices(shape);x=x*scale+origin[0];y=y*scale+origin[1]
        for group,ids in groups.items():
            images={v:np.divide(totals[group,v][0],totals[group,v][1],out=np.full(shape,np.nan),where=totals[group,v][1]>1e-8) for v in matrix_sets}
            valid=(x>=12)&(x<=115)&(y>=12)&(y<=115)
            for a in images.values():valid&=np.isfinite(a)
            l2={v:float(np.linalg.norm((a-images['exact'])[valid])/np.linalg.norm(images['exact'][valid])) for v,a in images.items() if v!='exact'}
            key=method+'_'+group
            stack_metrics[key]={'relative_l2':l2,'quality':{v:measure(a,origin,scale,anchors,name) for v,a in images.items()},'frames':len(ids)}
            h=fits.Header({'ORIGINX':origin[0],'ORIGINY':origin[1],'OUTSCALE':scale,'NCOMBINE':len(ids)})
            fits.HDUList([fits.PrimaryHDU(images['baseline'],h)]+[fits.ImageHDU(a,name=v.upper()) for v,a in images.items() if v!='baseline']).writeto(folder/(key+'.fits'))
    result={'scene':name,'baseline_centroid_positions':baseline_centroids,'baseline_accepted':len(baseline),'common_frames':len(common),'heldout_count':len(heldout),
            'baseline_heldout_rms_pixels':float(np.sqrt(mse['baseline'].mean())),
            'methods':results,'stacks':stack_metrics,'timings_seconds':timings}
    for method,m in results.items():
        improvements={key:1-v['relative_l2'][method]/v['relative_l2']['baseline'] for key,v in stack_metrics.items()}
        m['stack_error_improvement_fractions']=improvements
        m['considerable_improvement']=bool(m['alignment_improvement_fraction']>=CRITERIA['minimum_alignment_rms_improvement_fraction']
            and m['paired_95ci'][0]>0 and len(poses[method])>=len(baseline)
            and all(v>=CRITERIA['minimum_stack_error_improvement_fraction'] for v in improvements.values()))
    np.savez_compressed(folder/'transforms.npz',ids=common,**{v:np.array([p[i] for i in common]) for v,p in matrix_sets.items()},
                        heldout_ids=heldout,**{v+'_mse':a for v,a in mse.items()})
    (folder/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(name,'RMS baseline',result['baseline_heldout_rms_pixels'],[(k,m['heldout_rms_pixels']) for k,m in results.items()],flush=True)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--trial',type=Path,required=True);p.add_argument('--original',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();root=args.output.resolve();root.mkdir(parents=True,exist_ok=False)
    (root/'criteria.json').write_text(json.dumps(CRITERIA,indent=2)+'\n')
    metrics=local_metrics(args.trial)
    (root/'reference_local_metrics.json').write_text(json.dumps(metrics,indent=2)+'\n')
    report={'criteria':CRITERIA,'scenes':{}}
    for name in ('original','double_galaxy','ring_filament'):
        report['scenes'][name]=trial_scene(name,args.trial,args.original,root)
        (root/'centroid_report.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
