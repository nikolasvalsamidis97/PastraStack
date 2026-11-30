"""Controlled three-scene experiment for a coadded alignment reference.

The candidate uses only measured images/qualities. Synthetic motions enter
scoring and matched-grid diagnostic reconstructions, never reference building.
Production alignment is left unchanged unless the predeclared gates pass.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
from pathlib import Path
import json
import importlib.metadata
import numpy as np
from astropy.io import fits
from pastrastack import AlignmentConfig, CoreConfig, DetectionConfig, ProcessingConfig, StackResult, stack
from pastrastack.alignment import _selected_catalog
from pastrastack.detection import detect_stars
from pastrastack.registration import match_rigid, rigid_fit, transform_points
from pastrastack.resampling import resample_frame, output_canvas
from pastrastack.drizzling import drizzle_frame
from photon_reconstruction import generate, scene_density, ANCHORS

GATES = dict(min_alignment_rms_improvement_fraction=.01, require_positive_paired_95ci=True,
             maximum_stack_error_regression_fraction=.01, minimum_accepted_fraction=.90,
             require_no_extra_rejections=True, reference_frames=32)
SCENES = ('original', 'double_galaxy', 'ring_filament')


def new_scene(name):
    y,x=np.indices((512,512),dtype=float); x,y=(x+.5)/4-.5,(y+.5)/4-.5
    if name=='original':
        return scene_density(),ANCHORS.copy()
    if name=='double_galaxy':
        anchors=np.array([[22.5,28.4],[96.8,35.2],[38.7,105.1],[108.2,94.6]])
        fluxes=(6200,4600,3600,3300); widths=(1.2,1.55,1.35,1.5)
        dx,dy=x-56,y-65
        u,v=.8*dx+.6*dy,-.6*dx+.8*dy
        radius=np.hypot(u,v/.55); theta=np.arctan2(v/.55,u)
        data=6*np.exp(-radius**2/(2*15**2))
        data+=12*np.exp(-radius**2/(2*15**2))*(.5+.5*np.cos(2*theta-.45*radius))**5
        data+=9*np.exp(-.5*(((x-82)/7)**2+((y-77)/11)**2))
        data+=5*np.exp(-.5*((y-(71+.18*(x-63)**2/10))/1.2)**2)*((x>61)&(x<82))
        faint=((44,43,200),(81,52,170),(52,95,140))
    else:
        anchors=np.array([[25.4,24.7],[103.2,27.8],[21.7,99.2],[99.8,106.1]])
        fluxes=(4800,5900,3300,4100); widths=(1.5,1.2,1.6,1.3)
        rad=np.hypot((x-61)/1.1,(y-65)/.8)
        data=12*np.exp(-.5*((rad-19)/1.1)**2)
        data+=4*np.exp(-.5*(rad/22)**2)
        data+=10*np.exp(-.5*((y-(48+8*np.sin((x-38)/10)))/.9)**2)*((x>35)&(x<94))
        data+=6*np.exp(-.5*((x-(51+4*np.cos((y-57)/5)))/1.1)**2)*((y>57)&(y<91))
        faint=((40,40,260),(90,89,180),(83,48,150),(49,91,120))
    for (cx,cy),flux,width in zip(anchors,fluxes,widths):
        data+=flux/(2*np.pi*width**2)*np.exp(-((x-cx)**2+(y-cy)**2)/(2*width**2))
    for cx,cy,flux in faint:
        data+=flux/(2*np.pi*1.3**2)*np.exp(-((x-cx)**2+(y-cy)**2)/(2*1.3**2))
    data[(x<12)|(x>115)|(y<12)|(y>115)]=0
    return data,anchors


def config_for(anchors):
    return AlignmentConfig(model='rigid',min_matches=3,max_rotation_deg=6,
        detection=DetectionConfig(smoothing_sigma=1.,threshold_sigma=5.,min_separation=10,centroid_radius=5,max_stars=6),
        core=CoreConfig(aperture_radius=8,reference_xy=tuple(anchors[0])),
        reference_anchors=tuple(map(tuple,anchors)))


def coadded_reference(frames, poses, ranked, count=32):
    ids=np.asarray(ranked[:min(count,len(ranked))],int)
    total=np.zeros(frames.shape[1:]); weight=np.zeros_like(total)
    for i in ids:
        numerator,valid=resample_frame(frames[i],poses[int(i)],total.shape,(0,0))
        total+=numerator; weight+=valid
    image=np.divide(total,weight,out=np.full_like(total,np.nan),where=weight>1e-8)
    return image,ids


def coordinate_score(poses,truth,anchors,ids):
    positions=np.array([transform_points(anchors,poses[int(i)]@truth[int(i)]) for i in ids])
    # A fixed rigid change in output coordinates is not increased sharpness.
    gauge=rigid_fit(positions.mean(axis=0),anchors)
    residual=transform_points(positions,gauge)-anchors
    mse=np.mean(np.sum(residual**2,axis=2),axis=1)
    return gauge,mse


def paired_improvement_ci(before,after,seed):
    rng=np.random.default_rng(seed)
    indices=rng.integers(0,len(before),(2000,len(before)))
    ratios=1-np.sqrt(after[indices].mean(axis=1)/before[indices].mean(axis=1))
    return np.percentile(ratios,[2.5,97.5]).tolist()


def compare_stacks(frames,baseline,candidate,truth,gauges,selections,folder):
    common=sorted(set(baseline)&set(candidate))
    matrices={name:{i:gauges[name]@poses[i] for i in common}
              for name,poses in [('single',baseline),('multi',candidate)]}
    matrices['exact']={i:np.linalg.inv(truth[i]) for i in common}
    metrics={}
    for method,scale in [('mean',1.),('drizzle',.5)]:
        shape,origin=output_canvas(frames.shape[1:],list(matrices['single'].values())+
                                  list(matrices['multi'].values())+list(matrices['exact'].values()),scale)
        totals={(s,v):[np.zeros(shape),np.zeros(shape)] for s in selections for v in matrices}
        for k,i in enumerate(common):
            for variant,poses in matrices.items():
                if method=='mean':
                    n,w=resample_frame(frames[i],poses[i],shape,origin)
                else:
                    n,w=drizzle_frame(frames[i],poses[i],shape,origin,.5,.8)
                for selection,ids in selections.items():
                    if i in ids:
                        totals[selection,variant][0]+=n;totals[selection,variant][1]+=w
            if k%250==0: print(f'  {method} comparisons {k+1}/{len(common)}',flush=True)
        yy,xx=np.indices(shape);xx=xx*scale+origin[0];yy=yy*scale+origin[1]
        for selection,ids in selections.items():
            data={v:np.divide(totals[selection,v][0],totals[selection,v][1],
                             out=np.full(shape,np.nan),where=totals[selection,v][1]>1e-8) for v in matrices}
            valid=(xx>=12)&(xx<=115)&(yy>=12)&(yy<=115)
            for value in data.values():valid&=np.isfinite(value)
            err={v:float(np.linalg.norm((data[v]-data['exact'])[valid])/np.linalg.norm(data['exact'][valid])) for v in ('single','multi')}
            err['relative_improvement']=1-err['multi']/err['single']
            err['selection_count']=len(ids)
            metrics[method+'_'+selection]=err
            header=fits.Header({'ORIGINX':origin[0],'ORIGINY':origin[1],'OUTSCALE':scale,'NCOMBINE':len(ids)})
            fits.HDUList([fits.PrimaryHDU(data['single'],header),fits.ImageHDU(data['multi'],name='MULTI'),
                          fits.ImageHDU(data['exact'],name='EXACT'),fits.ImageHDU(valid.astype('u1'),name='COMPARE_MASK')]).writeto(folder/(method+'_'+selection+'.fits'))
    return metrics


def run_scene(name,root,original,frames,seed):
    folder=root/name;folder.mkdir()
    density,anchors=new_scene(name)
    config=config_for(anchors)
    if name=='original':
        data_root=original
        baseline_dir=original/'atmosphere/mean'
        original_report=json.loads((original/'report.json').read_text())
        assert original_report['frames']==frames
        seed=original_report['seed']
    else:
        data_root=folder/'input';data_root.mkdir()
        generator=generate(data_root,frames,seed,['atmosphere'],photon_scale=.65,
                           atmosphere_profile='moderate',density=density,anchor_positions=anchors)
        (data_root/'generation.json').write_text(json.dumps(generator,indent=2)+'\n')
        baseline_dir=folder/'baseline_mean'
        cal={k:data_root/'detector_masters'/(k+'.fits') for k in ('bias','flat','bad_pixels')}
        with stack(data_root/'atmosphere/exposures.fits',output_dir=baseline_dir,method='mean',
                   reference_index=0,config=config,processing=ProcessingConfig(bad_pixels=False,clip_sigma=None,bayer='none'),
                   calibration=cal,verbose=False):pass
    with StackResult.open(baseline_dir,verbose=False) as baseline_result:
        baseline={int(row['frame_index']):np.asarray(row['matrix']).reshape(3,3) for row in baseline_result.diagnostics if row['accepted']}
        ranked=baseline_result.ranked_indices.copy(); lucky=set(map(int,baseline_result.lucky_image.frame_indices))
    raw=fits.getdata(data_root/'atmosphere/exposures.fits',memmap=False).astype(float)
    bias=fits.getdata(data_root/'detector_masters/bias.fits').astype(float)
    flat=fits.getdata(data_root/'detector_masters/flat.fits').astype(float);flat/=np.median(flat)
    prepared=(raw-bias)/flat;del raw
    prepared[:,fits.getdata(data_root/'detector_masters/bad_pixels.fits').astype(bool)]=np.nan
    truth=np.load(data_root/'known_movements.npz')['atmosphere']
    template,template_ids=coadded_reference(prepared,baseline,ranked,GATES['reference_frames'])
    fits.writeto(folder/'reference_single.fits',prepared[0])
    fits.writeto(folder/'reference_multi.fits',template)
    fits.writeto(folder/'truth.fits',fits.getdata(data_root/'truth.fits')/frames)
    reference=_selected_catalog(detect_stars(template,config.detection),config)
    candidate={};rejected={}
    for i,frame in enumerate(prepared):
        try:
            matrix,_,_,_=match_rigid(detect_stars(frame,config.detection),reference,
                min_matches=config.min_matches,tolerance=config.match_tolerance,max_rms=config.max_rms,max_rotation=config.max_rotation_deg)
            candidate[i]=matrix
        except ValueError as e:rejected[i]=str(e)
        if i%250==0:print(f'{name}: candidate alignment {i+1}/{frames}',flush=True)
    common=set(baseline)&set(candidate)
    heldout=sorted(common-set(map(int,template_ids))-{0})
    gauges={};errors={}
    for label,poses in [('single',baseline),('multi',candidate)]:
        gauges[label],errors[label]=coordinate_score(poses,truth,anchors,heldout)
    summary=dict(scene=name,seed=seed,frames=frames,anchors=anchors.tolist(),config=asdict(config),
        baseline_accepted=len(baseline),candidate_accepted=len(candidate),candidate_rejections=rejected,
        single_reference_xy=_selected_catalog(detect_stars(prepared[0],config.detection),config).xy.tolist(),
        multi_reference_xy=reference.xy.tolist(),
        common_count=len(common),template_frame_indices=template_ids.tolist(),heldout_count=len(heldout),
        heldout_alignment_rms={k:float(np.sqrt(v.mean())) for k,v in errors.items()},
        paired_improvement_95ci=paired_improvement_ci(errors['single'],errors['multi'],seed),
        heldout_alignment_p95={k:float(np.percentile(np.sqrt(v),95)) for k,v in errors.items()},
        coordinate_corrections={k:v.tolist() for k,v in gauges.items()})
    summary['alignment_relative_improvement']=1-summary['heldout_alignment_rms']['multi']/summary['heldout_alignment_rms']['single']
    np.savez_compressed(folder/'alignment_comparison.npz',heldout_ids=heldout,
        single_mse=errors['single'],multi_mse=errors['multi'],single_ids=sorted(baseline),
        single=np.array([baseline[i] for i in sorted(baseline)]),multi_ids=sorted(candidate),
        multi=np.array([candidate[i] for i in sorted(candidate)]),known=truth)
    summary['stacks']=compare_stacks(prepared,baseline,candidate,truth,gauges,
                                    {'all':common,'lucky':common&lucky},folder)
    summary['gates']={
        'alignment_improves_at_least_one_percent':summary['alignment_relative_improvement']>=GATES['min_alignment_rms_improvement_fraction'],
        'positive_paired_95ci':summary['paired_improvement_95ci'][0]>0,
        'at_least_90_percent_accepted':len(candidate)/frames>=GATES['minimum_accepted_fraction'],
        'no_extra_rejections':set(baseline)<=set(candidate),
        'no_stack_error_regression_over_one_percent':all(m['relative_improvement']>=-GATES['maximum_stack_error_regression_fraction'] for m in summary['stacks'].values()),
        'all_frame_stack_error_improves_both_methods':all(summary['stacks'][m+'_all']['relative_improvement']>0 for m in ('mean','drizzle'))}
    summary['passed']=all(summary['gates'].values())
    (folder/'report.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(name,summary['heldout_alignment_rms'],summary['gates'],flush=True)
    return summary


def plots(root,show=False):
    import matplotlib
    if not show:matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm,TwoSlopeNorm
    from matplotlib.widgets import Button
    report=json.loads((root/'report.json').read_text())
    views=[(s,m,g) for s in report['scenes'] for m in ('mean','drizzle') for g in ('all','lucky')]
    figure=plt.figure(figsize=(16,9))
    def draw(index):
        for ax in list(figure.axes):
            if not getattr(ax,'_navigation',False):ax.remove()
        name,method,group=views[index];folder=root/name
        with fits.open(folder/(method+'_'+group+'.fits'),memmap=False) as f:
            single,multi,exact=f[0].data.copy(),f['MULTI'].data.copy(),f['EXACT'].data.copy();h=f[0].header
        scale=h['OUTSCALE'];origin=(h['ORIGINX'],h['ORIGINY'])
        extent=(origin[0]-scale/2,origin[0]+(single.shape[1]-.5)*scale,origin[1]-scale/2,origin[1]+(single.shape[0]-.5)*scale)
        sharp=fits.getdata(folder/'truth.fits');peak=float(sharp.max())
        panels=[('Original scene',sharp,False,None),('Single reference exposure',fits.getdata(folder/'reference_single.fits'),False,None),
            ('Reference from best 32 frames',fits.getdata(folder/'reference_multi.fits'),False,None),('Known-motion stack',exact/scale**2,False,extent),
            ('Single-reference stack',single/scale**2,False,extent),('Multi-reference stack',multi/scale**2,False,extent),
            ('Single − known motion',(single-exact)/scale**2,True,extent),('Multi − known motion',(multi-exact)/scale**2,True,extent)]
        for j,(title,data,residual,ext) in enumerate(panels):
            ax=figure.add_subplot(2,4,j+1)
            norm=TwoSlopeNorm(vmin=-peak*.02,vcenter=0,vmax=peak*.02) if residual else PowerNorm(.35,vmin=0,vmax=peak)
            im=ax.imshow(data,origin='lower',extent=ext,norm=norm,cmap='RdBu_r' if residual else 'gray')
            ax.set_title(title,fontsize=10);ax.set_xlim(8,119);ax.set_ylim(8,119)
            if residual:figure.colorbar(im,ax=ax,shrink=.7)
        figure.suptitle(f"{name.replace('_',' ').title()} | {method} | {group}: {h['NCOMBINE']} frames | common offsets removed for comparison")
        figure.subplots_adjust(left=.04,right=.98,bottom=.12,top=.9,wspace=.3,hspace=.15)
        figure.canvas.draw_idle()
    for i,(s,m,g) in enumerate(views):
        draw(i);figure.savefig(root/s/(m+'_'+g+'.png'),dpi=140)
    if show:
        index=[0];controls=[]
        def change(delta):index[0]=(index[0]+delta)%len(views);draw(index[0])
        for label,x,delta in [('Previous',.35,-1),('Next',.53,1)]:
            ax=figure.add_axes([x,.03,.12,.04]);ax._navigation=True
            button=Button(ax,label);button.on_clicked(lambda event,d=delta:change(d));controls.append(button)
        def blink_stacks(event):
            name,method,group=views[index[0]]
            folder=root/name
            with fits.open(folder/(method+'_'+group+'.fits'),memmap=False) as hdus:
                header=hdus[0].header
                scale=header['OUTSCALE']
                data=[hdus[0].data.copy()/scale**2,hdus['MULTI'].data.copy()/scale**2]
            origin=(header['ORIGINX'],header['ORIGINY'])
            extent=(origin[0]-scale/2,origin[0]+(data[0].shape[1]-.5)*scale,
                    origin[1]-scale/2,origin[1]+(data[0].shape[0]-.5)*scale)
            peak=float(fits.getdata(folder/'truth.fits').max())
            popup,ax=plt.subplots(figsize=(8,8))
            popup.subplots_adjust(bottom=.16,top=.88)
            popup.suptitle(f"{name.replace('_',' ').title()} | {method} | {group} | identical display settings")
            artist=ax.imshow(data[0],origin='lower',extent=extent,cmap='gray',
                             norm=PowerNorm(.35,vmin=0,vmax=peak),interpolation='nearest')
            ax.set_xlim(8,119);ax.set_ylim(8,119)
            title=ax.set_title('Single-reference stack')
            button_ax=popup.add_axes([.31,.045,.38,.055])
            toggle=Button(button_ax,'Switch single / multi')
            selected=[0]
            def switch(event):
                selected[0]=1-selected[0]
                artist.set_data(data[selected[0]])
                title.set_text(('Single-reference stack','Multi-reference stack')[selected[0]])
                popup.canvas.draw_idle()
            toggle.on_clicked(switch)
            popup._blink_button=toggle
            popup._blink_artist=artist
            popup.canvas.draw_idle()
            plt.show(block=False)
        blink_ax=figure.add_axes([.72,.03,.18,.04]);blink_ax._navigation=True
        blink_button=Button(blink_ax,'Blink stacks')
        blink_button.on_clicked(blink_stacks)
        figure._blink_button=blink_button
        figure._reference_controls=controls;draw(0);plt.show()
    else:plt.close(figure)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--original',type=Path)
    p.add_argument('--frames',type=int,default=1000);p.add_argument('--plot-only',action='store_true');p.add_argument('--show',action='store_true')
    args=p.parse_args(argv);root=args.output.resolve()
    if args.plot_only:plots(root,args.show);return
    if args.original is None:p.error('--original is required')
    root.mkdir(parents=True,exist_ok=False)
    report=dict(criteria=GATES,scenes={},decision='pending',
                versions={name:importlib.metadata.version(name) for name in ('pastrastack','numpy','scipy','astropy','drizzle')})
    (root/'criteria.json').write_text(json.dumps(report,indent=2)+'\n')
    for j,name in enumerate(SCENES):
        report['scenes'][name]=run_scene(name,root,args.original.resolve(),args.frames,20261130+j)
        (root/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    report['decision']='implement' if all(s['passed'] for s in report['scenes'].values()) else 'retain_single_reference'
    (root/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    plots(root,args.show)
    print('Decision:',report['decision'],flush=True)


if __name__=='__main__':main()
