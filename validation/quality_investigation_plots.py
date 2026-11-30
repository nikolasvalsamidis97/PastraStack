"""Saved-results viewer for the quality, centroid and performance investigation."""
import argparse,json
from pathlib import Path
import numpy as np
from astropy.io import fits


def show_results(root,show=False):
    import matplotlib
    if not show:matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm,TwoSlopeNorm
    from matplotlib.widgets import Button
    report=json.loads((root/'centroid_report.json').read_text())
    timing=json.loads((root/'combined_processing_times.json').read_text())
    scenes=list(report['scenes']);views=[None]+[(s,m,g) for s in scenes for m in ('mean','drizzle') for g in ('all','lucky')]
    fig=plt.figure(figsize=(15,9))
    def draw(index):
        for ax in list(fig.axes):
            if not getattr(ax,'_navigation',False):ax.remove()
        view=views[index]
        if view is None:
            ax=fig.add_subplot(2,2,1);x=np.arange(3);width=.19
            for j,(name,label) in enumerate([('baseline','Current'),('signed_5','Signed 5 px'),('signed_8','Signed 8 px'),('gaussian','Gaussian fit')]):
                values=[report['scenes'][s]['baseline_heldout_rms_pixels'] if name=='baseline' else report['scenes'][s]['methods'][name]['heldout_rms_pixels'] for s in scenes]
                ax.bar(x+(j-1.5)*width,values,width,label=label)
            ax.set_xticks(x,[s.replace('_',' ') for s in scenes]);ax.set_ylabel('Held-out alignment RMS [native pixels]');ax.legend(fontsize=8);ax.set_title('Alignment accuracy — lower is better')
            ax=fig.add_subplot(2,2,2);labels=[];before=[];after=[]
            for s in scenes:
                for m in ('mean','drizzle'):
                    t=timing['scenes'][s][m]
                    samples=t.get('repeat_samples',[])+[{'times':t['times']}]
                    before.append(np.median([v['times']['baseline']['seconds'] for v in samples]));after.append(np.median([v['times']['combined']['seconds'] for v in samples]));labels.append(s.replace('_',' ')+'\n'+m)
            x=np.arange(6);ax.bar(x-.18,before,.36,label='Current');ax.bar(x+.18,after,.36,label='Two optimizations')
            ax.set_xticks(x,labels,fontsize=7);ax.set_ylabel('Seconds per 1,000 exposures');ax.set_title('Measured full pipeline time');ax.legend(fontsize=8)
            ax=fig.add_subplot(2,2,3)
            for j,(variant,label) in enumerate([('baseline','Current'),('signed_8','Signed 8 px'),('gaussian','Gaussian fit')]):
                vals=[]
                for s in scenes:
                    errors=[]
                    for key,data in report['scenes'][s]['stacks'].items():
                        if not key.endswith('_all'):continue
                        for feature,v in data['quality'][variant]['features'].items():
                            exact=data['quality']['exact']['features'][feature]['contrast']
                            errors.append(abs(v['contrast']/exact-1)*100)
                    vals.append(np.median(errors))
                ax.bar(np.arange(3)+(j-1)*.24,vals,.24,label=label)
            ax.set_xticks(np.arange(3),[s.replace('_',' ') for s in scenes]);ax.set_ylabel('Median absolute feature contrast error [%]');ax.set_title('Fidelity to the known-motion image');ax.legend(fontsize=8)
            ax=fig.add_subplot(2,2,4);ax.axis('off')
            ax.text(0,1,'Main findings\n\n• Multi-frame reference: negligible local change.\n• Wider signed centroid: ~27–30% less motion error.\n• Appearance changes remain small.\n• Gaussian fit: slightly sharper cores, worse motion accuracy.\n• Speed prototypes preserve tested outputs exactly.\n\nAll changes remain validation prototypes.\nUse Next for image comparisons.',va='top',fontsize=12,linespacing=1.5)
            fig.suptitle('Three scenes × 1,000 exposures | accuracy, appearance and processing time')
            fig.subplots_adjust(left=.07,right=.97,top=.90,bottom=.14,wspace=.28,hspace=.42)
        else:
            scene,method,group=view
            with fits.open(root/scene/(method+'_'+group+'.fits'),memmap=False) as f:
                h=f[0].header;scale=h['OUTSCALE'];data={name:f[ext].data.copy()/scale**2 for name,ext in [('Current',0),('Signed 5 px','SIGNED_5'),('Signed 8 px','SIGNED_8'),('Gaussian fit','GAUSSIAN'),('Known motion','EXACT')]}
            shape=data['Current'].shape;origin=(h['ORIGINX'],h['ORIGINY'])
            extent=(origin[0]-scale/2,origin[0]+(shape[1]-.5)*scale,origin[1]-scale/2,origin[1]+(shape[0]-.5)*scale)
            peak=max(np.nanmax(v) for v in data.values())
            panels=list(data.items())+[('Signed 8 px − current',data['Signed 8 px']-data['Current'])]
            for j,(title,pixels) in enumerate(panels):
                ax=fig.add_subplot(2,3,j+1);residual=j==5
                norm=TwoSlopeNorm(vmin=-peak*.02,vcenter=0,vmax=peak*.02) if residual else PowerNorm(.35,vmin=0,vmax=peak)
                image=ax.imshow(pixels,origin='lower',extent=extent,norm=norm,cmap='RdBu_r' if residual else 'gray')
                ax.set_title(title);ax.set_xlim(8,119);ax.set_ylim(8,119)
                if residual:fig.colorbar(image,ax=ax,shrink=.8,label='counts / native pixel / exposure')
            fig.suptitle(f"{scene.replace('_',' ').title()} | {method} | {group}: {h['NCOMBINE']} frames | fixed selections and display scale")
            fig.subplots_adjust(left=.05,right=.96,top=.9,bottom=.13,wspace=.25,hspace=.25)
        fig.canvas.draw_idle()
    (root/'plots').mkdir(exist_ok=True)
    for i,view in enumerate(views):
        draw(i);filename='summary' if view is None else '_'.join(view)
        fig.savefig(root/'plots'/(filename+'.png'),dpi=140)
    if show:
        index=[0];controls=[]
        def change(delta):
            index[0]=(index[0]+delta)%len(views);draw(index[0])
            toolbar=getattr(fig.canvas.manager,'toolbar',None)
            if toolbar:toolbar.update()
        for label,x,delta in [('Previous',.35,-1),('Next',.53,1)]:
            ax=fig.add_axes([x,.025,.12,.04]);ax._navigation=True
            b=Button(ax,label);b.on_clicked(lambda event,d=delta:change(d));controls.append(b)
        fig._quality_controls=controls;draw(0);plt.show()
    else:plt.close(fig)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--show',action='store_true');a=p.parse_args(argv)
    show_results(a.output,a.show)


if __name__=='__main__':main()
