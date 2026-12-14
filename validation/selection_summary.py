"""Summarize paired results of automatic_selection_trial.py and produce the figure."""
from pathlib import Path
import json
import numpy as np
from automatic_selection_trial import CASES, FIXED, PAIRS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent
AUTO = ('cliff', 'score_guard', 'core_guard')
METHODS = [str(p) for p in FIXED] + list(AUTO)


def values(rows,method):
    fields = ['k','snr','fwhm','sep_error','ratio_error','separation','ratio','broad',
              'external_sep_error','external_ratio_error']
    def fetch(row,key):
        return next(v for v in row['metrics'] if v['k']==row['selections'][key])
    data = [fetch(r,method) for r in rows]
    base = [fetch(r,'5') for r in rows]
    result = {k:np.array([v.get(k,np.nan) for v in data]) for k in fields}
    result['gain'] = result['snr']/np.array([v['snr'] for v in base])
    result['blur'] = 100*(result['fwhm']/np.array([v['fwhm'] for v in base])-1)
    if rows[0]['source']:
        for field in ('far_snr','split_snr'):
            result[field] = np.array([a[field]/b[field] for a,b in zip(data,base)])
    return result


def line(rows,key):
    v = values(rows,key)
    fields = ('k','gain','blur','sep_error','ratio_error','separation','ratio','broad')
    return ' '.join([key.ljust(13)] + [f'{np.nanmedian(v[field]):8.4f}' if np.isfinite(v[field]).any() else '       -' for field in fields]+[str(sum(~np.isfinite(v['ratio']))),str(sum(v['blur']>5))])


def summary(rows):
    for case in [*CASES,'pooled','GJ2060']:
        sub = [r for r in rows if (r['case']!='GJ2060' if case=='pooled' else r['case']==case)]
        if not sub:
            continue
        print(case, len(sub),'accepted',min(r['accepted'] for r in sub),max(r['accepted'] for r in sub))
        print('method          frames    gain    blur%  sep_err  rat_err      sep    ratio   broad fails >5%')
        for m in METHODS:
            print(line(sub,m))
        v = values(sub,'core_guard')
        print('core ranges (min, p25, p75, max)',np.percentile(v['k'],[0,25,75,100]))
        if case=='GJ2060':
            for m in ['5','30','100','core_guard']:
                z = values(sub,m)
                print(m,'far/split gains',np.median(z['far_snr']), np.median(z['split_snr']),
                      'SD across cubes',np.std(z['separation'],ddof=1),np.std(z['ratio'],ddof=1))
            for r in sub:
                print(r['source'])
                for m in ('5','30','100',*AUTO):
                    print(line([r],m))
        elif case in ('pooled','90 good','gradual'):
            rng = np.random.default_rng(8149)
            # Resample paired realizations within each design cell.
            groups = sorted({(r['case'],r['pair']) for r in sub})
            indices = [np.array([i for i,r in enumerate(sub) if (r['case'],r['pair'])==k]) for k in groups]
            ids = np.hstack([rng.choice(q,(3000,len(q))) for q in indices])
            for m in ['5','30','100']:
                w = values(sub,m)
                for k in ['sep_error','ratio_error']:
                    diff = v[k]-w[k]
                    print(m,k,'wins/ties',sum(diff<0),sum(diff==0),'median delta of medians, bootstrap 95%',
                          np.nanmedian(v[k])-np.nanmedian(w[k]),np.nanpercentile(
                            np.nanmedian(v[k][ids],axis=1)-np.nanmedian(w[k][ids],axis=1),[2.5,97.5]))
            for pair in range(len(PAIRS)):
                p = [r for r in sub if r['pair']==pair]
                print('pair',pair)
                for m in ['5','30','100','core_guard']:
                    print(line(p,m))
        if case!='GJ2060':
            for m in ['5','30','100','core_guard']:
                z = values(sub,m)
                ok = np.isfinite(z['external_sep_error'])
                errors = [np.median(z[key][ok]) if ok.any() else 'unavailable'
                          for key in ('external_sep_error', 'external_ratio_error')]
                print('external',m,'median sep and ratio errors, failures',*errors,(~ok).sum())


def chart(rows):
    cases = ['90 good','30 good','gradual']
    names = ['90 sharp frames','30 sharp frames','Gradual blur']
    colors = ['#00796c','#b65118','#465ba5']
    fig,ax = plt.subplots(2,2,figsize=(11,7.8))
    fig.subplots_adjust(left=.095,right=.965,top=.785,bottom=.115,wspace=.24,hspace=.48)
    fig.text(.055,.949,'How many frames should go into a stack?',fontsize=20,weight='bold',color='#162839')
    fig.text(.055,.903,'100 exposures per cube   /   36 simulations per condition   /   Native-pixel mean stacks',fontsize=11,color='#42556b')
    for case,c in zip(cases,colors):
        sub = [r for r in rows if r['case']==case]
        scores = [np.array(r['scores'])/np.mean(r['scores'][:5]) for r in sub]
        rank = np.arange(1,101)
        scores = np.stack([np.interp(rank,np.arange(1,len(q)+1)*100/len(q),q) for q in scores])
        ax[0,0].plot(rank,np.median(scores,axis=0),color=c,lw=2.2)
        for a,k in zip([ax[0,1],ax[1,0],ax[1,1]],['gain','blur','sep_error']):
            vals = [np.nanmedian(values(sub,str(p))[k]) for p in FIXED]
            a.plot(FIXED,vals,color=c,lw=2,marker='o',ms=4)
            auto = values(sub,'core_guard')
            a.scatter(np.median(100*auto['k']/np.array([r['accepted'] for r in sub])),np.nanmedian(auto[k]),
                      marker='D',s=72,facecolor=c,edgecolor='white',linewidth=1,zorder=4)
    for a,title in zip(ax.ravel(),['Relative quality by rank','Sky-limited signal-to-noise gain vs 5%','Change in stellar width vs 5%','Absolute binary separation error']):
        a.set_title(title,loc='left',size=12,weight='bold',pad=10)
        a.set_xlim(0,103)
        a.set_xticks([5,20,40,60,80,100])
        a.grid(axis='y',color='#dee6ed',lw=.8)
        a.spines[['right','top']].set_visible(False)
        a.spines[['left','bottom']].set_color('#aab7c5')
        a.set_xlabel('Rank percentile' if a==ax[0,0] else 'Accepted frames included (%)')
        a.tick_params(labelsize=9)
    ax[0,0].set_ylabel('Score / top-5% mean')
    ax[0,1].set_ylabel('Gain (×)')
    ax[1,0].set_ylabel('FWHM increase (%)')
    ax[1,1].set_ylabel('Pixels')
    ax[1,0].axhline(5,ls='--',color='#788493',lw=1)
    labels = [Line2D([],[],color=c,lw=3,label=name) for name,c in zip(names,colors)]
    labels.append(Line2D([],[],color='#26384b',ls='none',marker='D',label='Automatic selection (median)'))
    fig.legend(handles=labels,loc='upper center',bbox_to_anchor=(.5,.89),frameon=False,ncol=4,fontsize=10)
    fig.text(.055,.025,'Medians across three binaries and 12 noise realizations each. The dashed line marks 5% broadening.',size=10,color='#42556b')
    fig.savefig(OUT/'automatic-selection.png',dpi=155)


if __name__ == '__main__':
    data = json.loads((OUT/'automatic-selection.json').read_text())
    summary(data)
    chart(data)
