"""Secondary exploratory radius search using tuning-stack error as objective.

Coefficients still use only frames 100:300. This follow-up was motivated by the
first motion-objective results, so it is not a new blind validation experiment.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from adaptive_centroid_trial import (SCENES, calibrated, select_centres, batch_rigid,
                                    motion_score, full_match, compare_stacks)
from pastrastack.resampling import output_canvas, resample_frame
from pastrastack.drizzling import drizzle_frame
from multiframe_reference_trial import paired_improvement_ci


def key(rule):
    return json.dumps(rule,sort_keys=True)


def training_matrices(data, rule):
    chosen,_=select_centres(data,rule)
    source=chosen[np.arange(300)[:,None],data['mappings'][:300]]
    if not np.isfinite(source).all():return None
    matrices=batch_rigid(source,source[0])
    gauge,_=motion_score(matrices,data['truth'][:300],data['anchors'])
    return gauge@matrices


def training_stacks(frames,data,rules):
    poses={key(r):training_matrices(data,r) for r in rules}
    poses={k:v for k,v in poses.items() if v is not None}
    poses['exact']=np.linalg.inv(data['truth'][:300])
    ids=np.arange(100,300);lucky=set([int(i) for i in data['ranking'] if 100<=i<300][:10])
    scores={k:{} for k in poses if k!='exact'}
    for method,scale in (('mean',1.),('drizzle',.5)):
        shape,origin=output_canvas(frames.shape[1:],[m for p in poses.values() for m in p[ids]],scale)
        yy,xx=np.indices(shape);xx=xx*scale+origin[0];yy=yy*scale+origin[1]
        valid=(xx>=12)&(xx<=115)&(yy>=12)&(yy<=115)
        exact={}
        # The exact comparator is made first, then released per candidate.
        for label in ['exact']+[k for k in poses if k!='exact']:
            totals={g:[np.zeros(shape),np.zeros(shape)] for g in ('all','lucky')}
            for i in ids:
                if method=='mean':n,w=resample_frame(frames[i],poses[label][i],shape,origin)
                else:n,w=drizzle_frame(frames[i],poses[label][i],shape,origin,.5,.8)
                for g in (('all','lucky') if i in lucky else ('all',)):
                    totals[g][0]+=n;totals[g][1]+=w
            for g,(n,w) in totals.items():
                image=np.divide(n,w,out=np.full(shape,np.nan),where=w>1e-8)
                if not np.isfinite(image[valid]).all():raise RuntimeError('Unexpected uncovered comparison region')
                if label=='exact':exact[g]=image[valid]
                else:scores[label][method+'_'+g]=float(np.linalg.norm(image[valid]-exact[g])/np.linalg.norm(exact[g]))
    return scores


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('trial','original','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();data={s:dict(np.load(a.output/(s+'_measurements.npz'))) for s in SCENES}
    baseline=dict(kind='fixed',radius=8)
    rules=[dict(kind='fixed',radius=r) for r in range(5,13)]
    rules += [dict(kind='adaptive',a=float(k),b=float(b)) for k in np.arange(1.,2.251,.25) for b in (-2,0,2)]
    report={'objective':'Geometric mean of tuning stack L2 ratios to fixed-8, equal weight for each scene/method/group',
            'split':{'gauge':[0,100],'tuning':[100,300],'test':[300,1000]},
            'exploratory_followup':True,'training':{},'rounds':[]}
    def evaluate(new_rules):
        start=perf_counter()
        for scene in SCENES:
            print(scene,'tune actual stack error, candidates',len(new_rules),flush=True)
            root=a.original if scene=='original' else a.trial/scene/'input'
            values=training_stacks(calibrated(root),data[scene],new_rules)
            report['training'].setdefault(scene,{}).update(values)
        entries=[]
        for rule in rules:
            k=key(rule)
            if not all(k in report['training'][s] for s in SCENES):continue
            ratios=[v/report['training'][s][key(baseline)][group]
                    for s in SCENES for group,v in report['training'][s][k].items()]
            entries.append(dict(rule=rule,geometric_mean_ratio=float(np.exp(np.log(ratios).mean())),
                                worst_ratio=float(max(ratios))))
        report['rounds'].append(dict(candidates=entries,seconds=perf_counter()-start))
        (a.output/'stack_objective_search.json').write_text(json.dumps(report,indent=2)+'\n')
        return min((e for e in entries if e['rule']['kind']=='adaptive'),key=lambda e:e['geometric_mean_ratio'])
    coarse=evaluate(rules)
    x,b=coarse['rule']['a'],coarse['rule']['b']
    fine=[dict(kind='adaptive',a=round(float(k),4),b=round(float(z),4))
          for k in np.arange(x-.125,x+.126,.125) for z in np.arange(b-.5,b+.501,.5)]
    fine=[r for r in fine if key(r) not in {key(v) for v in rules}]
    rules+=fine;selected=evaluate(fine)
    report['selected']=selected
    # Save frozen coefficients before evaluating this rule on frames 300:1000.
    (a.output/'stack_objective_search.json').write_text(json.dumps(report,indent=2)+'\n')
    print('FROZEN STACK RULE',selected,flush=True)
    original_report=json.loads((a.output/'report.json').read_text())
    evaluations={}
    for scene in SCENES:
        poses={};metrics={}
        candidates={'fixed_8':baseline,'adaptive_motion':original_report['search']['selected']['rule'],
                    'adaptive_stack':selected['rule']}
        for label,rule in candidates.items():
            poses[label],metrics[label]=full_match(data[scene],rule)
            if poses[label] is None:raise RuntimeError('Candidate rejected exposures')
        before=np.asarray(metrics['fixed_8']['heldout_mse']);after=np.asarray(metrics['adaptive_stack']['heldout_mse'])
        metrics['adaptive_stack']['improvement_vs_fixed8']=float(1-np.sqrt(after.mean()/before.mean()))
        metrics['adaptive_stack']['paired_95ci_vs_fixed8']=paired_improvement_ci(before,after,20261201)
        root=a.original if scene=='original' else a.trial/scene/'input'
        stacks,times=compare_stacks(calibrated(root),data[scene],poses)
        evaluations[scene]=dict(methods=metrics,stacks=stacks,timings=times)
        (a.output/'stack_objective_evaluation.json').write_text(json.dumps(evaluations,indent=2)+'\n')
        print(scene,'heldout stack errors',stacks,flush=True)


if __name__=='__main__':main()
