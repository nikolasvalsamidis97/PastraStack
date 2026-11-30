"""Validation-only matcher optimization; production registration is unchanged.

Memoize the remaining deterministic refinement after the first refinement pass.
The key retains ordered source/target indices, so reused computations receive
exactly the same inputs, including summation order.
"""
from itertools import combinations
import numpy as np
from scipy.spatial import cKDTree
from pastrastack.registration import rigid_fit, rotation_degrees, transform_points, _matches


def match_rigid_memo(moving, reference, *, min_matches, tolerance, max_rms, max_rotation):
    if min(len(moving),len(reference))<min_matches:
        raise ValueError(f'Need at least {min_matches} detected stars in both frames')
    tree=cKDTree(reference.xy)
    ref_pairs=np.array(list(combinations(range(len(reference)),2)))
    ref_lengths=np.linalg.norm(reference.xy[ref_pairs[:,1]]-reference.xy[ref_pairs[:,0]],axis=1)
    best=None;cache={}
    for i,j in combinations(range(len(moving)),2):
        length=np.linalg.norm(moving.xy[j]-moving.xy[i])
        for pair in ref_pairs[np.abs(ref_lengths-length)<=2*tolerance]:
            for a,b in (pair,pair[::-1]):
                matrix=rigid_fit(moving.xy[[i,j]],reference.xy[[a,b]])
                if abs(rotation_degrees(matrix))>max_rotation:continue
                si,ri=_matches(moving.xy,tree,matrix,tolerance)
                if len(si)<min_matches:continue
                matrix=rigid_fit(moving.xy[si],reference.xy[ri])
                si,ri=_matches(moving.xy,tree,matrix,tolerance)
                if len(si)<min_matches:continue
                key=(tuple(si),tuple(ri))
                if key not in cache:
                    for _ in range(2):
                        matrix=rigid_fit(moving.xy[si],reference.xy[ri])
                        si,ri=_matches(moving.xy,tree,matrix,tolerance)
                        if len(si)<min_matches:break
                    value=None
                    if len(si)>=min_matches:
                        matrix=rigid_fit(moving.xy[si],reference.xy[ri])
                        residuals=np.linalg.norm(transform_points(moving.xy[si],matrix)-reference.xy[ri],axis=1)
                        rms=float(np.sqrt(np.mean(residuals**2)))
                        if rms<=max_rms and abs(rotation_degrees(matrix))<=max_rotation:
                            ratios=np.log(moving.flux[si]/reference.flux[ri])
                            score=(len(si),-(rms+.2*float(np.std(ratios))))
                            value=(score,matrix,si,ri,rms)
                    cache[key]=value
                value=cache[key]
                if value is not None and (best is None or value[0]>best[0]):best=value
    if best is None:raise ValueError('No consistent rotation/translation fit within matching tolerances')
    _,matrix,si,ri,rms=best
    return matrix,si,ri,rms
