"""Analytic checks of core widths, vectorized screening and aperture rules."""
from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def trial(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    import adaptive_centroid_trial
    return adaptive_centroid_trial


def test_core_width_recovers_elliptical_gaussian_diameter(trial):
    y,x=np.indices((48,48))
    image=12+400*np.exp(-.5*((x-23.2)**2/4+(y-24.3)**2/9))
    width=trial.core_width(image,[23.2,24.3],12,1)
    assert width==pytest.approx(2.354820045*np.sqrt(2*3),rel=1e-6)


def test_vectorized_fit_matches_individual_rigid_fits(trial):
    from pastrastack.registration import rigid_fit
    rng=np.random.default_rng(81)
    target=rng.normal(size=(4,2))*30
    source=target[None]+rng.normal(size=(17,4,2))*.2
    expected=np.array([rigid_fit(frame,target) for frame in source])
    np.testing.assert_allclose(trial.batch_rigid(source,target),expected,atol=1e-12)


def test_rule_scales_with_measured_width_and_respects_limits(trial):
    centres=np.broadcast_to(trial.RADII[None,None,:,None],(1,4,14,2)).copy()
    data=dict(widths=np.array([[2.,4.,6.,12.]]),caps=np.array([[16,16,9,16]]),centres=centres)
    chosen,radii=trial.select_centres(data,dict(kind='adaptive',a=2.,b=0.))
    np.testing.assert_array_equal(radii,[[4,8,9,16]])
    np.testing.assert_array_equal(chosen[...,0],radii)


def test_coordinate_gauge_removes_only_common_rigid_offset(trial):
    anchors=np.array([[10.,10.],[30.,10.],[10.,30.],[30.,30.]])
    truth=np.broadcast_to(np.eye(3),(400,3,3)).copy()
    fitted=truth.copy();fitted[:,:2,2]=[.4,-.2]
    fitted[300:,0,2]+=.1
    _,mse=trial.motion_score(fitted,truth,anchors)
    np.testing.assert_allclose(mse[:300],0,atol=1e-25)
    np.testing.assert_allclose(mse[300:],.01,atol=1e-12)


def test_failed_width_uses_fixed_eight_even_with_nonzero_intercept(trial):
    centres=np.broadcast_to(trial.RADII[None,None,:,None],(1,1,14,2)).copy()
    data=dict(widths=np.array([[np.nan]]),caps=np.array([[16]]),centres=centres)
    _,radii=trial.select_centres(data,dict(kind='adaptive',a=1.5,b=2.))
    np.testing.assert_array_equal(radii,[[8]])
