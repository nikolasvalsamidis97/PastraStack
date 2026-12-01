"""Independent analytic and equivalence checks for validation experiments."""
from pathlib import Path
import numpy as np
import pytest


@pytest.fixture
def validation_modules(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))


def test_gaussian_fit_recovers_known_subpixel_centre_and_width(validation_modules):
    from image_quality_metrics import gaussian_fit
    y,x=np.indices((32,32));image=11+300*np.exp(-((x-15.3)**2+(y-16.2)**2)/8)
    result=gaussian_fit(image,x,y,(15,16),11,1)
    np.testing.assert_allclose([result['x'],result['y']],[15.3,16.2],atol=1e-7)
    np.testing.assert_allclose([result['major_fwhm'],result['minor_fwhm']],[4.70964009]*2,atol=1e-6)


def test_larger_signed_centroid_recovers_isolated_star_without_positive_clipping(validation_modules):
    from quality_centroid_trial import refine_catalog
    from pastrastack.detection import StarCatalog
    y,x=np.indices((48,48));image=10+500*np.exp(-((x-22.3)**2+(y-20.6)**2)/8)
    catalog=StarCatalog(np.array([[22.,21.]]),np.array([10000.]),10.,1.)
    refined,failures=refine_catalog(image,catalog,'signed_8')
    assert failures==0
    np.testing.assert_allclose(refined.xy,[[22.3,20.6]],atol=5e-4)


def test_background_metric_detects_correlated_noise_with_planar_background(validation_modules):
    from image_quality_metrics import background_metrics
    y,x=np.indices((128,128));white=np.random.default_rng(123).normal(size=(128,128))
    correlated=(white+np.roll(white,1,axis=1))/np.sqrt(2)
    a=background_metrics(white+.1*x+.2*y,x,y,1)
    b=background_metrics(correlated+.1*x+.2*y,x,y,1)
    assert b['autocorrelation']['1']>a['autocorrelation']['1']+.12
    assert .7<a['rms']<1.3 and .7<b['rms']<1.3


@pytest.mark.parametrize('seed',range(12))
def test_memoized_matching_is_exact_with_noise_missing_sources_and_outliers(validation_modules,seed):
    from pastrastack.registration import match_rigid
    from legacy_registration import match_rigid as legacy_match_rigid
    from pastrastack.detection import StarCatalog
    rng=np.random.default_rng(seed)
    reference=rng.uniform(15,110,(6,2));flux=rng.uniform(100,1000,6)
    angle=rng.uniform(-.2,.2);rotation=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    moving=reference@rotation.T+[2.3,-1.7]+rng.normal(0,.04,reference.shape)
    if seed%3==0:moving=moving[:-1];moving_flux=flux[:-1]
    else:moving_flux=flux.copy()
    if seed%4==0:moving=np.vstack([moving,[6.,120.]]);moving_flux=np.r_[moving_flux,1800.]
    ref=StarCatalog(reference,flux,0.,1.);cat=StarCatalog(moving,moving_flux,0.,1.)
    kwargs=dict(min_matches=3,tolerance=.5,max_rms=.2,max_rotation=30)
    expected=legacy_match_rigid(cat,ref,**kwargs);actual=match_rigid(cat,ref,**kwargs)
    for a,b in zip(actual,expected):np.testing.assert_array_equal(a,b)


def test_background_reuse_preserves_results_with_rejected_exposures(validation_modules,tmp_path,monkeypatch):
    import pastrastack.pipeline as pipeline
    import pastrastack.core as core
    from pastrastack import stack,AlignmentConfig,CoreConfig,DetectionConfig,ProcessingConfig
    y,x=np.indices((64,64));frames=[]
    for i in range(6):
        frame=np.full((64,64),30.+100*i)
        for cx,cy,amp in ((15,16,400),(46,17,300),(31,46,350)):
            frame+=amp*np.exp(-((x-cx-.2*i)**2+(y-cy+.1*i)**2)/5)
        frame+=np.random.default_rng(i).normal(0,.5+.2*i,frame.shape)
        frames.append(frame)
    frames[2]=np.zeros((64,64))
    config=AlignmentConfig(detection=DetectionConfig(smoothing_sigma=1.,min_separation=8),core=CoreConfig(reference_xy=(15,16),aperture_radius=8))
    kwargs=dict(reference_index=0,frame_indices=[4,2,1,5,0,3],batch_size=2,config=config,
                processing=ProcessingConfig(bad_pixels=False,clip_sigma=None,bayer='none'),verbose=False)
    original_locate=pipeline.locate_core
    def recalculate(frame,predicted,config,**kwargs):
        return original_locate(frame,predicted,config)
    with monkeypatch.context() as context:
        context.setattr(pipeline,'locate_core',recalculate)
        with pytest.warns(UserWarning),stack(np.asarray(frames),output_dir=tmp_path/'baseline',**kwargs) as original:
            expected=original.all_image.data.copy();ranking=original.ranked_indices.copy()
            assert not original.diagnostics['accepted'][original.diagnostics['frame_index']==2].any()
            qualities=original.diagnostics['quality'].copy()
    def redundant_statistics(frame):
        raise AssertionError('Background statistics should be reused')
    with monkeypatch.context() as context:
        context.setattr(core,'background_stats',redundant_statistics)
        with pytest.warns(UserWarning),stack(np.asarray(frames),output_dir=tmp_path/'reuse',**kwargs) as modified:
            np.testing.assert_array_equal(modified.all_image.data,expected)
            np.testing.assert_array_equal(modified.ranked_indices,ranking)
            np.testing.assert_array_equal(modified.diagnostics['quality'],qualities)
