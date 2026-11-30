"""Regression coverage for the validated signed radius-8 detector."""
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from pastrastack import DetectionConfig, detect_stars


def star(x=32., y=32., sigma=1.4):
    yy,xx=np.indices((64,64))
    return 100+200*np.exp(-((xx-x)**2+(yy-y)**2)/(2*sigma**2))


def test_default_is_fixed_eight_and_negative_outer_signal_affects_position():
    assert DetectionConfig().centroid_radius==8
    image=star(x=32.25)
    image[32,39]-=80
    cat=detect_stars(image)
    assert len(cat)==1
    flux=200*2*np.pi*1.4**2
    expected_x=(32.25*flux-80*39)/(flux-80)
    np.testing.assert_allclose(cat.xy[0],[expected_x,32.],atol=1e-6)


def test_edge_star_requires_full_refinement_window_and_custom_radius_is_respected():
    image=star(x=7.)
    assert len(detect_stars(image))==0
    cat=detect_stars(image,DetectionConfig(centroid_radius=6))
    assert len(cat)==1
    np.testing.assert_allclose(cat.xy[0],[7,32],atol=1e-6)


def test_nonfinite_outer_pixel_is_ignored_but_invalid_detection_core_is_rejected():
    image=star();image[32,39]=np.nan
    cat=detect_stars(image)
    assert len(cat)==1
    np.testing.assert_allclose(cat.xy[0],[32,32],atol=1e-4)
    image[32,32]=np.nan
    assert len(detect_stars(image))==0


@pytest.mark.parametrize('seed',range(5))
def test_matches_independent_frozen_prototype_and_preserves_source_flux(monkeypatch,seed):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from legacy_centroid_detection import detect_stars as legacy_detect
    from quality_centroid_trial import refine_catalog
    yy,xx=np.indices((128,128));image=np.full((128,128),40.)
    for x,y,amp in ((25.3,24.7,400),(84.2,29.1,300),(44.6,89.3,500)):
        image+=amp*np.exp(-((xx-x)**2+(yy-y)**2)/7)
    image+=np.random.default_rng(seed).normal(0,2,image.shape)
    config=DetectionConfig(smoothing_sigma=1.,min_separation=10)
    old=legacy_detect(image,replace(config,centroid_radius=5))
    expected,failures=refine_catalog(image,old,'signed_8')
    assert failures==0
    actual=detect_stars(image,config)
    np.testing.assert_array_equal(actual.xy,expected.xy)
    np.testing.assert_array_equal(actual.flux,old.flux)
    assert actual.background==old.background and actual.noise==old.noise
