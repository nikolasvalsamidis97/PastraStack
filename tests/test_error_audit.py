"""Analytical checks for the independent audit's interpolation/overlap tools."""
from pathlib import Path
import numpy as np


def test_independent_bilinear_impulse_has_expected_fractional_weights(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from pipeline_error_audit import bilinear
    frame=np.zeros((5,5)); frame[2,2]=100
    matrix=np.eye(3); matrix[:2,2]=[.3,.4]
    numerator, weight=bilinear(frame,matrix,(8,8),(0,0))
    np.testing.assert_allclose(numerator[2:4,2:4], [[42,18],[28,12]],atol=1e-12)
    np.testing.assert_allclose(numerator.sum(),100,atol=1e-12)
    np.testing.assert_allclose(weight[2:4,2:4],1)


def test_polygon_drizzle_splits_unit_pixel_into_four_equal_output_pixels(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from pipeline_error_audit import polygon_drizzle
    numerator, weight=polygon_drizzle(np.array([[100.]]),np.eye(3),(2,2),(-.25,-.25),.5,1.)
    np.testing.assert_allclose(weight,np.full((2,2),.25))
    np.testing.assert_allclose(numerator/weight,np.full((2,2),25.))
    np.testing.assert_allclose((numerator/weight).sum(),100)


def test_polygon_rotation_conserves_weight_and_masks_invalid_pixels(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from pipeline_error_audit import polygon_drizzle
    angle=np.deg2rad(17)
    matrix=np.array([[np.cos(angle),-np.sin(angle),2.3],
                     [np.sin(angle),np.cos(angle),1.7],[0,0,1]])
    frame=np.full((3,3),8.); frame[1,1]=np.nan
    numerator, weight=polygon_drizzle(frame,matrix,(30,30),(-5,-5))
    np.testing.assert_allclose(weight.sum(),8.,atol=1e-12)
    np.testing.assert_allclose(numerator[weight>1e-9]/weight[weight>1e-9],2.)


def test_reference_coordinate_correction_recovers_known_rigid_motion(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from pipeline_error_audit import rigid_fit
    source=np.array([[1.,2.],[9.,3.],[2.,8.],[10.,11.]])
    angle=.03
    rotation=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    target=source@rotation.T+[.12,-.03]
    fitted=rigid_fit(source,target)
    np.testing.assert_allclose(fitted[:2,:2],rotation,atol=1e-14)
    np.testing.assert_allclose(fitted[:2,2],[.12,-.03],atol=1e-14)
