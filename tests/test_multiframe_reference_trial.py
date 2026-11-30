"""Ensure the reference experiment scores genuine alignment changes fairly."""
from pathlib import Path
import numpy as np


def test_coordinate_score_ignores_one_common_rigid_coordinate_change(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from multiframe_reference_trial import coordinate_score
    anchors=np.array([[10.,10.],[90.,20.],[20.,95.],[100.,100.]])
    theta=.03
    common=np.array([[np.cos(theta),-np.sin(theta),.7],
                     [np.sin(theta),np.cos(theta),-.4],[0.,0.,1.]])
    truth=np.repeat(np.eye(3)[None],5,axis=0)
    truth[:,0,2]=np.arange(5)*.5
    poses={i:common@np.linalg.inv(t) for i,t in enumerate(truth)}
    _,mse=coordinate_score(poses,truth,anchors,range(5))
    assert mse.max()<1e-24
    poses[3]=poses[3].copy();poses[3][0,2]+=.3
    _,changed=coordinate_score(poses,truth,anchors,range(5))
    assert changed.mean()>.001


def test_reference_coadd_uses_measured_ranking_and_original_frame_weights(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from multiframe_reference_trial import coadded_reference
    source=np.arange(64,dtype=float).reshape(8,8)
    frames=np.stack([source,np.roll(source,1,axis=1),np.full((8,8),10000.)])
    poses={0:np.eye(3),1:np.eye(3),2:np.eye(3)}
    poses[1][0,2]=-1
    template,ids=coadded_reference(frames,poses,np.array([1,0,2]),count=2)
    assert ids.tolist()==[1,0]
    np.testing.assert_allclose(template[:,:-1],source[:,:-1],atol=1e-12)


def test_three_scenes_have_distinct_structure_and_anchor_geometry(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from multiframe_reference_trial import new_scene,SCENES
    scenes=[new_scene(name) for name in SCENES]
    for density,anchors in scenes:
        assert density.shape==(512,512)
        assert np.isfinite(density).all() and density.min()>=0
        assert anchors.shape==(4,2)
    for i in range(1,3):
        assert not np.allclose(scenes[0][0],scenes[i][0])
        assert not np.allclose(scenes[0][1],scenes[i][1])


def test_custom_scene_is_the_conserved_truth_used_by_generator(tmp_path,monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1]/'validation'))
    from multiframe_reference_trial import new_scene
    from photon_reconstruction import generate
    from astropy.io import fits
    density,anchors=new_scene('double_galaxy')
    report=generate(tmp_path,20,123,['partition'],photon_scale=.65,
                    density=density,anchor_positions=anchors)
    expected=np.rint(density*.65*20/16).astype(np.int64)
    np.testing.assert_array_equal(fits.getdata(tmp_path/'truth.fits','HIRES'),expected)
    np.testing.assert_array_equal(fits.getdata(tmp_path/'partition/exposures.fits').sum(axis=0,dtype=np.int64),
                                  fits.getdata(tmp_path/'truth.fits'))
    np.testing.assert_array_equal(report['anchor_positions'],anchors)
