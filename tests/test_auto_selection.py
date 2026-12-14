"""Automatic groups must select exact ranked prefixes and reopen without any replay."""
import numpy as np
import pytest
from astropy.io import fits

from pastrastack import AlignmentConfig, ProcessingConfig, StackResult, stack
from pastrastack.gui_worker import run_job
from test_compact_storage import same
from test_pipeline import star

pytestmark = pytest.mark.filterwarnings('ignore:Ranking by flux-normalized peak fraction')


def population(n, sharp):
    # Blur occurs first, so taking the first N input frames would fail this test.
    return np.stack([star(32+.5*np.sin(i),32+.3*np.cos(i),sigma=3 if i<n-sharp else 1.5)
                     for i in range(n)])


@pytest.mark.parametrize('storage', ['compact','cached'])
def test_exact_rank_cut_and_standalone_auto(tmp_path, storage):
    path = tmp_path/'observation.fits'
    fits.writeto(path, population(100,90))
    with stack(path, output_dir=tmp_path/storage, storage=storage,
               groups='AUTO', verbose=False) as r:
        decision = r.saved_auto
        assert decision.count == decision.gap == 90
        assert abs(decision.width_change_pct) < 5
        assert r.saved_groups == []
        assert not (r.output_dir/'data/unaligned.fits').exists()
        auto = r.auto_image
        assert set(auto.frame_indices) == set(range(10,100))
        assert auto.percentage_range == (0.,90.)
        assert fits.getheader(auto.path)['AUTOGAP'] == 90
        assert fits.getheader(auto.path)['NCOMBINE'] == 90
    path.unlink()
    with pytest.raises(ValueError,match='closed'):
        r.auto_image
    with StackResult.open(tmp_path/storage, verbose=False) as saved:
        same(auto,saved.group['auto'])
    opened = run_job(dict(action='open',path=str(tmp_path/storage),groups='5,30,100'))
    assert opened['groups']==['auto']
    assert opened['images'][0]['title']=='Auto · top 90%'
    assert 'width' in opened['images'][0]['auto_summary']
    assert opened['diagnostics']['thresholds'][0]['count']==90


@pytest.mark.parametrize('method', ['mean',('drizzle',.8,.5)])
def test_lazy_auto_matches_explicit_stack_including_clipping(tmp_path,method):
    cube = population(37,13)
    cube[30,6,6] = 100000
    opts = dict(verbose=False,method=method,processing=ProcessingConfig(bad_pixels=False,clip_sigma=4.))
    with stack(cube,output_dir=tmp_path/'compact',**opts) as a, stack(
            cube,output_dir=tmp_path/'cached',storage='cached',**opts) as b:
        assert a.saved_auto is None
        auto = a.group['auto']
        assert auto.auto_selection.count == 13
        assert auto.auto_selection.gap == 13
        assert auto.auto_selection.concentration_change_pct is not None
        assert fits.getheader(auto.path)['SIGCLIP']
        assert b.auto_image.auto_selection.concentration_change_pct == pytest.approx(
            auto.auto_selection.concentration_change_pct,abs=.0001)
        same(auto,b.auto_image)
        same(auto,b.group['35'])
        assert len(a.lucky_image.frame_indices)==2


def test_smooth_decline_uses_concentration(tmp_path):
    cube = np.stack([star(sigma=s) for s in np.linspace(1.35,3.15,100)])
    with stack(cube,output_dir=tmp_path,verbose=False,groups=[5,'auto',100]) as result:
        decision = result.saved_auto
        assert decision.gap is None
        assert 5 < decision.count < 50
        assert -5 <= decision.concentration_change_pct <= 0
        assert decision.width_change_pct > 0
        assert result.saved_groups == [(0.,5.),(0.,100.)]


def test_no_alignment_never_includes_unranked_exposures(tmp_path):
    cube = np.stack([star(),star(),np.full((64,64),100.)])
    opts = dict(config=AlignmentConfig(model='none'),verbose=False)
    with pytest.warns(UserWarning), stack(cube,output_dir=tmp_path/'mixed',**opts) as result:
        assert result.auto_image.frame_indices.tolist()==[0,1]
        assert result.saved_auto.width_change_pct is None
        assert result.saved_auto.scored==2
    with pytest.warns(UserWarning), stack(cube[2:],output_dir=tmp_path/'blank',**opts) as result:
        with pytest.raises(ValueError,match='Auto needs ranked'):
            result.auto_image
        assert result.saved_auto is None
        assert len(result.all_image.frame_indices)==1


def test_worker_observations_choose_independently(tmp_path):
    source = tmp_path/'science'
    source.mkdir()
    for name,n in [('a',6),('b',18)]:
        fits.writeto(source/f'{name}.fits',population(20,n))
    job = dict(action='stack',source=str(source),groups='5, auto, 100',
               options=dict(output_dir=str(tmp_path/'batch'),method='mean',alignment='core',
                            core={},processing={'bad_pixels':False},verbose=False))
    result = run_job(job)
    assert len(result['jobs']) == 2
    counts = []
    for path in result['jobs'].values():
        assert run_job(dict(action='open',path=path))['groups'] == ['5','auto','100']
        reopened = run_job(dict(action='open',path=path,groups='5, Auto, 100'))
        lucky,auto,all_frames = reopened['images']
        assert lucky['frames']==1 and all_frames['frames']==20
        counts.append(auto['frames'])
    assert sorted(counts)==[6,18]
