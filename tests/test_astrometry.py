import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from pastrastack.astrometry import (CalibrationError, _wcs, _metrics, centroid, field_hint, search_hints,
    solve_astrometry, catalogue_at_epoch, save_solution)
from pastrastack.gaia import COLUMNS, resolve_field, query_gaia


def catalogue(sky):
    n=len(sky)
    t=Table()
    for key in COLUMNS.split(','):
        t[key]=np.zeros(n)
    t['source_id']=np.arange(n,dtype=np.int64)+6000000000000000000
    t['ra'],t['dec']=sky.ra.deg,sky.dec.deg
    t['ref_epoch']=np.full(n,2016.)
    t['phot_g_mean_mag']=np.arange(n)*.01+10
    t['ruwe']=np.ones(n)
    for key in t.colnames:
        if key.endswith('_error'): t[key]=np.full(n,.1)
    return t


def test_search_hints_use_source_wcs_once_at_drizzle_output_scale():
    # Alopeke header has reversed celestial axes and a 0.0725 arcsec input pixel.
    source = fits.Header({'NAXIS1':256, 'NAXIS2':256,
                          'CTYPE1':'DEC--TAN', 'CTYPE2':'RA---TAN',
                          'CRVAL1':-25.4, 'CRVAL2':274.8, 'CRPIX1':128, 'CRPIX2':128,
                          'CDELT1':-.0725/3600, 'CDELT2':-.0725/3600})
    stack = fits.Header({'OUTSCALE':.5})
    scale, radius = search_hints(stack, (524,526), source)
    assert scale == pytest.approx(.03625)
    assert radius == 1.
    # A calibrated output WCS must not be scaled a second time.
    output = source.copy(); output['OUTSCALE'] = .5
    output['CDELT1'] /= 2; output['CDELT2'] /= 2
    assert search_hints(output, (524,526), source)[0] == pytest.approx(.03625)


def test_search_hints_fallback_wide_field_and_off_centre_reference():
    assert search_hints(fits.Header({'RA':202.,'DEC':47.}), (100,100)) == (None,30.)
    source = fits.Header({'CTYPE1':'RA---TAN', 'CTYPE2':'DEC--TAN',
                          'CRPIX1':1600,'CRPIX2':1100, 'CDELT1':-.5/3600,'CDELT2':.5/3600})
    scale, radius = search_hints(source, (2200,3200))
    assert scale == pytest.approx(.5)
    assert radius > 60/2  # A wide image must not get the small-field default.
    source['CRPIX1'] = 3200
    assert search_hints(source, (2200,3200))[1] > radius
    # An old stack without a known resampling factor cannot borrow input scale.
    assert search_hints(fits.Header(), (100,100), source) == (None,30.)


def field(parity=-1,n=9,noise=.03):
    rng=np.random.default_rng(72)
    center=SkyCoord(359.99*u.deg,70*u.deg)
    origin=np.array([159.5,127.5])
    theta=np.deg2rad(28)
    w=_wcs(np.array([.4*np.cos(theta),.4*np.sin(theta),2.,-3.]),origin,parity,center)
    points=rng.uniform([30,30],[285,225],size=(n,2))
    stars=w.pixel_to_world(points[:,0],points[:,1])
    t=catalogue(stars)
    return center,w,points+rng.normal(0,noise,points.shape),t


@pytest.mark.parametrize('parity',[-1,1])
def test_solution_recovers_scale_north_parity_and_sky(parity):
    center,w,points,t=field(parity)
    result=solve_astrometry(points,t,center,'2026-03-20',(256,320),sigma_px=np.full(len(points),.05))
    scale,north=_metrics(w,np.array([159.5,127.5]))
    assert result.parity==parity
    assert abs(result.scale_arcsec-scale)<5*result.scale_std
    assert abs((result.north_deg-north+180)%360-180)<5*result.north_std
    assert len(result.matches)==len(points)
    assert result.scale_std>0 and result.north_std>0
    assert result.rms_arcsec<.05
    assert np.max(result.wcs.pixel_to_world(points[:,0],points[:,1]).separation(
        SkyCoord(t['ra']*u.deg,t['dec']*u.deg)).arcsec)<.1


def test_unmatched_outlier_and_catalogue_distractors():
    center,w,points,t=field()
    distractors=w.pixel_to_world(np.array([15,20,240,290]),np.array([220,200,40,120]))
    from astropy.table import vstack
    extra=catalogue(distractors)
    extra['source_id']+=100
    t=vstack([t,extra])
    points=np.vstack([points,[150,15]])
    result=solve_astrometry(points,t,center,'2026-03-20',(256,320),scale_hint=.4)
    assert len(result.matches)==9
    assert 10 not in result.matches['image_index']


def test_three_stars_are_allowed_but_flagged_and_collinear_rejected():
    center,w,points,t=field(n=3,noise=0)
    result=solve_astrometry(points,t,center,'2026-03-20',(256,320))
    assert any('Fewer than six' in x for x in result.warnings)
    with pytest.raises(CalibrationError,match='non-collinear'):
        solve_astrometry([[0,0],[10,10],[20,20]],t,center,'2026-01-01',(50,50))


def test_faint_peak_on_bright_halo_manual_and_automatic():
    from pastrastack.astrometry import astrometric_centroid, find_astrometry_stars
    yy, xx = np.indices((160, 160))
    r2 = (xx-75)**2+(yy-76)**2
    image = 100+5500*np.exp(-r2/8)+200*np.exp(-r2/(2*14**2))
    image += 26*np.exp(-((xx-84.2)**2+(yy-110.4)**2)/3)
    image += np.random.default_rng(42).normal(0, .5, xx.shape)
    image[:, :5] = np.nan
    original = image.copy()
    primary = centroid(image, (75, 76))
    secondary = astrometric_centroid(image, (84, 112))
    points = find_astrometry_stars(image)
    assert len(points) == 2
    assert points[0] == primary
    assert points[1] == secondary
    np.testing.assert_allclose([secondary['x'], secondary['y']], [84.2, 110.4], atol=.1)
    assert .05 <= secondary['sigma_px'] < .5
    np.testing.assert_array_equal(image, original)


def test_compact_peak_rejects_artifacts_and_missing_pixels():
    from pastrastack.astrometry import _compact_peak, find_astrometry_stars
    import threading
    y, x = np.indices((51, 51))
    ramp = 100.+2*y+.5*x
    noise = np.random.default_rng(1).normal(size=x.shape)
    spike = ramp.copy()
    spike[25, 25] += 500
    halo = 300*np.exp(-((x-25)**2+(y-25)**2)/500)
    masked = 300*np.exp(-((x-25)**2+(y-25)**2)/4)
    masked[24, 25] = np.nan
    for image in (ramp, noise, spike, halo, masked, np.ones_like(ramp)):
        assert _compact_peak(image, (25, 25)) is None
    assert not find_astrometry_stars(spike)
    assert not find_astrometry_stars(np.full_like(ramp, np.nan))
    cancel = threading.Event()
    cancel.set()
    with pytest.raises(CalibrationError, match='cancelled'):
        find_astrometry_stars(ramp, cancel)


def test_centroid_and_drizzle_pixel_coordinates():
    y,x=np.indices((80,80))
    image=100+1000*np.exp(-((x-40.35)**2/5+(y-38.72)**2/7))
    c=centroid(image,[40,39])
    assert c['x']==pytest.approx(40.35,abs=.01)
    assert c['y']==pytest.approx(38.72,abs=.01)
    center,w,points,t=field(noise=0)
    normal=solve_astrometry(points,t,center,'2026-01-01',(256,320))
    fine=solve_astrometry(points*2,t,center,'2026-01-01',(512,640))
    assert fine.scale_arcsec==pytest.approx(normal.scale_arcsec/2,rel=1e-5)


def test_epoch_motion_covariance_and_missing_information():
    center,w,points,t=field()
    t['pmra']=np.full(len(t),100.)
    t['pmdec']=np.full(len(t),-50.)
    t['parallax']=np.full(len(t),10.)
    _,sky0,_,cov0=catalogue_at_epoch(t,'2016-01-01',center)
    _,sky1,_,cov1=catalogue_at_epoch(t,'2026-01-01',center)
    assert np.median(sky0.separation(sky1).arcsec)==pytest.approx(1.118,rel=.01)
    assert np.all(np.diagonal(cov1,axis1=1,axis2=2)>np.diagonal(cov0,axis1=1,axis2=2))
    del t['pmra']
    with pytest.raises(CalibrationError,match='missing pmra'):
        catalogue_at_epoch(t,'2026-01-01',center)


def test_ambiguity_is_not_reported_as_a_solution():
    from astropy.table import vstack
    center,w,points,t=field(n=5,noise=0)
    duplicate=catalogue(w.pixel_to_world(points[:,0]+40,points[:,1]+30))
    duplicate['source_id']+=100
    with pytest.raises(CalibrationError,match='Ambiguous'):
        solve_astrometry(points,vstack([t,duplicate]),center,'2026-03-20',(256,320))


def test_save_preserves_pixels_and_extensions_and_does_not_overwrite(tmp_path):
    center,w,points,t=field()
    result=solve_astrometry(points,t,center,'2026-01-01',(256,320))
    source=tmp_path/'stack.fits'
    data=np.arange(256*320,dtype=np.float32).reshape(256,320)
    fits.HDUList([fits.PrimaryHDU(data,w.to_header()),fits.ImageHDU(np.ones_like(data),name='WEIGHT')]).writeto(source)
    before=source.read_bytes()
    path=save_solution(source,result)
    assert source.read_bytes()==before
    with fits.open(path,checksum=True) as hdus:
        np.testing.assert_array_equal(hdus[0].data,data)
        assert hdus[0].header['ASTNMAT']==9
        assert len(hdus['ASTROMETRY'].data)==9
        assert 'WEIGHT' in hdus
        assert hdus[0].verify_checksum()==1
    with pytest.raises(FileExistsError): save_solution(source,result)


def test_coordinate_hints_follow_wcs_axis_order():
    header=fits.Header({'CTYPE1':'DEC--TAN','CTYPE2':'RA---TAN','CRVAL1':-25.,'CRVAL2':274.})
    assert field_hint(header).startswith('274.')
    c=resolve_field('13:29:52.7, +47:11:43')
    assert c.ra.deg==pytest.approx(202.4695833)
    with pytest.raises(CalibrationError): resolve_field('')


def test_gaia_response_cache_and_network_failure(tmp_path,monkeypatch):
    from io import BytesIO
    import pastrastack.gaia as gaia
    monkeypatch.setattr(gaia,'ENDPOINTS',tuple(e for e in gaia.ENDPOINTS if e != gaia.vizier.ENDPOINT))
    center,w,points,t=field()
    stream=BytesIO();t.write(stream,format='votable')
    calls=[]
    monkeypatch.setattr(gaia,'_download',lambda *args,**kw:(calls.append(args) or stream.getvalue()))
    first=query_gaia(center,cache_dir=tmp_path)
    second=query_gaia(center,cache_dir=tmp_path)
    assert len(calls)==1
    assert list(first['source_id'])==list(second['source_id'])
    monkeypatch.setattr(gaia,'_download',lambda *args,**kw:(_ for _ in ()).throw(OSError('offline')))
    with pytest.raises(CalibrationError,match='lookup failed'):
        query_gaia(center,radius_arcmin=31,cache_dir=tmp_path)


def test_large_consensus_can_reject_half_the_selected_candidates():
    center,w,points,t=field(noise=.02)
    false=np.random.default_rng(99).uniform([20,20],[300,230],size=(9,2))
    result=solve_astrometry(np.vstack([points,false]),t,center,'2026-03-20',(256,320))
    assert len(result.matches)==9
    assert max(result.matches['image_index'])==9


@pytest.mark.parametrize('parity', [-1, 1])
def test_extra_unmatched_clicks_do_not_raise_required_match_count(parity):
    center, w, points, t = field(parity=parity, n=4, noise=.02)
    false = np.array([[10, 10], [300, 240], [10, 240], [300, 10], [150, 15]])
    first = solve_astrometry(np.vstack([points, false[:2]]), t, center,
                             '2026-03-20', (256, 320))
    more = solve_astrometry(np.vstack([points, false]), t, center,
                            '2026-03-20', (256, 320))
    assert list(first.matches['image_index']) == [1, 2, 3, 4]
    assert list(more.matches['source_id']) == list(first.matches['source_id'])
    assert more.scale_arcsec == pytest.approx(first.scale_arcsec, abs=1e-10)
    assert more.north_deg == pytest.approx(first.north_deg, abs=1e-8)


@pytest.mark.parametrize('count,seed', [(20, 301), (20, 304), (30, 304)])
def test_dense_unrelated_fields_do_not_pass_with_small_chance_consensus(count, seed):
    from pastrastack.astrometry import match_stars
    rng = np.random.default_rng(seed)
    points = rng.uniform([0, 0], [3200, 2200], (count, 2))
    plane = rng.uniform(-1800, 1800, (510, 2))
    # These fields produce accidental four/five-star solutions when only the
    # minimum count and leave-one-out pixel residual are checked.
    with pytest.raises(CalibrationError, match='No consistent|Ambiguous'):
        match_stars(points, plane)


def test_random_field_is_rejected_and_cancel_is_respected():
    import threading
    center,w,points,t=field()
    random=np.random.default_rng(301).uniform([20,20],[300,230],size=(10,2))
    with pytest.raises(CalibrationError,match='No consistent'):
        solve_astrometry(random,t,center,'2026-03-20',(256,320))
    stop=threading.Event();stop.set()
    with pytest.raises(CalibrationError,match='cancelled'):
        solve_astrometry(points,t,center,'2026-03-20',(256,320),cancel=stop)


def test_north_angle_wrap_and_uncertainty_growth():
    center=SkyCoord(120*u.deg,-20*u.deg)
    rng=np.random.default_rng(5)
    points=rng.uniform(30,220,size=(7,2))
    theta=np.deg2rad(179.99)
    w=_wcs(np.array([.3*np.cos(theta),.3*np.sin(theta),0,0]),np.array([127.5,127.5]),1,center)
    t=catalogue(w.pixel_to_world(points[:,0],points[:,1]))
    low=solve_astrometry(points,t,center,'2026-01-01',(256,256),sigma_px=np.full(7,.05))
    high=solve_astrometry(points,t,center,'2026-01-01',(256,256),sigma_px=np.full(7,.5))
    assert high.north_std<1
    assert high.north_std>5*low.north_std
    assert high.scale_std>5*low.scale_std


def test_theme_handles_unfilled_selection_markers():
    pytest.importorskip("tkinter")
    pytest.importorskip("matplotlib")
    from weakref import WeakKeyDictionary
    from matplotlib.figure import Figure
    from matplotlib.colors import LinearSegmentedColormap
    from pastrastack.gui_theme import ObservationTheme
    theme=ObservationTheme.__new__(ObservationTheme)
    theme.artists=WeakKeyDictionary()
    from types import SimpleNamespace
    theme.root = SimpleNamespace(ui_font_scale=1.)
    theme.font_sizes = WeakKeyDictionary()
    theme.tick_font_sizes = WeakKeyDictionary()
    from pastrastack.gui_theme import PALETTES
    theme.palettes = PALETTES
    theme.enabled=True
    theme.cmap=LinearSegmentedColormap.from_list('test',['black','red'])
    fig=Figure();ax=fig.add_subplot()
    line,=ax.plot([1],[1],'o',mfc='none',mec='green')
    theme.figure(fig)
    theme.enabled=False;theme.figure(fig)
    assert line.get_markerfacecolor()=='none'
    assert line.get_markeredgecolor()=='green'


def test_missing_correlations_are_not_treated_as_zero_uncertainty():
    center,w,points,t=field()
    t['ra_dec_corr'][0]=np.nan
    filtered,sky,plane,cov=catalogue_at_epoch(t,'2026-01-01',center)
    assert len(filtered)==len(t)-1
    assert t['source_id'][0] not in filtered['source_id']


def test_faint_local_pattern_beyond_brightest_120_is_found():
    from pastrastack.astrometry import match_stars
    rng = np.random.default_rng(945)
    points = rng.uniform(0,200,(9,2))
    truth = points*.45 + [1300,800]
    # Bright stars elsewhere in the broad cone previously monopolized seeds.
    distractors = rng.uniform(-1000,1000,(300,2))
    plane = np.vstack([distractors,truth])
    pairs,parity = match_stars(points,plane)
    assert parity == 1
    np.testing.assert_array_equal(pairs,np.column_stack([np.arange(9),300+np.arange(9)]))


def test_wrong_header_scale_is_relaxed_without_changing_solution():
    center,w,points,t=field(noise=.02)
    normal=solve_astrometry(points,t,center,'2026-03-20',(256,320))
    wrong=solve_astrometry(points,t,center,'2026-03-20',(256,320),scale_hint=.1)
    assert wrong.scale_arcsec == pytest.approx(normal.scale_arcsec)
    np.testing.assert_array_equal(wrong.matches['source_id'],normal.matches['source_id'])


def test_photometry_resolves_only_strong_geometric_tie():
    from pastrastack.astrometry import match_stars
    rng=np.random.default_rng(902)
    points=rng.uniform(0,300,(8,2))
    plane=np.vstack([points*.4,points*.4+[200,300]])
    mags=np.array([10,14,12,16,11,15,13,17.])
    flux=10**(-.4*(mags-20))
    # Two identical constellations; brightness agrees only with the first.
    cat_mag=np.r_[mags,mags[::-1]]
    pairs,_=match_stars(points,plane,fluxes=flux,magnitudes=cat_mag)
    np.testing.assert_array_equal(pairs[:,1],np.arange(8))
    with pytest.raises(CalibrationError,match='Ambiguous'):
        match_stars(points,plane,fluxes=flux,magnitudes=np.r_[mags,mags])
    # Missing fluxes cannot manufacture certainty.
    with pytest.raises(CalibrationError,match='Ambiguous'):
        match_stars(points,plane,fluxes=np.full(8,np.nan),magnitudes=cat_mag)


def test_colour_dependent_brightness_does_not_remove_good_geometry():
    center,w,points,t=field()
    result=solve_astrometry(points,t,center,'2026-03-20',(256,320),
                            fluxes=np.arange(1,len(points)+1)**3)
    assert len(result.matches)==len(points)


@pytest.mark.parametrize('parity', [-1, 1])
def test_two_star_header_guided_fit_and_uncertainties(parity, tmp_path):
    from pastrastack.astrometry import header_orientation_hint
    center,w,points,t=field(parity=parity,n=2,noise=0)
    hint=header_orientation_hint(w.to_header())
    result=solve_astrometry(points,t,center,'2026-03-20',(256,320),orientation_hint=hint)
    assert len(result.matches)==2 and result.parity==parity
    assert result.scale_arcsec==pytest.approx(.4,rel=1e-5)
    expected_north=_metrics(w,np.array([159.5,127.5]))[1]
    assert abs((result.north_deg-expected_north+180)%360-180)<.001
    assert np.isnan(result.reduced_chi2)
    assert 0 < result.scale_std < .01 and 0 < result.north_std < 1
    assert np.isfinite(result.covariance).all()
    assert any('Two-star header-guided' in warning for warning in result.warnings)
    source=tmp_path/'source.fits'; destination=tmp_path/'calibrated.fits'
    pixels=np.zeros((256,320),dtype=np.float32)
    fits.writeto(source,pixels)
    save_solution(source,result,destination)
    with fits.open(destination) as hdus:
        assert hdus[0].header['ASTCHI2'] is None
        assert hdus[0].header['ASTNMAT']==2
        assert len(hdus['ASTROMETRY'].data)==2
        np.testing.assert_array_equal(hdus[0].data,pixels)


def test_two_star_match_refuses_unknown_orientation_and_ambiguous_pairs():
    from pastrastack.astrometry import header_orientation_hint
    from astropy.table import vstack
    center,w,points,t=field(n=2,noise=0)
    with pytest.raises(CalibrationError,match='needs a known pixel scale'):
        solve_astrometry(points,t,center,'2026-03-20',(256,320))
    hint=header_orientation_hint(w.to_header())
    duplicate=catalogue(w.pixel_to_world(points[:,0]+40,points[:,1]+30))
    duplicate['source_id']+=100
    with pytest.raises(CalibrationError,match='Ambiguous two-star'):
        solve_astrometry(points,vstack([t,duplicate]),center,'2026-03-20',(256,320),orientation_hint=hint)
    # A bad scale prior must never fall back to an arbitrary blind pair.
    with pytest.raises(CalibrationError,match='No two-star'):
        solve_astrometry(points,t,center,'2026-03-20',(256,320),orientation_hint=hint,scale_hint=4.)
    with pytest.raises(CalibrationError,match='distinct'):
        solve_astrometry([points[0],points[0]],t,center,'2026-03-20',(256,320),orientation_hint=hint)


def test_two_star_pair_in_larger_catalogue_and_source_hint_sampling():
    from pastrastack.astrometry import header_orientation_hint
    from astropy.table import vstack
    center,w,points,t=field(n=2,noise=0)
    extra=catalogue(w.pixel_to_world([5000.,8000.],[-5000.,-8000.]))
    extra['source_id']+=100
    header=fits.Header({'OUTSCALE':.5})
    hint=header_orientation_hint(header,w.to_header())
    original=header_orientation_hint(w.to_header())
    np.testing.assert_allclose(hint,original*.5)
    output=w.to_header(); output['OUTSCALE']=.5
    np.testing.assert_allclose(header_orientation_hint(output,w.to_header()),original)
    output['ASTMODE'] = 'SCALE'
    assert header_orientation_hint(output, w.to_header()) is None
    assert header_orientation_hint(header, output) is None
    result=solve_astrometry(points*2,vstack([extra,t]),center,'2026-03-20',(512,640),orientation_hint=hint)
    assert result.scale_arcsec==pytest.approx(.2,rel=1e-5)
    np.testing.assert_array_equal(result.matches['source_id'],t['source_id'])
    assert header_orientation_hint(fits.Header({'RA':202.,'DEC':47.})) is None


@pytest.mark.parametrize('strict_count, expected_calls', [(9, [False]), (0, [False, True]), (3, [False, True])])
def test_gaia_retry_only_after_failed_standard_match(monkeypatch, strict_count, expected_calls):
    from pastrastack import gaia
    center, _, points, table = field()
    table['ruwe'][strict_count:] = 1.5
    table['ruwe'][-1] = 1.8
    calls = []

    def query(*args, relaxed, **kwargs):
        calls.append(relaxed)
        return table

    monkeypatch.setattr(gaia, 'query_gaia', query)
    result = gaia.match_gaia(points, center, '2026-03-20', (256, 320), 30, 18)
    assert calls == expected_calls
    assert len(result.matches) == 8
    assert result.scale_arcsec == pytest.approx(.4, abs=.001)
    assert result.catalogue_info.get('relaxed_matches', 0) == max(0, 8 - strict_count)
    assert ('RUWE < 1.8' in result.warnings[0]) == expected_calls[-1]


@pytest.mark.parametrize('n, error', [(2, 'few'), (6, 'ambiguous'), (6, 'cancelled')])
def test_gaia_no_relaxation_for_pair_or_other_errors(monkeypatch, n, error):
    from pastrastack import gaia
    center, _, points, _ = field(n=n)
    calls = []

    def query(*args, relaxed, **kwargs):
        calls.append(relaxed)
        raise (gaia.InsufficientSources if error == 'few' else CalibrationError)(error)

    monkeypatch.setattr(gaia, 'query_gaia', query)
    with pytest.raises(CalibrationError, match=error):
        gaia.match_gaia(points, center, '2026-03-20', (256, 320), 30, 18)
    assert calls == [False]


def test_gaia_recovers_small_field_in_crowded_cone(monkeypatch):
    from pastrastack import gaia
    center = SkyCoord(83.81875, -5.387222, unit='deg')
    points = np.array([(468, 697), (511, 403), (500, 560), (787, 405), (962, 243), (829, 891)])
    w = _wcs(np.array([.015, 0., 8., 0.]), np.array([511.5, 511.5]), -1, center)
    # Four real counterparts, two extra clicks, and a dense unrelated group
    # outside the camera footprint that defeats the broad chance-match check.
    xy = points[[0, 1, 4, 5]].astype(float)
    xy[0, 0] += .24
    outer = np.random.default_rng(42).normal(20000., 20., (125, 2))
    table = catalogue(w.pixel_to_world(*np.vstack([xy, outer]).T))
    table['ruwe'][:4] = 1.5
    calls = []

    def query(center, radius, magnitude, *, relaxed, **kwargs):
        calls.append((radius, relaxed))
        return table if relaxed else table[4:]

    monkeypatch.setattr(gaia, 'query_gaia', query)
    result = gaia.match_gaia(points, center, '2013-10-30', (1024, 1024), 30, 18)
    assert calls == [(30, False), (30, True)]
    assert result.catalogue_info['match_radius_arcmin'] == 1.
    assert result.catalogue_info['relaxed_matches'] == 4
    np.testing.assert_array_equal(result.matches['image_index'], [1, 2, 5, 6])
    assert result.scale_arcsec == pytest.approx(.015, abs=1e-5)
    assert any('central 1 arcmin' in note for note in result.warnings)


@pytest.mark.parametrize('count, expected', [(3, [136, 136]), (6, [136, 6, 136, 6])])
def test_gaia_focus_requires_four_clicks_and_full_footprint(monkeypatch, count, expected):
    from pastrastack import gaia
    center, w, points, _ = field(n=6, noise=0)
    # The stars are central, but this camera's corners fall outside 1 arcmin.
    xy = np.vstack([points, np.full((130, 2), 5000.)])
    table = catalogue(w.pixel_to_world(*xy.T))
    calls = []

    def solve(selected, catalog, *args, **kwargs):
        calls.append(len(catalog))
        if len(catalog) > 120:
            raise gaia.NoPatternMatch('wide search failed')
        return solve_astrometry(selected, catalog, *args, **kwargs)

    monkeypatch.setattr(gaia, 'query_gaia', lambda *args, **kwargs: table)
    monkeypatch.setattr(gaia, 'solve_astrometry', solve)
    with pytest.raises(gaia.NoPatternMatch, match='wide search failed'):
        gaia.match_gaia(points[:count], center, '2026-03-20', (256, 320), 30, 18)
    assert calls == expected


@pytest.mark.parametrize('parity', [-1, 1])
def test_provisional_pair_retains_both_mirrors_and_saves_no_default_sky(parity, tmp_path):
    from astropy.wcs import WCS
    from pastrastack.astrometry import header_orientation_hint
    from pastrastack.gui_measure import header_calibration
    center, w, points, t = field(parity=parity, n=2, noise=0)
    t['phot_g_mean_mag'] = [10., 12.]
    result = solve_astrometry(points, t, center, '2026-03-20', (256, 320),
                              scale_hint=.4, fluxes=[100., 100.*10**(-.8)])
    assert result.provisional and result.celestial_wcs is None
    assert result.scale_arcsec == pytest.approx(.4, rel=1e-5)
    assert result.alternate_wcs is not None
    expected = SkyCoord(t['ra'], t['dec'], unit='deg')
    for candidate in (result.wcs, result.alternate_wcs):
        assert max(candidate.pixel_to_world(*points.T).separation(expected).arcsec) < 1e-5
    assert result.wcs.pixel_to_world(0, 0).separation(result.alternate_wcs.pixel_to_world(0, 0)).arcsec > 1
    assert any('mirror parity is ambiguous' in x for x in result.warnings)
    assert any('relative brightness: image 2.00, Gaia G 2.00' in x for x in result.warnings)
    source = tmp_path/'source.fits'
    # Export must remove an old primary WCS, even if the caller ignored it.
    fits.writeto(source, np.zeros((256, 320)), w.to_header())
    saved = save_solution(source, result)
    h = fits.getheader(saved)
    assert h['ASTPROV'] and h['ASTMODE'] == 'SCALE' and h['ASTPAR'] == 0
    assert h['ASTNORTH'] is None and h['ASTCHI2'] is None
    assert not WCS(h).has_celestial
    assert WCS(h, key='A').has_celestial and WCS(h, key='B').has_celestial
    assert header_orientation_hint(h) is None
    assert header_calibration(h)[0] is None
    assert header_calibration(h)[1] == pytest.approx(.4, rel=1e-5)
    from pastrastack.measurement_batch import calibration_for
    loaded_wcs, refs, errors = calibration_for(saved, h)
    assert not loaded_wcs.has_celestial
    assert errors['provisional'] and errors['scale_only']
    assert list(refs['match_status']) == ['provisional', 'provisional']


def test_provisional_pair_compares_all_sources_and_brightness_assignments():
    from pastrastack.astrometry import match_stars
    points = [[0., 0.], [10., 0.]]
    # The first pair has the right separation but incompatible contrast.
    plane = [[0., 0.], [0., 10.], [50., 50.], [60., 50.]]
    pairs, _ = match_stars(points, plane, scale_hint=1., fluxes=[100., 10.],
                           magnitudes=[12., 12.1, 10., 12.5])
    np.testing.assert_array_equal(pairs, [[0, 2], [1, 3]])
    pairs, _ = match_stars(points, plane, scale_hint=1., fluxes=[10., 100.],
                           magnitudes=[12., 12.1, 10., 12.5])
    np.testing.assert_array_equal(pairs, [[0, 3], [1, 2]])
    with pytest.raises(CalibrationError, match='Ambiguous provisional'):
        match_stars(points, plane, scale_hint=1., fluxes=[100., 10.],
                    magnitudes=[10., 12.5, 10., 12.5])
    # Even one pair is ambiguous if its brightness cannot distinguish endpoints.
    with pytest.raises(CalibrationError, match='brightness assignments'):
        match_stars(points, plane[:2], scale_hint=1., fluxes=[100., 100.], magnitudes=[10., 10.1])


@pytest.mark.parametrize('flux', [None, [0., 1.], [np.nan, 1.], [np.inf, 1.], [-1., 1.]])
def test_provisional_pair_requires_measured_brightness(flux):
    from pastrastack.astrometry import match_stars
    with pytest.raises(CalibrationError, match='brightness measurements'):
        match_stars([[0., 0.], [10., 0.]], [[0., 0.], [0., 10.]], scale_hint=1.,
                    fluxes=flux, magnitudes=[10., 12.5])


@pytest.mark.parametrize('scale,mag', [(2., 12.5), (1., 14.)])
def test_provisional_pair_does_not_fall_back_after_mismatch(scale, mag):
    center, _, points, t = field(n=2, noise=0)
    t['phot_g_mean_mag'] = [10., mag]
    with pytest.raises(CalibrationError, match='No provisional two-star'):
        solve_astrometry(points, t, center, '2026-03-20', (256, 320),
                         scale_hint=.4*scale, fluxes=[100., 10.])


@pytest.mark.parametrize('relaxed', [False, True])
def test_hip28719_does_not_match_unrelated_gaia_pairs(relaxed):
    from pathlib import Path
    # Actual stack centroids/fluxes; the observation epoch is missing. These
    # are explicit trial epochs, never an inferred date from file creation.
    fixtures = Path(__file__).resolve().parent/'fixtures'
    name = 'hip28719-gaia-relaxed.ecsv' if relaxed else 'hip28719-gaia.ecsv'
    table = Table.read(fixtures/name)
    center = SkyCoord(90.9969755486, -35.1184586263, unit='deg')
    points = [[74.66476925134306, 76.32381604774136], [84.16404527557945, 110.55353888502316]]
    for epoch in ('2000-01-01', '2016-01-01', '2026-01-01'):
        with pytest.raises(CalibrationError, match='No provisional two-star.*1.081 arcsec'):
            solve_astrometry(points, table, center, epoch, (171, 176), scale_hint=.030433588,
                             fluxes=[122200.81629552513, 397.34263174148055], relaxed=relaxed)
