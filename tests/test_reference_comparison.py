import threading
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits

from pastrastack.binary_psf import fit_binary
from pastrastack.reference_comparison import (ReferenceComparison, compare_reference,
    fixed_options, reference_files, reference_point, score_comparison, assess_reference, reference_spread)


def images():
    y,x = np.indices((81,81))
    def star(cx,cy):
        return np.exp(-((x-cx)**2+(y-cy)**2)/8)
    return 40+2000*star(35,38)+600*star(43,41), 20+3000*star(40,40)


def test_spread_uses_comparable_fits_only_and_checks_every_triple_pair():
    def row(path, flux):
        return ReferenceComparison(path, fit=SimpleNamespace(amplitudes=flux), score=1.)
    a = row('a', [1., .2, .1])
    b = row('b', [1., .208, .096])
    unscored = row('other', [1., .9, .8])
    unscored.score = None
    rows = [a, unscored, ReferenceComparison('failed', error='rejected')]
    assert reference_spread(rows) is None
    spread = reference_spread([*rows, b])
    assert spread.count == 2 and spread.pair == 'C/B' and spread.disagrees
    assert spread.fraction == pytest.approx(.08)
    edge = reference_spread([row('a', [1., .195]), row('b', [1., .205])])
    assert not edge.disagrees


@pytest.mark.parametrize('original, expected', [('Good','Uncertain'), ('Uncertain','Unreliable'),
                                              ('Unreliable','Unreliable'), (None,'Uncertain')])
def test_reference_downgrade_preserves_measurements_and_export_warnings(original, expected):
    from pastrastack.binary_psf import measurement_table
    image, reference = images()
    fit = fit_binary(image, [(35,38),(43,41)], (40,40), psf_image=reference, radius=16)
    if original:
        note = 'Stable measurements.' if original == 'Good' else 'Check marker B.'
        fit.metadata.update(fit_quality=original, quality_notes=note)
        fit.warnings.insert(0, original+'. '+note)
    rows = [ReferenceComparison(str(i), fit=SimpleNamespace(amplitudes=[1., ratio]), score=1.)
            for i, ratio in enumerate([.03, .13])]
    assert assess_reference(fit, None) is fit
    result = assess_reference(fit, reference_spread(rows))
    assert result.metadata['fit_quality'] == expected
    assert result.positions is fit.positions and result.amplitudes is fit.amplitudes
    assert fit.metadata.get('fit_quality') == original
    table = measurement_table(result, system_id='check', system_type='Close binary', source='a.fits')
    assert table['status'][0] == 'review'
    assert 'B/A spread 125.0%' in table['quality_notes'][0]
    assert 'Good.' not in table['message'][0] and 'Stable measurements' not in table['message'][0]
    if original in ('Uncertain', 'Unreliable'):
        assert 'Check marker B.' in table['quality_notes'][0]


def test_folder_fits_and_held_marker_flux_recovery(tmp_path):
    image,reference = images()
    header = fits.Header({'FILTER':'H','PIXSCALE':.013,'PSFX':40.,'PSFY':40.})
    path = tmp_path/'reference.fits'
    fits.writeto(path,reference,header)
    points = np.array([[35.,38.],[43.,41.]])
    original = points.copy()
    baseline = fit_binary(image,points,(40,40),psf_image=reference,radius=16,
                          fit_radius=16,highpass_fwhm=10,fit_psf_width=True)
    row = compare_reference(path,image,header,tmp_path/'science.fits',points,'close_binary',fixed_options(baseline))
    assert not row.error
    assert row.fit.amplitudes[1]/row.fit.amplitudes[0] == pytest.approx(.3,abs=.001)
    np.testing.assert_array_equal(points,original)
    assert row.fit.highpass_fwhm == baseline.highpass_fwhm
    assert score_comparison([row]) is row
    assert row.score == pytest.approx(row.fit.rms)
    assert any('Original CCD position unavailable' in n for n in row.notes)
    # PSFX is a crop position and must never become a detector-position ranking.
    np.testing.assert_allclose(row.point,(40,40))


@pytest.mark.parametrize('bad_header', [{'FILTER':'J'}, {'INSTRUME':'wrong camera'}])
def test_incompatible_metadata_rejected(tmp_path,bad_header):
    image,reference = images()
    path = tmp_path/'reference.fits'
    fits.writeto(path,reference,fits.Header(bad_header))
    row = compare_reference(path,image,fits.Header({'FILTER':'H','INSTRUME':'NACO'}),
        tmp_path/'science.fits',[(35,38),(43,41)],'close_binary',{})
    assert row.error and row.fit is None


def test_missing_sampling_does_not_inherit_other_references_scale(tmp_path):
    image,reference = images()
    path = tmp_path/'reference.fits'
    fits.writeto(path,reference)
    options = dict(automatic=False,psf_radius=12,fit_radius=16,psf_scale_ratio=.5,
                   highpass_fwhm=10,search_radius=3,fit_psf_width=True)
    row = compare_reference(path,image,fits.Header(),tmp_path/'science.fits',
                            [(35,38),(43,41)],'close_binary',options)
    assert not row.error
    assert row.options['psf_scale_ratio'] == 1
    assert any('estimated from profiles' in note for note in row.notes)


def test_failed_and_cancelled_reference_does_not_hide_other_candidates(tmp_path):
    image,reference = images()
    path = tmp_path/'cube.fits'
    fits.writeto(path,reference[None])
    row = compare_reference(path,image,fits.Header(),tmp_path/'science.fits',[], 'close_binary',{})
    assert 'two-dimensional' in row.error
    path = tmp_path/'reference.fits'
    fits.writeto(path,reference)
    cancel = threading.Event(); cancel.set()
    row = compare_reference(path,image,fits.Header(),tmp_path/'science.fits',[(35,38),(43,41)],
        'close_binary',dict(psf_radius=16,fit_radius=16),cancel=cancel)
    assert 'cancelled' in row.error.lower()
    assert row.fit is None


def test_reference_locator_rejects_hot_pixel_and_bad_header():
    _,reference = images()
    reference[7,9] = 1e9
    point,_ = reference_point(reference,fits.Header())
    np.testing.assert_allclose(point,(40,40),atol=.01)
    with pytest.raises(ValueError,match='outside'):
        reference_point(reference,fits.Header({'PSFX':-1,'PSFY':40}))


def test_scores_use_same_pixels_and_refuse_unlike_filters():
    def result(data,hpf=10):
        return SimpleNamespace(residual=np.array(data),origin=(0,0),highpass_fwhm=hpf)
    a = ReferenceComparison('a',fit=result([[np.nan,2.],[2.,2.]]))
    b = ReferenceComparison('b',fit=result([[1000.,1.],[1.,1.]]))
    assert score_comparison([a,b]) is b
    assert (a.score,b.score) == (2.,1.)
    b.fit.highpass_fwhm = 0
    assert score_comparison([a,b]) is None
    assert a.score is None and b.score is None


def test_folder_scope_deduplicates_and_excludes_target(tmp_path):
    for name in ('target.fits','b.FITS','a.fit.gz','ignore.txt'):
        (tmp_path/name).touch()
    (tmp_path/'nested').mkdir()
    (tmp_path/'nested'/'raw.fits').touch()
    files = reference_files(tmp_path,target_path=tmp_path/'target.fits',current_path=tmp_path/'b.FITS')
    assert [p.name for p in files] == ['a.fit.gz','b.FITS']


def test_preview_needs_no_markers_sampling_or_previous_fit(tmp_path):
    image,reference=images()
    path=tmp_path/'reference.fits'
    fits.writeto(path,reference)
    row=compare_reference(path,image,fits.Header(),tmp_path/'science.fits',[],
                          'close_binary',None,preview_only=True)
    assert not row.error and row.fit is None and row.stamp is not None
    np.testing.assert_allclose(row.point,(40,40),atol=.01)


def test_comparison_can_start_without_an_existing_reference_fit(tmp_path):
    image,reference=images()
    path=tmp_path/'reference.fits'
    fits.writeto(path,reference)
    row=compare_reference(path,image,fits.Header(),tmp_path/'science.fits',[(35,38),(43,41)],
                          'close_binary',None)
    assert not row.error and row.fit is not None
    assert row.fit.amplitudes[1]/row.fit.amplitudes[0] == pytest.approx(.3,abs=.001)
    assert row.options['automatic'] is False


def test_current_same_image_reference_keeps_native_sampling_and_overlap_guard(tmp_path):
    image, reference = images()
    full = np.hstack((image, reference))
    path = tmp_path/'field.fits'
    fits.writeto(path, full)
    args = (path, full, fits.Header(), path, [(35, 38), (43, 41)], 'close_binary')
    row = compare_reference(*args, None, point=(121, 40), current=True)
    assert not row.error and row.options['psf_scale_ratio'] == 1.
    overlap = compare_reference(*args, row.options, point=(35, 38), current=True)
    assert overlap.fit is None and 'farther' in overlap.error
