import csv
from concurrent.futures import CancelledError
from pathlib import Path
import threading

import numpy as np
import pytest
from astropy.io import fits

from pastrastack.binary_psf import fit_binary
from pastrastack.multi_reference import ReferenceFit, measure_folder, review_notes, save_report, summarize


@pytest.fixture
def scene(tmp_path):
    y, x = np.indices((81, 81))
    def star(cx, cy):
        return np.exp(-((x-cx)**2+(y-cy)**2)/8)
    image = 40+2000*star(35,38)+600*star(43,41)
    header = fits.Header({'FILTER':'H','PIXSCALE':.013,'PSFX':40.,'PSFY':40.})
    source = tmp_path/'target.fits'
    fits.writeto(source, image, header)
    for i, width in enumerate((0, .03, .15)):
        fits.writeto(tmp_path/f'r{i}.fits', 20+3000*(star(40,40)+width*star(48,43)), header)
    return tmp_path, image, header, source, [(35,38),(43,41)], 'Close binary'


def test_independent_automatic_fits_and_report(scene):
    folder, image, header, source, components, kind = scene
    (folder/'broken.fits').write_bytes(b'bad data')
    wrong = header.copy()
    wrong['FILTER'] = 'J'
    fits.writeto(folder/'other.fit', image, wrong)
    # Hard links exercise duplicate detection without Windows symlink privileges.
    (folder/'same-target.fits').hardlink_to(source)
    calls = []
    rows = measure_folder(*scene, current_path=folder/'r0.fits', current_point=(40.,40.),
                          progress=lambda *args: calls.append(args))
    assert len(rows)==len(calls)==6
    assert 'Duplicate' in next(r.notes for r in rows if r.path.name=='same-target.fits')
    assert sum(r.included for r in rows)==3
    assert all(r.notes for r in rows if not r.included)
    values = []
    for row in rows:
        if row.included:
            fit = fit_binary(image, components, (40,40), psf_image=fits.getdata(row.path),
                             automatic=True, psf_scale_ratio=1.)
            values.append(fit.amplitudes[1]/fit.amplitudes[0])
            assert row.pairs['B/A']['brightness_ratio']==pytest.approx(values[-1])
            assert row.grade==fit.metadata['fit_quality']
    assert 'Current reference marker' in next(r.notes for r in rows if r.path.name=='r0.fits')
    summary, = summarize(rows)
    assert summary.median==pytest.approx(np.median(values))
    assert summary.median!=pytest.approx(np.mean(values))
    assert summary.high==pytest.approx(.3, abs=.001)
    assert summary.disagrees and 'disagree' in review_notes(rows)
    path = folder/'result.csv'
    save_report(path, rows, system_id='test', source=source, kind=kind, components=components)
    with path.open() as f:
        report = list(csv.DictReader(f))
    assert len(report)==7
    median = next(r for r in report if r['row_type']=='median')
    assert median['reference_count']=='3' and median['brightness_ratio_std']==''
    assert float(median['brightness_ratio'])==summary.median
    assert sum(r['status']=='rejected' for r in report)==3


def test_triple_statistics_exclusion_and_threshold(tmp_path):
    def row(i, a, b):
        ratios = {'B/A':a, 'C/A':b, 'C/B':b/a}
        return ReferenceFit(Path(str(i)), 'Unreliable' if i==3 else 'Good',
                            pairs={k:{'brightness_ratio':v} for k,v in ratios.items()},
                            details={'filter':'H'}, included=True)
    rows = [row(1, .195, .10), row(2, .205, .10), row(3, .60, .12)]
    ab, ac, bc = summarize(rows)
    assert ab.median==.205 and ab.mad==pytest.approx(.01)
    assert ac.median==.1 and bc.median==pytest.approx(.1/.205)
    assert '1 Unreliable' in review_notes(rows)
    rows[-1].included = False
    assert 'midpoint' in review_notes(rows)
    assert 'Unreliable' not in review_notes(rows)
    assert not summarize(rows)[0].disagrees
    rows[1].included = False
    assert not summarize(rows) and not summarize([])
    path = tmp_path/'report.csv'
    save_report(path, rows, system_id='test', source='target', kind='Real triple', components=[])
    with path.open() as f:
        report = list(csv.DictReader(f))
    assert all(r['row_type']=='reference' for r in report)
    assert sum(r['status']=='excluded' for r in report)==6


def test_cancel_discards_partial_output(scene):
    event = threading.Event()
    def progress(index, *_):
        if index == 1:
            event.set()
    with pytest.raises(CancelledError):
        measure_folder(*scene, cancel=event, progress=progress)


def test_empty_folder_and_unsupported_modes(scene, tmp_path):
    empty = tmp_path/'empty'
    empty.mkdir()
    with pytest.raises(ValueError, match='No reference'):
        measure_folder(empty, *scene[1:])
    with pytest.raises(ValueError, match='aperture'):
        measure_folder(*scene[:-1], 'Wide binary')
    with pytest.raises(ValueError, match='components'):
        measure_folder(*scene[:-1], 'Real triple')
