"""Verify CDS column mapping, metadata, units, truncation and actual query routing."""
from io import BytesIO
from email.message import Message
import urllib.error
import urllib.parse

import numpy as np
import pytest
from astropy import units as u
from astropy.io.votable import from_table
from astropy.io.votable.tree import CooSys, Info

from pastrastack import gaia
from pastrastack import _gaia_vizier as vizier
from pastrastack.astrometry import CalibrationError, catalogue_at_epoch
from test_astrometry import field


def response():
    center, _, _, canonical = field()
    for i, name in enumerate(c for c in canonical.colnames if c.endswith('_corr')):
        canonical[name] = np.full(len(canonical), (i-5)*.01)
    for name, unit in vizier.UNITS.items(): canonical[name].unit = unit
    table = canonical[list(vizier.COLUMNS.values())].copy()
    table.rename_columns(list(vizier.COLUMNS.values()), list(vizier.COLUMNS))
    document = from_table(table)
    result = document.get_first_table(); result.name = 'I/355/gaiadr3'
    document.resources[0].coordinate_systems.append(CooSys(ID='Gaia2016', system='ICRS', epoch='2016.000'))
    for column in result.fields:
        if column.name in ('RA_ICRS', 'DE_ICRS'): column.ref = 'Gaia2016'
    return center, canonical, document


def serialize(document):
    stream = BytesIO(); document.to_xml(stream)
    return stream.getvalue()


def test_mapping_preserves_ids_positions_epoch_units_and_all_covariances():
    center, expected, document = response()
    table = gaia._parse_catalogue(serialize(document), vizier_field=(center,30,18))
    assert table['source_id'].dtype.kind == 'i'
    for name in gaia.COLUMNS.split(','):
        np.testing.assert_array_equal(table[name], expected[name])
    a = catalogue_at_epoch(expected, '2022-03-10', center)
    b = catalogue_at_epoch(table, '2022-03-10', center)
    np.testing.assert_array_equal(a[2], b[2])
    np.testing.assert_array_equal(a[3], b[3])


@pytest.mark.parametrize('bad', ['catalogue', 'epoch', 'frame', 'missing_column', 'missing_unit', 'bad_unit', 'overflow', 'error'])
def test_rejects_wrong_catalogue_epoch_schema_units_and_incomplete_results(bad):
    center, _, document = response()
    resource = document.resources[0]; table = document.get_first_table()
    if bad == 'catalogue': table.name = 'I/350/gaiaedr3'
    if bad == 'epoch': resource.coordinate_systems[0].epoch = '2000.000'
    if bad == 'frame': resource.coordinate_systems[0].system = 'eq_FK5'
    if bad == 'missing_column': next(f for f in table.fields if f.name == 'RADEcor').name = 'other'
    if bad == 'missing_unit': next(f for f in table.fields if f.name == 'e_RA_ICRS').unit = None
    if bad == 'bad_unit': next(f for f in table.fields if f.name == 'pmRA').unit = u.km
    if bad in ('overflow', 'error'):
        resource.infos.append(Info(name='QUERY_STATUS', value=bad.upper()))
    with pytest.raises(CalibrationError):
        gaia._parse_catalogue(serialize(document), vizier_field=(center,30,18))


def test_filters_masked_motion_magnitude_ruwe_and_outside_cone():
    center, _, document = response()
    table = document.get_first_table()
    table.array.mask['pmRA'][0] = True
    table.array['Gmag'][1] = 19
    table.array['RUWE'][2] = 1.4
    table.array['RA_ICRS'][3] = 180
    table.array['DE_ICRS'][3] = -60
    result = gaia._parse_catalogue(serialize(document), vizier_field=(center,30,18))
    assert len(result) == 5
    assert np.all(np.diff(result['phot_g_mean_mag']) >= 0)


def test_vizier_fallback_is_cached_and_tried_before_slow_tap_mirrors(tmp_path, monkeypatch):
    monkeypatch.setattr(gaia, 'ENDPOINTS', (gaia.ENDPOINTS[1], vizier.ENDPOINT, gaia.ENDPOINTS[2]))
    center, canonical, document = response()
    calls = []
    raw = serialize(document)
    gaia._COOLDOWNS.clear()
    def download(url, data=None):
        calls.append((url,data))
        if url == gaia.ENDPOINTS[0]:
            headers = Message(); headers['Retry-After'] = '600'
            raise urllib.error.HTTPError(url,429,'busy',headers,BytesIO())
        assert url.startswith(vizier.ENDPOINT+'?')
        assert data is None
        params = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)
        assert params['-source'] == ['I/355/gaiadr3']
        assert params['-out.max'] == ['5001']
        assert params['Gmag'] == ['<=18.0000'] and params['RUWE'] == ['<1.4']
        assert params['-out'] == [','.join(vizier.COLUMNS)]
        assert params['-sort'] == ['Gmag']
        return raw
    monkeypatch.setattr(gaia,'_download',download)
    try:
        result = gaia.query_gaia(center,cache_dir=tmp_path)
        assert len(calls) == 2
        assert result.meta['endpoint'] == vizier.ENDPOINT
        again = gaia.query_gaia(center,cache_dir=tmp_path)
        assert len(calls) == 2
        np.testing.assert_array_equal(again['source_id'],canonical['source_id'])
    finally: gaia._COOLDOWNS.clear()


def test_compatible_units_are_converted_before_epoch_propagation():
    center, expected, document = response()
    table = document.get_first_table()
    table.array['e_RA_ICRS'] /= 1000
    next(f for f in table.fields if f.name == 'e_RA_ICRS').unit = u.arcsec
    result = gaia._parse_catalogue(serialize(document), vizier_field=(center,30,18))
    np.testing.assert_allclose(result['ra_error'], expected['ra_error'], rtol=1e-14)
    assert result['ra_error'].unit == u.mas


def test_relaxed_query_has_separate_cache_and_vizier_cut(tmp_path, monkeypatch):
    center, canonical, document = response()
    document.get_first_table().array['RUWE'][0] = 1.5
    raw = serialize(document)
    calls = []

    def download(url):
        calls.append(urllib.parse.parse_qs(urllib.parse.urlparse(url).query)['RUWE'][0])
        return raw

    monkeypatch.setattr(gaia, 'ENDPOINTS', (vizier.ENDPOINT,))
    monkeypatch.setattr(gaia, '_download', download)
    for relaxed, radius in [(False, 30), (True, 20), (False, 10), (True, 10)]:
        result = gaia.query_gaia(center, radius, 18, cache_dir=tmp_path, relaxed=relaxed)
        assert len(result) == len(canonical) - int(not relaxed)
        assert result.meta['ruwe_limit'] == (1.8 if relaxed else 1.4)
    assert calls == ['<1.4', '<1.8']
