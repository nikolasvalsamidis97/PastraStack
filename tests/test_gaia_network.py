"""Bounded Gaia failover, backoff and cancellation without live services."""
from email.message import Message
from email.utils import formatdate
from io import BytesIO
from types import SimpleNamespace
import threading
import urllib.error

import pytest
import numpy as np
from astropy.coordinates import SkyCoord

from pastrastack.astrometry import CalibrationError
import pastrastack.gaia as gaia
from test_astrometry import field


@pytest.fixture
def network(monkeypatch):
    clock = [0.]
    waits = []
    gaia._COOLDOWNS.clear()
    # Exercise the TAP retry policy independently of the VizieR schema adapter.
    monkeypatch.setattr(gaia, 'ENDPOINTS', tuple(e for e in gaia.ENDPOINTS if e != gaia.vizier.ENDPOINT))
    monkeypatch.setattr(gaia, 'time', SimpleNamespace(monotonic=lambda: clock[0], time=lambda: 1700000000.))
    def wait(delay, cancel):
        gaia._check_cancel(cancel)
        waits.append(delay)
        clock[0] += delay
    monkeypatch.setattr(gaia, '_wait_retry', wait)
    _, _, _, table = field()
    stream = BytesIO(); table.write(stream, format='votable')
    yield stream.getvalue(), waits, clock
    gaia._COOLDOWNS.clear()


def limited(endpoint, after=None, code=429):
    headers = Message()
    if after is not None: headers['Retry-After'] = str(after)
    return urllib.error.HTTPError(endpoint, code, 'busy', headers, BytesIO())


def test_fallback_keeps_same_query_and_caches_success(tmp_path, monkeypatch, network):
    raw, waits, _ = network
    calls = []
    def download(endpoint, payload):
        calls.append((endpoint, payload))
        if endpoint == gaia.ENDPOINTS[0]: raise limited(endpoint, 600)
        return raw
    monkeypatch.setattr(gaia, '_download', download)
    center = SkyCoord(202., 47., unit='deg')
    table = gaia.query_gaia(center, cache_dir=tmp_path)
    assert table.meta['endpoint'] == gaia.ENDPOINTS[1]
    assert len(calls) == 2 and calls[0][1] == calls[1][1]
    assert not waits
    assert len(gaia.query_gaia(center, cache_dir=tmp_path)) == len(table)
    assert len(calls) == 2


def test_last_mirror_is_tried_before_retrying_busy_servers(tmp_path, monkeypatch, network):
    raw, waits, _ = network
    calls = []
    def download(endpoint, payload):
        calls.append(endpoint)
        if endpoint != gaia.ENDPOINTS[-1]: raise limited(endpoint)
        return raw
    monkeypatch.setattr(gaia, '_download', download)
    result = gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path)
    assert calls == list(gaia.ENDPOINTS)
    assert result.meta['endpoint'] == gaia.ENDPOINTS[-1]
    assert not waits


def test_short_retry_after_is_respected_then_recovers(tmp_path, monkeypatch, network):
    raw, waits, clock = network
    calls, progress = [], []
    def download(endpoint, payload):
        calls.append((endpoint, clock[0]))
        if len(calls) <= len(gaia.ENDPOINTS): raise limited(endpoint, 7)
        return raw
    monkeypatch.setattr(gaia, '_download', download)
    gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path, progress=progress.append)
    assert len(calls) == len(gaia.ENDPOINTS)+1
    assert waits == [7.]
    assert calls[-1] == (gaia.ENDPOINTS[0], 7.)
    assert any('retrying' in value for value in progress)


def test_long_backoff_survives_repeated_clicks_without_sleeping(tmp_path, monkeypatch, network):
    _, waits, _ = network
    calls = []
    def download(endpoint, payload):
        calls.append(endpoint)
        raise limited(endpoint, 3600)
    monkeypatch.setattr(gaia, '_download', download)
    for _ in range(2):
        with pytest.raises(CalibrationError, match='services are busy'):
            gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path)
    assert calls == list(gaia.ENDPOINTS)
    assert not waits


def test_retries_are_bounded_and_do_not_create_cache_on_failure(tmp_path, monkeypatch, network):
    _, waits, _ = network
    calls = []
    def download(endpoint, payload):
        calls.append(endpoint)
        raise limited(endpoint, code=503)
    monkeypatch.setattr(gaia, '_download', download)
    with pytest.raises(CalibrationError, match='selected stars are retained'):
        gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path)
    assert calls == list(gaia.ENDPOINTS)*2
    assert sum(waits) == 5
    assert not list(tmp_path.iterdir())


def test_non_transient_http_errors_are_not_retried(tmp_path, monkeypatch, network):
    calls = []
    def download(endpoint, payload):
        calls.append(endpoint)
        raise limited(endpoint, code=403)
    monkeypatch.setattr(gaia, '_download', download)
    with pytest.raises(CalibrationError, match='lookup failed'):
        gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path)
    assert calls == list(gaia.ENDPOINTS)


def test_cancel_interrupts_backoff_and_stops_further_requests(tmp_path, monkeypatch, network):
    cancel = threading.Event()
    calls = []
    def download(endpoint, payload):
        calls.append(endpoint)
        raise limited(endpoint, 5)
    def wait(delay, event):
        event.set()
        gaia._check_cancel(event)
    monkeypatch.setattr(gaia, '_download', download)
    monkeypatch.setattr(gaia, '_wait_retry', wait)
    with pytest.raises(CalibrationError, match='cancelled'):
        gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path, cancel=cancel)
    assert calls == list(gaia.ENDPOINTS)


def test_wait_helper_wakes_on_cancel():
    cancel = threading.Event(); cancel.set()
    with pytest.raises(CalibrationError, match='cancelled'):
        gaia._wait_retry(10, cancel)


def test_http_query_error_includes_service_diagnostic(tmp_path, monkeypatch, network):
    def download(endpoint, payload):
        body = b'<VOTABLE><RESOURCE><INFO name="QUERY_STATUS" value="ERROR">Unknown table gaiadr3.gaia_source</INFO></RESOURCE></VOTABLE>'
        raise urllib.error.HTTPError(endpoint, 400, 'Bad Request', Message(), BytesIO(body))
    monkeypatch.setattr(gaia, '_download', download)
    with pytest.raises(CalibrationError, match='Unknown table gaiadr3.gaia_source'):
        gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path)


@pytest.mark.parametrize('count', [1, 5001])
def test_completed_query_with_wrong_coverage_does_not_retry_mirrors(tmp_path, monkeypatch, network, count):
    _, _, _, table = field()
    table = table[np.zeros(count, dtype=int)]
    stream = BytesIO(); table.write(stream, format='votable')
    calls = []
    def download(endpoint, payload):
        calls.append(endpoint)
        return stream.getvalue()
    monkeypatch.setattr(gaia, '_download', download)
    with pytest.raises(gaia.CatalogueCoverageError):
        gaia.query_gaia(SkyCoord(202., 47., unit='deg'), cache_dir=tmp_path)
    assert len(calls) == 1
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize('value,expected', [('12',12), ('0',0), ('bad',5), ('nan',5), (None,5),
    (formatdate(1700000060., usegmt=True),60)])
def test_retry_after_seconds_and_http_dates(value, expected, network):
    headers = Message()
    if value is not None: headers['Retry-After'] = value
    assert gaia._retry_delay(headers) == expected


def test_covering_cache_reuses_only_complete_deep_enough_cones(tmp_path,monkeypatch,network):
    raw,_,_=network
    center,_,_,_=field()
    calls=[]
    monkeypatch.setattr(gaia,'_download',lambda *a,**k:(calls.append(a) or raw))
    original=gaia.query_gaia(center,30,18,cache_dir=tmp_path)
    subset=gaia.query_gaia(center,5,17,cache_dir=tmp_path)
    assert len(calls)==1
    assert subset.meta['reused_cone']
    assert set(subset['source_id']) <= set(original['source_id'])
    # A deeper or wider request must still fetch its full catalogue.
    gaia.query_gaia(center,5,19,cache_dir=tmp_path)
    gaia.query_gaia(center,31,18,cache_dir=tmp_path)
    assert len(calls)==3
    # Partially overlapping cones are insufficient, even when some stars match.
    from astropy import units as u
    outside=center.directional_offset_by(0*u.deg,40*u.arcmin)
    gaia.query_gaia(outside,30,18,cache_dir=tmp_path)
    assert len(calls)==4


def test_two_source_catalogue_can_be_queried_and_cached(tmp_path, monkeypatch, network):
    _, _, _, table = field(n=2)
    stream = BytesIO(); table.write(stream, format='votable')
    calls=[]
    def download(endpoint,payload):
        calls.append(endpoint)
        return stream.getvalue()
    monkeypatch.setattr(gaia,'_download',download)
    center=SkyCoord(202.,47.,unit='deg')
    assert len(gaia.query_gaia(center,cache_dir=tmp_path))==2
    assert len(gaia.query_gaia(center,cache_dir=tmp_path))==2
    assert len(calls)==1
