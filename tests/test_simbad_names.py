import threading
from unittest.mock import patch

import pytest

from pastrastack import simbad_names as names


@pytest.fixture(autouse=True)
def clear_cache():
    names._CACHE.clear()
    yield
    names._CACHE.clear()


def response(rows):
    return {'metadata': [{'name': 'gaia_id'}, {'name': 'main_id'}], 'data': rows}


def test_exact_cross_id_and_cache():
    source = '4053096388919082368'
    with patch.object(names, '_download', return_value=response([
        ['Gaia DR3 '+source, 'V*   V4641 Sgr'],
        ['Gaia DR3 999', 'Unrequested source'],
    ])) as fetch:
        result = names.lookup_names([source, '123'])
        assert result == {source: 'V* V4641 Sgr', '123': ''}
        assert names.lookup_names([source, '123']) == result
        assert fetch.call_count == 1
        assert "'Gaia DR3 4053096388919082368'" in fetch.call_args.args[1]


def test_fallback_and_failure_not_cached():
    with patch.object(names, '_download', side_effect=[OSError('timeout'), response([])]) as fetch:
        assert names.lookup_names(['123']) == {'123': ''}
        assert fetch.call_count == 2
    with patch.object(names, '_download', side_effect=ValueError('bad response')):
        with pytest.raises(OSError):
            names.lookup_names(['456'])
    assert '456' not in names._CACHE


def test_cancel_and_invalid_identifiers_make_no_requests():
    cancelled = threading.Event()
    cancelled.set()
    with patch.object(names, '_download') as fetch:
        assert names.lookup_names(['123'], cancel=cancelled) == {}
        for invalid in ["1' OR 1=1", '1.0', '0', '-1', '12345678901234567890']:
            with pytest.raises(ValueError):
                names.lookup_names([invalid])
        fetch.assert_not_called()


def test_does_not_cache_a_malformed_response_as_no_matches():
    with patch.object(names, '_download', return_value={'metadata': [], 'data': []}):
        with pytest.raises(OSError):
            names.lookup_names(['123'])
    assert not names._CACHE
