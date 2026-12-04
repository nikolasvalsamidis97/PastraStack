"""Optional SIMBAD labels, matched by exact Gaia DR3 identifier, never proximity."""
import json
import re
import ssl
import threading
import urllib.parse
import urllib.request

import certifi

ENDPOINTS = (
    'https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
    'https://simbad.idia.ac.za/simbad/sim-tap/sync',
    'https://simbad.cds.unistra.fr/simbad/sim-tap/sync',
)
_CACHE = {}
_LOCK = threading.Lock()


def _download(endpoint, query):
    params = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='json', QUERY=query))
    request = urllib.request.Request(endpoint+'?'+params, headers={'User-Agent': 'PastraStack SIMBAD names'})
    with urllib.request.urlopen(request, timeout=10,
            context=ssl.create_default_context(cafile=certifi.where())) as response:
        raw = response.read(1_000_001)
    if len(raw) > 1_000_000:
        raise ValueError('SIMBAD response exceeds the name lookup limit.')
    return json.loads(raw)


def lookup_names(source_ids, *, cancel=None):
    """Return source-id strings mapped to SIMBAD names (empty if not catalogued).

    Successful responses are cached for this session. Failures are not cached;
    callers may retry later. No images or measured star positions are sent.
    """
    ids = list(dict.fromkeys(str(source_id) for source_id in source_ids))
    if any(not re.fullmatch(r'[1-9][0-9]{0,18}', source_id) for source_id in ids):
        raise ValueError('Expected integer Gaia DR3 source identifiers.')
    with _LOCK:
        names = {source_id: _CACHE[source_id] for source_id in ids if source_id in _CACHE}
    missing = [source_id for source_id in ids if source_id not in names]
    for start in range(0, len(missing), 100):
        batch = missing[start:start+100]
        aliases = {f'Gaia DR3 {source_id}': source_id for source_id in batch}
        quoted = ','.join("'"+alias+"'" for alias in aliases)
        query = ('SELECT ident.id AS gaia_id, basic.main_id AS main_id '
                 'FROM ident JOIN basic ON ident.oidref = basic.oid '
                 f'WHERE ident.id IN ({quoted})')
        for endpoint in ENDPOINTS:
            if cancel is not None and cancel.is_set():
                return names
            try:
                response = _download(endpoint, query)
                fields = [str(column['name']).lower() for column in response['metadata']]
                id_column, name_column = fields.index('gaia_id'), fields.index('main_id')
                found = {source_id: '' for source_id in batch}
                for row in response['data']:
                    alias = ' '.join(str(row[id_column]).split())
                    if alias in aliases and row[name_column] is not None:
                        source_id = aliases[alias]
                        name = ' '.join(str(row[name_column]).split())
                        if found[source_id] and found[source_id] != name:
                            raise ValueError('Ambiguous SIMBAD identifier mapping.')
                        found[source_id] = name
                names.update(found)
                with _LOCK:
                    _CACHE.update(found)
                break
            except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
                failure = exc
        else:
            raise OSError('SIMBAD name lookup unavailable.') from failure
    return names
