"""Exact percentile reuse for immutable display arrays, with bounded memory."""
from collections import OrderedDict
import weakref

import numpy as np


class DisplayPercentiles:
    # Each viewer may retain sorted samples; large images use NumPy directly.
    MAX_BYTES = 32 * 1024**2

    def __init__(self):
        self._entries = OrderedDict()
        self._bytes = 0

    def _remove(self, key):
        _, values = self._entries.pop(key)
        self._bytes -= values.nbytes

    def percentile(self, data, percentiles):
        q = np.asarray(percentiles, dtype=float)
        if not np.isfinite(q).all() or np.any((q < 0) | (q > 100)):
            raise ValueError('Percentiles must be finite and between 0 and 100.')
        for key in list(self._entries):
            if self._entries[key][0]() is None:
                self._remove(key)
        key = id(data)
        cached = self._entries.get(key)
        if cached is not None and cached[0]() is data:
            self._entries.move_to_end(key)
            values = cached[1]
        else:
            values = np.ma.asarray(data).compressed()
            values = values[np.isfinite(values)]
            if not values.size:
                raise ValueError('The displayed stack contains no finite pixels.')
            # Keep live image entries instead of cycling them out when a
            # viewer also shows a small fit preview. Such cycling would sort
            # every image again on every slider movement.
            if self._bytes + values.size * 8 > self.MAX_BYTES:
                return np.percentile(values, q)
            values = np.asarray(values, dtype=float)
            values.sort()
            self._entries[key] = (weakref.ref(data), values)
            self._bytes += values.nbytes
        # NumPy's default linear quantile, without copying/partitioning the
        # entire sorted image for each slider movement.
        rank = (q / 100) * (len(values)-1)
        lower = np.floor(rank).astype(int)
        upper = np.minimum(lower+1, len(values)-1)
        fraction = rank-lower
        difference = values[upper]-values[lower]
        return np.where(fraction < .5, values[lower]+fraction*difference,
                        values[upper]-(1-fraction)*difference)
