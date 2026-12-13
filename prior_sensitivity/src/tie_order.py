"""Tie handling of the timestamp sort in the peer-cache detector of BDSR-Async and BDSR-Async+.

Both methods order cached edges by timestamp (src/constructive_observers.py, line 280). The frozen
code (src/frozen_historical/constructive_observers_frozen_20261203.py) used `np.argsort(-ks_b)`,
NumPy's default sort, which is not stable. Equal timestamps are common, and their order then
depends on whether NumPy dispatches the sort to its AVX2/AVX-512 code or to its scalar code, so
the same inputs could give slightly different BDSR-Async/Async+ results on different machines.
The active file sorts with kind='stable'; this is the only change to it. The frozen 2025 and 2026
outputs match the stable order (check_frozen_tie_order.py, check_frozen_tie_order_2025.py).

`set_tie_order('stable')` leaves the active code unchanged. `set_tie_order('default')` emulates the
frozen code on this machine: the integer-key timestamp sort uses NumPy's default sort again. The
floating-point argsort of the weighted median is not touched. With count=True, both modes count
the timestamp sorts and how often the default order differs from the stable one.
"""
import types

import numpy as _np

import constructive_observers as _co

COUNTS = {'timestamp_sorts': 0, 'default_differs': 0}


def reset_counts():
    COUNTS['timestamp_sorts'] = COUNTS['default_differs'] = 0


def set_tie_order(mode, count=False):
    """mode 'stable': the active code (stable timestamp sort); 'default': NumPy's default sort, as in
    the frozen code. With count=True, also count how often the default order differs from the stable one."""
    if mode not in ('stable', 'default'):
        raise ValueError(f'unknown tie order {mode!r}')
    if mode == 'stable' and not count:
        _co.np = _np
        return
    proxy = types.ModuleType('numpy_tie_order_proxy')
    proxy.__dict__.update(_np.__dict__)

    def argsort(a, *args, **kwargs):
        arr = _np.asarray(a)
        # the timestamp sort: integer keys, called as argsort(keys) (frozen) or argsort(keys, kind='stable')
        if args or kwargs not in ({}, {'kind': 'stable'}) or arr.dtype.kind not in 'iu':
            return _np.argsort(a, *args, **kwargs)
        stable = _np.argsort(arr, kind='stable')
        default = _np.argsort(arr)
        if count:
            COUNTS['timestamp_sorts'] += 1
            COUNTS['default_differs'] += int(not _np.array_equal(default, stable))
        return stable if mode == 'stable' else default

    proxy.argsort = argsort
    _co.np = proxy
