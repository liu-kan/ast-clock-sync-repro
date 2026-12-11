"""Tie handling of the timestamp sort in the frozen peer-cache detector.

BDSR-Async and BDSR-Async+ order cached edges by timestamp with `np.argsort(-ks_b)`
(src/constructive_observers.py, line 280), which uses NumPy's default sort. That sort is not
stable. Equal timestamps are common, and their order then depends on whether NumPy dispatches
the sort to its AVX2/AVX-512 code or to its scalar code, so the same inputs can give slightly
different BDSR-Async/Async+ results on different machines. The frozen 2026 outputs
(results_summary/external_2026_by_date.csv) match the stable order.

The frozen source file is not modified: its SHA-256 is locked in configs/external_2026_freeze.json.
`set_tie_order('stable')` instead makes every integer-key argsort inside that module stable at run
time. The only integer-key argsort there is the timestamp sort; the floating-point argsort of the
weighted median is left unchanged.
"""
import types

import numpy as _np

import constructive_observers as _co

COUNTS = {'timestamp_sorts': 0, 'default_differs': 0}


def reset_counts():
    COUNTS['timestamp_sorts'] = COUNTS['default_differs'] = 0


def set_tie_order(mode, count=False):
    """mode 'stable': stable order for integer keys; 'default': NumPy's default sort.
    With count=True, also count how often the default order differs from the stable one."""
    if mode not in ('stable', 'default'):
        raise ValueError(f'unknown tie order {mode!r}')
    if mode == 'default' and not count:
        _co.np = _np
        return
    proxy = types.ModuleType('numpy_tie_order_proxy')
    proxy.__dict__.update(_np.__dict__)

    def argsort(a, *args, **kwargs):
        arr = _np.asarray(a)
        if args or kwargs or arr.dtype.kind not in 'iu':
            return _np.argsort(a, *args, **kwargs)
        stable = _np.argsort(arr, kind='stable')
        if not count:
            return stable
        default = _np.argsort(arr)
        COUNTS['timestamp_sorts'] += 1
        COUNTS['default_differs'] += int(not _np.array_equal(default, stable))
        return stable if mode == 'stable' else default

    proxy.argsort = argsort
    _co.np = proxy
