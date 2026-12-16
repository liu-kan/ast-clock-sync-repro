"""Does NumPy's default argsort order ties like a stable sort on this machine?

Sorts 20,000 random small int64 arrays with ties (lengths 3-11, as for the cached-edge
timestamps) and counts how often the default order differs from the stable order, together with
the CPU features NumPy dispatches to. With NumPy 1.26 the orders differ only when AVX-512 is used;
with NumPy 2.3 and 2.4 they differ already with AVX2. Setting NPY_DISABLE_CPU_FEATURES (for
example "AVX512F AVX512_SKX AVX2") before starting Python removes the difference where NumPy
honours it.

  python prior_sensitivity/src/sort_tie_probe.py
"""
import os

import numpy as np

try:
    from numpy._core._multiarray_umath import __cpu_features__ as features
except ImportError:                       # NumPy 1.x
    from numpy.core._multiarray_umath import __cpu_features__ as features

rng = np.random.default_rng(0)
differ = 0
for _ in range(20000):
    a = rng.integers(0, 4, rng.integers(3, 12)).astype(np.int64)
    differ += np.argsort(-a).tolist() != np.argsort(-a, kind='stable').tolist()
print(f"NumPy {np.__version__}; NPY_DISABLE_CPU_FEATURES={os.environ.get('NPY_DISABLE_CPU_FEATURES', '')!r}")
print('dispatch features:', {k: v for k, v in features.items() if k in ('AVX2', 'AVX512F', 'AVX512_SKX', 'AVX512_ICL', 'ASIMD', 'SVE')})
print(f'default order differs from stable order in {differ} of 20000 arrays')
