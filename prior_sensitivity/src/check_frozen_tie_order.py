"""Check the tie order of the BDSR-Async/Async+ timestamp sort against the frozen 2026 outputs.

Reruns the frozen 2026 Mixed-stress (storm_100) runs of BDSR-Async and BDSR-Async+ on T0, T1/4
and T2/4 (20 dates x 3 constellations x 3 repetitions = 1,080 runs) and compares the per-date
summaries (9 runs per cell, 120 cells) with results_summary/external_2026_by_date.csv, with the
stable sort of the active code or, with --tie-order default, with NumPy's default sort as in the
frozen code. It also counts how often the default order of the cached timestamps differs from the
stable order on this machine (see tie_order.py). check_frozen_tie_order_2025.py does the same for
the frozen 2025 outputs.

  python prior_sensitivity/src/check_frozen_tie_order.py --tie-order stable
  python prior_sensitivity/src/check_frozen_tie_order.py --tie-order default

Shipped results (prior_sensitivity/results/tie_order_check/, Linux, Intel CPU with AVX-512,
NumPy 2.3.5): stable reproduces all 120 cells; default reproduces 54, with identical attainment.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_prior_sensitivity as rp   # noqa: E402

METHODS = ['bdsr_async', 'bdsr_async_plus']
NETWORKS = ['T0_geometry', 'T1_cap4', 'T2_cap4']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out-dir', default=str(rp.ROOT / 'prior_sensitivity/results_repro/tie_order_check'))
    ap.add_argument('--tol-ns', type=float, default=1e-9)
    rp.add_common(ap)
    a = ap.parse_args()
    out = Path(a.out_dir)
    tasks = [('check', (d, s, 'raw', 'storm_100', r, NETWORKS, METHODS))
             for d in rp.FREEZE['dates_4h'] for s in ('gps', 'galileo', 'bds3') for r in range(rp.REPS)]
    rows = rp.run_tasks(tasks, a, count_ties=True)['check']
    rp.write_csv(out / f'runs_{a.tie_order}.csv', rows)

    runs = pd.DataFrame(sorted(rows, key=rp.sort_key))   # fixed row order: cell means do not depend on task completion order
    cells = (runs.groupby(['date', 'network', 'method'])
             .agg(runs=('tail_mean_rmse_ns', 'size'), tail_mean_ns=('tail_mean_rmse_ns', 'mean'),
                  attained_count=('offline_attained', 'sum'), restricted_confirmation_s=('restricted_confirmation_s', 'mean'))
             .reset_index())
    frozen = pd.read_csv(rp.ROOT / 'results_summary/external_2026_by_date.csv', float_precision='round_trip')
    frozen = frozen[(frozen.scenario == 'storm_100') & frozen.method.isin(METHODS) & frozen.network.isin(NETWORKS)]
    m = cells.merge(frozen[['date', 'network', 'method', 'records', 'tail_mean_ns', 'attained_count', 'restricted_confirmation_s']],
                    on=['date', 'network', 'method'], suffixes=('', '_frozen'), validate='one_to_one')
    m['tail_abs_diff_ns'] = (m.tail_mean_ns - m.tail_mean_ns_frozen).abs()
    m['tail_equal'] = m.tail_abs_diff_ns <= a.tol_ns
    m['attained_equal'] = m.attained_count == m.attained_count_frozen
    m.to_csv(out / f'cells_{a.tie_order}.csv', index=False, lineterminator='\n')
    # sort counts are per task (date, system, repetition) and repeated on each of its rows
    sorts = runs.groupby(['date', 'system', 'repetition'])[['timestamp_sorts', 'default_differs']].first().sum()
    print(f'tie order {a.tie_order}: default sort differs from stable in {sorts.default_differs:,} of '
          f'{sorts.timestamp_sorts:,} timestamp sorts on this machine')
    print(f'frozen per-date cells reproduced (|diff| <= {a.tol_ns:g} ns): {int(m.tail_equal.sum())}/{len(m)}; '
          f'max diff {m.tail_abs_diff_ns.max():.3g} ns; attainment equal {int(m.attained_equal.sum())}/{len(m)}')
    sys.exit(0 if a.tie_order == 'default' or m.tail_equal.all() else 1)


if __name__ == '__main__':
    main()
