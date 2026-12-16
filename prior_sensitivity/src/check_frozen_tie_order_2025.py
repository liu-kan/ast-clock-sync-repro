"""Check the tie order of the BDSR-Async/Async+ timestamp sort against the frozen 2025 outputs.

Reruns the 2025 reserved-date runs (4 dates x 3 constellations x 8 scenarios x 10 repetitions,
30 for mixed stress, = 1,200 inputs, x 5 networks) of
  - BDSR-Async as in src/run_extension_study.py (6,000 runs), compared run by run with
    results/extension_study/metrics.csv, and
  - BDSR-Async+ as in src/run_reserved_2025_extended_methods.py (6,000 runs), compared cell by
    cell (40 network x scenario cells) with results_summary/reserved_2025_extended_methods.csv.
It also counts how often NumPy's default argsort orders the cached timestamps differently from a
stable sort on this machine (see tie_order.py). Needs the prepared 2025 reserved products
(<proc-dir>/code_reserved/, see the main README).

  python prior_sensitivity/src/check_frozen_tie_order_2025.py --tie-order stable
  python prior_sensitivity/src/check_frozen_tie_order_2025.py --tie-order default

Shipped results (prior_sensitivity/results/tie_order_check/, Linux, Intel CPU with AVX-512,
NumPy 2.3.5): stable reproduces all 6,000 BDSR-Async runs and all 40 BDSR-Async+ cells; default
changes 341 BDSR-Async runs (2 attainment outcomes) and 3 BDSR-Async+ cells (1 attainment count).
"""
import argparse
import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path[:0] = [str(HERE), str(ROOT / 'src'), str(ROOT / 'baseline/experiment'), str(ROOT)]

import numpy as np                                         # noqa: E402
import pandas as pd                                        # noqa: E402
from constructive_observers import run as constructive_run  # noqa: E402
from formal_study import construct_observations, SYSTEMS    # noqa: E402
from product_observations import topology                   # noqa: E402
from dynamic_link_transport import simulate_delivery        # noqa: E402
from run_validation_selection import evaluate               # noqa: E402
from aerospace_metrics_helper import compute_aerospace_metrics  # noqa: E402
import tie_order                                            # noqa: E402

PROTO = json.loads((ROOT / 'configs/dynamic_development_protocol.json').read_text(encoding='utf-8'))
DESIGN = json.loads((ROOT / 'configs/final_study_design.json').read_text(encoding='utf-8'))
CFG = PROTO['base_configuration']
SCALE = float(CFG['public_protocol']['reference_ns'])
KEYS = ['date', 'system', 'scenario', 'repetition', 'network', 'method']
_PROC = {}


def init_worker(proc_dir, mode):
    _PROC['dir'] = Path(proc_dir)
    tie_order.set_tie_order(mode, count=True)


def task(args):
    date, system, case, rep = args
    day = date.replace('-', '')
    with np.load(_PROC['dir'] / f'{day}_{system}.npz', allow_pickle=False) as f:
        product = {k: f[k] for k in ('x', 'time_s', 'positions_km', 'satellites')}
    pairs, visible, distance = topology(product['positions_km'], CFG['public_protocol']['neighbors'], 6371.0)
    seed_day = int(day) * 10 + SYSTEMS[system]
    raw = construct_observations(CFG, seed_day, case, rep, product)
    du = np.random.default_rng(np.random.SeedSequence([CFG['experiment_seed'], seed_day, rep, 260])).random(visible.shape)
    zeros = np.zeros_like(raw['sigma'])
    common = dict(date=date, system=system, scenario=case['name'], repetition=rep)
    rows = []
    for network, mode in PROTO['modes'].items():
        deliv = simulate_delivery(pairs, raw['x'].shape[1], raw['time_s'], visible, distance,
                                  raw['available'], raw['z'], raw['sigma'], mode, du)
        avail = deliv['available']
        # BDSR-Async, 2025 extension: undelayed measurements on the delivered links
        obs = dict(ij=raw['ij'], time_s=raw['time_s'], available=avail, z=np.where(avail, raw['z'], np.nan) / SCALE,
                   sigma=np.where(avail, raw['sigma'], np.nan) / SCALE, geom=zeros, hw=zeros)
        tie_order.reset_counts()
        res = constructive_run(obs, CFG, 'bdsr_async', compute_spectral=False)
        _, v = evaluate(res['estimate'] * SCALE, raw['x'], raw['time_s'], CFG)
        rows.append(dict(common, network=network, method='bdsr_async', tail_mean_rmse_ns=v['tail_mean_rmse_ns'],
                         post_fault_mean_rmse_ns=v['post_fault_mean_rmse_ns'], offline_attained=int(v['offline_attained']),
                         restricted_confirmation_s=v['restricted_confirmation_s'], **tie_order.COUNTS))
        # BDSR-Async+, 2025 extended methods: delivered (delayed) measurements
        obs = dict(ij=pairs, time_s=raw['time_s'], available=avail, z=deliv['z'] / SCALE, sigma=deliv['sigma'] / SCALE,
                   geom=np.zeros_like(deliv['sigma']), hw=np.zeros_like(deliv['sigma']))
        tie_order.reset_counts()
        res = constructive_run(obs, CFG, 'bdsr_async_plus')
        v = compute_aerospace_metrics(res['estimate'] * SCALE, raw['x'], raw['time_s'], CFG, extra_result=res,
                                      compute_stability=False)
        rows.append(dict(common, network=network, method='bdsr_async_plus', tail_mean_rmse_ns=v['tail_mean_rmse_ns'],
                         post_fault_mean_rmse_ns=v['post_fault_mean_rmse_ns'], offline_attained=int(v['offline_attained']),
                         restricted_confirmation_s=v['restricted_confirmation_s'], **tie_order.COUNTS))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--tie-order', choices=['stable', 'default'], default='stable')
    ap.add_argument('--proc-dir', default=str(ROOT / 'data/processed'),
                    help='prepared products: <proc-dir>/code_reserved/')
    ap.add_argument('--out-dir', default=str(ROOT / 'prior_sensitivity/results_repro/tie_order_check'))
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--tol-ns', type=float, default=1e-9)
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    dates = sorted(json.loads((ROOT / 'configs/test_split.json').read_text(encoding='utf-8'))['reserved_test'])
    tasks = [(d, s, c, r) for d in dates for s in ('gps', 'galileo', 'bds3')
             for c in DESIGN['scenarios'] for r in range(c['repetitions_per_date_system'])]
    print(f'{len(tasks)} inputs ({len(dates)} dates), tie order {a.tie_order}, {a.workers} workers', flush=True)
    rows = []
    with ProcessPoolExecutor(a.workers, initializer=init_worker,
                             initargs=(str(Path(a.proc_dir) / 'code_reserved'), a.tie_order)) as ex:
        for r in ex.map(task, tasks, chunksize=4):
            rows += r
    runs = pd.DataFrame(rows).sort_values(KEYS).reset_index(drop=True)
    runs.to_csv(out / f'runs_2025_{a.tie_order}.csv', index=False, lineterminator='\n')

    # BDSR-Async: run by run
    fz = pd.read_csv(ROOT / 'results/extension_study/metrics.csv', encoding='utf-8-sig', float_precision='round_trip')
    fz = fz[fz.method == 'bdsr_async'].rename(columns={'day': 'date'})
    fz['date'] = pd.to_datetime(fz['date'].astype(str), format='%Y%m%d').dt.strftime('%Y-%m-%d')
    ra = runs[runs.method == 'bdsr_async']
    m = ra.merge(fz[KEYS + ['tail_mean_rmse_ns', 'offline_attained']], on=KEYS, suffixes=('', '_frozen'), validate='one_to_one')
    d_async = (m.tail_mean_rmse_ns - m.tail_mean_rmse_ns_frozen).abs()
    n_async = int((d_async <= a.tol_ns).sum())
    att_async = int((m.offline_attained == m.offline_attained_frozen).sum())

    # BDSR-Async+: cell by cell (as aggregate_summary in run_reserved_2025_extended_methods.py)
    cells = (runs[runs.method == 'bdsr_async_plus'].groupby(['network', 'scenario', 'method'], as_index=False)
             .agg(records=('offline_attained', 'count'), attained_count=('offline_attained', 'sum'),
                  tail_mean_ns=('tail_mean_rmse_ns', 'mean')))
    fz = pd.read_csv(ROOT / 'results_summary/reserved_2025_extended_methods.csv', float_precision='round_trip')
    fz = fz[fz.method == 'bdsr_async_plus']
    c = cells[['network', 'scenario', 'method', 'records', 'tail_mean_ns', 'attained_count']].merge(
        fz[['network', 'scenario', 'method', 'records', 'tail_mean_ns', 'attained_count']],
        on=['network', 'scenario', 'method'], suffixes=('', '_frozen'), validate='one_to_one')
    c['tail_abs_diff_ns'] = (c.tail_mean_ns - c.tail_mean_ns_frozen).abs()
    c['tail_equal'] = c.tail_abs_diff_ns <= a.tol_ns
    c['attained_equal'] = c.attained_count == c.attained_count_frozen
    c.to_csv(out / f'cells_2025_async_plus_{a.tie_order}.csv', index=False, lineterminator='\n')

    sorts = runs.groupby('method')[['timestamp_sorts', 'default_differs']].sum()
    for meth, s in sorts.iterrows():
        print(f'{meth}: default sort differs from stable in {s.default_differs:,} of {s.timestamp_sorts:,} timestamp sorts')
    print(f'BDSR-Async runs reproduced (|diff| <= {a.tol_ns:g} ns): {n_async}/{len(m)}; max diff {d_async.max():.3g} ns; '
          f'attainment equal {att_async}/{len(m)}')
    print(f'BDSR-Async+ cells reproduced: {int(c.tail_equal.sum())}/{len(c)}; max diff {c.tail_abs_diff_ns.max():.3g} ns; '
          f'attainment equal {int(c.attained_equal.sum())}/{len(c)}')
    ok = n_async == len(m) == 6000 and bool(c.tail_equal.all()) and len(c) == 40
    sys.exit(0 if a.tie_order == 'default' or ok else 1)


if __name__ == '__main__':
    main()
