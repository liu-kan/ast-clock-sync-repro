"""Post hoc clock-prior sensitivity runs (Supplementary Section S20; not part of the frozen protocol).

Question: do the nominal Full OMCO collapses persist when a satellite clock model (prior) known to
all nodes is removed from the reference clocks before the observers run?

Each run reuses the frozen 2026 runner (src/run_external_2026_study.py) unchanged: observer
dispatch, measurement generation, link transport and metrics. Only the product clock trajectory
x is replaced by the residual (CODE clock - prior), in the same gauge as the original preparation.
Measurement noise, contact masks, delays and fault draws depend only on (seed, date, system, rep),
so every run with a prior is paired with the run without one (variant 'raw').

Variants: raw (no prior), fresh / frozen / aged24 (Galileo broadcast clock), precfit /
precfit_aged (linear fit to the CODE final clock before the window), mix<lam> / pmix<lam>
(dose-response: only (1 - lam) of the frozen / precfit prior is removed; lam = 1 is raw).

Inputs: prepared 2025 and 2026 4-h products (data/processed/, see the main README), the CODE
final clock files (data/raw/, for the precise-fit variants) and the broadcast navigation files
(data/raw/broadcast_navigation/, see download_broadcast_navigation.py).

Examples (from the package root):
  python prior_sensitivity/src/run_prior_sensitivity.py --batch all --workers 12 --out-dir prior_sensitivity/results_repro
  python prior_sensitivity/src/run_prior_sensitivity.py --dates 2025-07-10 --variants raw frozen --networks T0_geometry --out one_date.csv
"""
import argparse
import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path[:0] = [str(HERE), str(ROOT / 'src'), str(ROOT / 'baseline/experiment'), str(ROOT)]

import numpy as np                                         # noqa: E402
import run_external_2026_study as R                         # noqa: E402
from product_observations import topology                   # noqa: E402
from formal_study import construct_observations, SYSTEMS    # noqa: E402
from dynamic_link_transport import simulate_delivery        # noqa: E402
from aerospace_metrics_helper import compute_aerospace_metrics  # noqa: E402
import broadcast_clock_prior as bp                          # noqa: E402
import tie_order                                            # noqa: E402

FREEZE = json.loads((ROOT / 'configs/external_2026_freeze.json').read_text(encoding='utf-8'))
SPLIT = json.loads((ROOT / 'configs/test_split.json').read_text(encoding='utf-8'))
FOLDER = {**{d: 'code_development' for d in SPLIT['development']},
          **{d: 'code_validation' for d in SPLIT['validation']},
          **{d: 'code_reserved' for d in SPLIT['reserved_test']}}
for _d in FREEZE['dates_4h']:
    FOLDER[_d] = 'external_2026_4h'
ALL_DATES = sorted(FOLDER)                                   # 12 dates of 2025 and 20 of 2026
NETWORKS = ['T0_geometry', 'T1_cap4', 'T1_cap1', 'T2_cap4', 'T2_cap1']
# Dates on which Full OMCO fails all three nominal T0 runs without a prior.
COLLAPSE_DATES = ['2025-07-10', '2025-07-24', '2025-08-10', '2025-08-24', '2025-12-10', '2025-12-24',
                  '2026-01-24', '2026-02-10', '2026-03-10', '2026-03-24', '2026-05-10']
DOSE_METHODS = ['ea_adts', 'fixed', 'robust', 'recovery_huber', 'bdsr', 'bdsr_async_plus', 'rdif']
BATCHES = {
    'nominal_broadcast': dict(dates=ALL_DATES, variants=['raw', 'frozen', 'fresh', 'aged24'], scenarios=['normal'],
                              networks=NETWORKS, methods=None),
    'nominal_precise_fit': dict(dates=ALL_DATES, variants=['precfit', 'precfit_aged'], scenarios=['normal'],
                                networks=NETWORKS, methods=None),
    'dose_broadcast': dict(dates=COLLAPSE_DATES, variants=[f'mix{x}' for x in ('0.001', '0.003', '0.01', '0.03', '0.1', '0.3')],
                           scenarios=['normal'], networks=['T0_geometry'], methods=DOSE_METHODS),
    'dose_precise_fit': dict(dates=COLLAPSE_DATES, variants=[f'pmix{x / 10:.1f}' for x in range(2, 10)],
                             scenarios=['normal'], networks=['T0_geometry'], methods=DOSE_METHODS),
    'fault_scenarios': dict(dates=ALL_DATES, variants=['raw', 'frozen'],
                            scenarios=['storm_100', 'clock_jump', 'frequency_010', 'bias_5sigma'],
                            networks=NETWORKS, methods=None),
}
REPS = 3
FIELDS = ['date', 'system', 'variant', 'scenario', 'network', 'repetition', 'method', 'offline_attained',
          'tail_mean_rmse_ns', 'post_fault_mean_rmse_ns', 'restricted_confirmation_s', 'detection_events',
          'release_events']

_W = {}


def init_worker(proc_dir, raw_dir, nav_dir, tie_mode, count_ties=False):
    os.chdir(ROOT)
    _W.update(proc_dir=Path(proc_dir), raw_dir=Path(raw_dir), nav_dir=Path(nav_dir), count=count_ties)
    tie_order.set_tie_order(tie_mode, count=count_ties)
    R._init_worker(str(proc_dir))


def product_variant(date, system, variant, proc_dir, raw_dir, nav_dir):
    path = Path(proc_dir) / FOLDER[date] / f"{date.replace('-', '')}_{system}.npz"
    with np.load(path, allow_pickle=False) as f:
        prod = {k: f[k] for k in ('x', 'time_s', 'positions_km', 'satellites', 'clock_product_ns', 'gps_seconds_of_day')}
    info = {}
    if variant != 'raw':
        sats = [str(s) for s in prod['satellites']]
        prev = (np.datetime64(date) - np.timedelta64(1, 'D')).astype(str)
        recs_prev = bp.nav_records(nav_dir, prev) if variant == 'aged24' else []
        if variant.startswith('pmix'):      # dose-response on the broadcast-independent precise-fit prior
            base_variant, lam = 'precfit', float(variant[4:])
        elif variant.startswith('mix'):     # dose-response on the frozen broadcast prior
            base_variant, lam = 'frozen', float(variant[3:])
        else:
            base_variant, lam = variant, 0.0
        if base_variant in bp.FIT:
            p, info = bp.precise_prior(raw_dir, date, sats, prod['gps_seconds_of_day'], base_variant)
        else:
            p, info = bp.prior(bp.nav_records(nav_dir, date), recs_prev, date, sats, prod['gps_seconds_of_day'], base_variant)
        # Satellites without any usable record before the window (e.g. newly launched, not yet
        # broadcasting) stay uncompensated: conservative for the collapse question.
        p[:, ~np.isfinite(p).all(axis=0)] = 0.0
        prod['x'] = bp.residual_x(prod['clock_product_ns'], (1.0 - lam) * p)
    return {k: prod[k] for k in ('x', 'time_s', 'positions_km', 'satellites')}, info


def task(args):
    date, system, variant, scenario, rep, networks, methods = args
    cfg, proto, freeze, scale = R._G['cfg'], R._G['proto'], R._G['freeze'], R._G['scale']
    product, _ = product_variant(date, system, variant, _W['proc_dir'], _W['raw_dir'], _W['nav_dir'])
    seed_day = int(date.replace('-', '')) * 10 + SYSTEMS[system]
    pairs, visible, distance = topology(product['positions_km'], cfg['public_protocol']['neighbors'], 6371.0)
    raw = construct_observations(cfg, seed_day, R._G['scenarios'][scenario], rep, product)
    du = np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'], seed_day, rep, 260])).random(visible.shape)
    rows = []
    tie_order.reset_counts()
    for net in networks:
        deliv = simulate_delivery(pairs, raw['x'].shape[1], raw['time_s'], visible, distance,
                                  raw['available'], raw['z'], raw['sigma'], proto['modes'][net], du)
        obs_phys = dict(ij=pairs, time_s=raw['time_s'], available=deliv['available'], z=deliv['z'], sigma=deliv['sigma'],
                        geom=np.zeros_like(deliv['sigma']), hw=np.zeros_like(deliv['sigma']))
        obs_norm = dict(obs_phys, z=deliv['z'] / scale, sigma=deliv['sigma'] / scale)
        for m in methods:
            est, extra = R._run_method(m, obs_norm, obs_phys, cfg, scale, freeze, deliv=deliv, raw=raw)
            v = compute_aerospace_metrics(est, raw['x'], raw['time_s'], cfg, extra_result=extra, compute_stability=False)
            ev = extra.get('events') if isinstance(extra, dict) else None
            rows.append(dict(date=date, system=system, variant=variant, scenario=scenario, network=net, repetition=rep,
                             method=m, offline_attained=v['offline_attained'], tail_mean_rmse_ns=v['tail_mean_rmse_ns'],
                             post_fault_mean_rmse_ns=v['post_fault_mean_rmse_ns'],
                             restricted_confirmation_s=v['restricted_confirmation_s'],
                             detection_events=int((ev == 1).sum()) if ev is not None else '',
                             release_events=int((ev == 2).sum()) if ev is not None else ''))
    if _W['count']:
        for r in rows:
            r.update(tie_order.COUNTS)
    return rows


def sort_key(r):
    return (r['date'], r['system'], r['variant'], r['scenario'], r['network'], r['repetition'], r['method'])


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = sorted(rows, key=sort_key)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(f'wrote {len(rows)} rows to {path}', flush=True)


def run_tasks(tasks, a, count_ties=False):
    """tasks: list of (label, task_args). Returns {label: rows}."""
    out = {label: [] for label, _ in tasks}
    t0 = time.time()
    with ProcessPoolExecutor(a.workers, initializer=init_worker,
                             initargs=(a.proc_dir, a.raw_dir, a.nav_dir, a.tie_order, count_ties)) as ex:
        futs = {ex.submit(task, t): label for label, t in tasks}
        for i, f in enumerate(as_completed(futs), 1):
            out[futs[f]] += f.result()
            if i % max(1, len(tasks) // 40) == 0 or i == len(tasks):
                print(f'{i}/{len(tasks)} tasks, {time.time() - t0:.0f} s', flush=True)
    return out


def add_common(ap):
    ap.add_argument('--proc-dir', default=str(ROOT / 'data/processed'),
                    help='prepared products: <proc-dir>/{code_development,code_validation,code_reserved,external_2026_4h}/')
    ap.add_argument('--raw-dir', default=str(ROOT / 'data/raw'),
                    help='CODE final clock files for the precise-fit variants: <raw-dir>/{code_mgex_candidates,code_mgex_qc_sample,external_2026}/')
    ap.add_argument('--nav-dir', default=str(ROOT / 'data/raw/broadcast_navigation'),
                    help='broadcast navigation files (download_broadcast_navigation.py)')
    ap.add_argument('--tie-order', choices=['stable', 'default'], default='stable',
                    help='BDSR-Async/Async+ timestamp sort: stable (active code; reproduces the frozen 2026 '
                         'outputs and the shipped results) or default (NumPy default sort, as in the frozen code; '
                         'see tie_order.py)')
    ap.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) - 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--batch', nargs='+', choices=list(BATCHES) + ['all'],
                    help='predefined run sets of Section S20; each writes <out-dir>/<batch>.csv')
    ap.add_argument('--out-dir', default=str(ROOT / 'prior_sensitivity/results_repro'))
    ap.add_argument('--dates', nargs='+', help='custom run set (instead of --batch)')
    ap.add_argument('--systems', nargs='+', default=['galileo'])
    ap.add_argument('--variants', nargs='+', default=['raw', 'frozen', 'fresh', 'aged24'])
    ap.add_argument('--scenarios', nargs='+', default=['normal'])
    ap.add_argument('--reps', type=int, default=REPS)
    ap.add_argument('--networks', nargs='+', default=NETWORKS)
    ap.add_argument('--methods', nargs='+', default=None)
    ap.add_argument('--out', help='output CSV of a custom run set')
    add_common(ap)
    a = ap.parse_args()
    all_methods = FREEZE['methods']
    if a.batch:
        names = list(BATCHES) if 'all' in a.batch else a.batch
        tasks = [(b, (d, 'galileo', v, sc, r, BATCHES[b]['networks'], BATCHES[b]['methods'] or all_methods))
                 for b in names for d in BATCHES[b]['dates'] for v in BATCHES[b]['variants']
                 for sc in BATCHES[b]['scenarios'] for r in range(REPS)]
        print(f'{len(tasks)} tasks in {len(names)} batches, tie order {a.tie_order}, {a.workers} workers', flush=True)
        for label, rows in run_tasks(tasks, a).items():
            write_csv(Path(a.out_dir) / f'{label}.csv', rows)
    elif a.dates and a.out:
        methods = a.methods or all_methods
        tasks = [('custom', (d, s, v, sc, r, a.networks, methods)) for d in a.dates for s in a.systems
                 for v in a.variants for sc in a.scenarios for r in range(a.reps)]
        write_csv(a.out, run_tasks(tasks, a)['custom'])
    else:
        ap.print_help()


if __name__ == '__main__':
    main()
