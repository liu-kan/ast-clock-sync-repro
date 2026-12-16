"""Summary tables of the post hoc clock-prior sensitivity analysis (Section S20, Tables S22-S25).

Reads the per-run outputs of run_prior_sensitivity.py and residual_contrast.py from --dir and
writes summary.txt and the machine-readable tables behind Tables S22-S25 to --out-dir. With
--compare DIR it also checks every run against the per-run outputs in DIR (attainment equal,
continuous metrics within --tol) and exits non-zero on any difference.

  python prior_sensitivity/src/summarize_prior_sensitivity.py --dir prior_sensitivity/results
  python prior_sensitivity/src/summarize_prior_sensitivity.py --dir prior_sensitivity/results_repro --compare prior_sensitivity/results
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BATCHES = ['nominal_broadcast', 'nominal_precise_fit', 'dose_broadcast', 'dose_precise_fit', 'fault_scenarios']
KEY = ['date', 'system', 'variant', 'scenario', 'network', 'repetition', 'method']
METRICS = ['tail_mean_rmse_ns', 'post_fault_mean_rmse_ns', 'restricted_confirmation_s', 'detection_events', 'release_events']
ORDER = ['raw', 'fresh', 'frozen', 'aged24', 'precfit', 'precfit_aged']
EVENT = '2026-02-10'   # E14 clock event: the prior itself fails (Section S20)

pd.set_option('display.width', 240)
pd.set_option('display.max_rows', 500)


def load(d, name):
    return pd.read_csv(Path(d) / f'{name}.csv')


def write(df, path, index=False):
    df.to_csv(path, index=index, lineterminator='\n')
    print('wrote', path)


def summary_text(D, out):
    lines = []

    def emit(title, df):
        lines.append(f'\n## {title}\n')
        lines.append(df.to_string())

    nom = pd.concat([load(D, 'nominal_broadcast'), load(D, 'nominal_precise_fit')])
    e = nom[(nom.network == 'T0_geometry') & (nom.method == 'ea_adts')]
    emit('Full OMCO, T0 nominal: unattained runs per collapse date (of 3)',
         (3 - e.pivot_table(index='date', columns='variant', values='offline_attained', aggfunc='sum')[ORDER]).astype(int)
         .loc[lambda x: x.sum(axis=1) > 0])
    tot = e.groupby('variant').agg(runs=('offline_attained', 'size'), unattained=('offline_attained', lambda s: int((1 - s).sum())),
                                   mean_tail_ns=('tail_mean_rmse_ns', 'mean'), median_tail_ns=('tail_mean_rmse_ns', 'median')).loc[ORDER]
    emit('Full OMCO, T0 nominal: totals over 32 dates', tot.round(4))
    ex = nom[nom.date != EVENT]
    u = ex.assign(un=1 - ex.offline_attained).pivot_table(index=['network', 'method'], columns='variant', values='un', aggfunc='sum')[ORDER]
    emit(f'Nominal, all networks, excluding {EVENT}: unattained runs (93 per cell)', u[u.sum(axis=1) > 0].astype(int))
    for net in ('T0_geometry', 'T2_cap4'):
        s = ex[ex.network == net]
        emit(f'Nominal {net}, excluding {EVENT}: mean late-window RMSE (ns)',
             s.pivot_table(index='method', columns='variant', values='tail_mean_rmse_ns', aggfunc='mean')[ORDER].round(4))
    for name, lamcol in (('dose_broadcast', 3), ('dose_precise_fit', 4)):
        d = load(D, name)
        d['lam'] = d.variant.str[lamcol:].astype(float)
        emit(f'Dose-response {name}: unattained runs, T0 nominal, 11 collapse dates x 3 reps',
             (33 - d.pivot_table(index='method', columns='lam', values='offline_attained', aggfunc='sum')).astype(int))
    s = load(D, 'fault_scenarios')
    s = s[s.date != EVENT]
    for sc in ('storm_100', 'clock_jump', 'frequency_010', 'bias_5sigma'):
        x = s[s.scenario == sc]
        att = (x.pivot_table(index=['network', 'method'], columns='variant', values='offline_attained', aggfunc='mean') * 100).round(1)
        tl = x.pivot_table(index=['network', 'method'], columns='variant', values='tail_mean_rmse_ns', aggfunc='mean').round(4)
        post = x.pivot_table(index=['network', 'method'], columns='variant', values='post_fault_mean_rmse_ns', aggfunc='mean').round(4)
        t = pd.concat({'att%': att, 'tail_ns': tl, 'post_ns': post}, axis=1)
        if sc == 'clock_jump':
            for v in ('raw', 'frozen'):
                t[('conf_s', v)] = x[x.variant == v].groupby(['network', 'method']).restricted_confirmation_s.mean().round(1)
        emit(f'{sc}, excluding {EVENT} (93 runs per cell)', t)
    (Path(out) / 'summary.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print('wrote', Path(out) / 'summary.txt')


def tables(D, out):
    out = Path(out)
    # Table S22: residual contrast left by each prior (31 dates without the E14 event) and prior age
    # Age at the 12:00 window start, largest over satellites: from the selected records for the
    # held broadcast priors; time since the end of the fit interval for the precise fits; the
    # updated broadcast prior is renewed every epoch (>= 10 min by construction).
    r = load(D, 'residual_contrast')
    fit_age = {'precfit': 0.0, 'precfit_aged': 8.0}
    rows = []
    for v in ORDER:
        x = r[r.variant == v]
        y = x[x.date != EVENT].max_abs_slope_ns_per_epoch
        if v in ('frozen', 'aged24'):
            age = pd.to_numeric(x.max_prior_age_h, errors='coerce')
        else:
            age = pd.Series([fit_age.get(v, np.nan)])
        rows.append(dict(variant=v, dates=len(y), contrast_median_ns_per_30s=y.median(), contrast_max_ns_per_30s=y.max(),
                         contrast_min_ns_per_30s=y.min(), contrast_on_2026_02_10=float(x[x.date == EVENT].max_abs_slope_ns_per_epoch.iloc[0]),
                         prior_age_at_window_start_min_h=age.min(), prior_age_at_window_start_max_h=age.max()))
    write(pd.DataFrame(rows), out / 'table_S22_residual_contrast.csv')

    # Table S23: unattained nominal runs, every network x method x variant
    nom = pd.concat([load(D, 'nominal_broadcast'), load(D, 'nominal_precise_fit')])
    parts = []
    for scope, x in (('all_32_dates', nom), ('excluding_2026_02_10', nom[nom.date != EVENT])):
        g = x.assign(unattained=1 - x.offline_attained).groupby(['network', 'method', 'variant'])
        t = g.unattained.sum().unstack('variant')[ORDER].astype(int)
        t.insert(0, 'runs_per_cell', g.size().unstack('variant')[ORDER].iloc[:, 0])
        t.insert(0, 'scope', scope)
        parts.append(t.reset_index())
    write(pd.concat(parts), out / 'table_S23_nominal_unattained.csv')

    # Table S24: dose-response (lambda = 1 is the run without a prior, from nominal_broadcast)
    parts = []
    for name, series, lamcol in (('dose_precise_fit', 'precise_fit', 4), ('dose_broadcast', 'broadcast_frozen', 3)):
        d = load(D, name)
        d['lam'] = d.variant.str[lamcol:].astype(float)
        dates, methods = sorted(d.date.unique()), sorted(d.method.unique())
        raw = nom[(nom.variant == 'raw') & (nom.network == 'T0_geometry') & nom.date.isin(dates) & nom.method.isin(methods)]
        d = pd.concat([d, raw.assign(lam=1.0)])
        g = d.groupby(['method', 'lam'])
        parts.append(pd.DataFrame({'series': series, 'runs': g.size(), 'unattained': g.offline_attained.apply(lambda s: int((1 - s).sum()))})
                     .reset_index())
    write(pd.concat(parts)[['series', 'method', 'lam', 'runs', 'unattained']], out / 'table_S24_dose_response.csv')

    # Table S25: fault scenarios, every scenario x network x method x variant, 2026-02-10 excluded
    s = load(D, 'fault_scenarios')
    s = s[s.date != EVENT]
    g = s.groupby(['scenario', 'network', 'method', 'variant'])
    t = pd.DataFrame({'runs': g.size(), 'attainment_pct': g.offline_attained.mean() * 100,
                      'tail_mean_rmse_ns': g.tail_mean_rmse_ns.mean(), 'post_fault_mean_rmse_ns': g.post_fault_mean_rmse_ns.mean(),
                      'restricted_confirmation_s': g.restricted_confirmation_s.mean()}).reset_index()
    write(t, out / 'table_S25_fault_scenarios.csv')


def compare(D, ref, tol):
    bad = 0
    for name in BATCHES + ['residual_contrast', 'raw_contrast_three_systems']:
        a, b = load(D, name), load(ref, name)
        key = [k for k in KEY if k in a.columns] if name not in ('residual_contrast', 'raw_contrast_three_systems') else \
            (['date', 'variant'] if name == 'residual_contrast' else ['system', 'date'])
        m = a.merge(b, on=key, how='outer', suffixes=('', '_ref'), indicator=True)
        unmatched = int((m._merge != 'both').sum())
        m = m[m._merge == 'both']
        num = [c for c in a.columns if c not in key and pd.api.types.is_numeric_dtype(a[c])]
        worst, n_diff = 0.0, 0
        for c in num:
            x, y = m[c].astype(float), m[c + '_ref'].astype(float)
            both_nan = x.isna() & y.isna()
            d = (x - y).abs().where(~both_nan, 0.0).fillna(np.inf)
            worst = max(worst, float(d.max()))
            n_diff += int((d > (0 if c == 'offline_attained' else tol)).sum())
        txt = [c for c in a.columns if c not in key and c not in num]
        n_txt = sum(int((m[c].fillna('') != m[c + '_ref'].fillna('')).sum()) for c in txt)
        ok = unmatched == 0 and n_diff == 0 and n_txt == 0
        bad += not ok
        print(f"{'OK ' if ok else 'DIFF'} {name}: {len(m)} rows matched, {unmatched} unmatched, "
              f'{n_diff} numeric values beyond tolerance (max |diff| {worst:.3g}), {n_txt} text differences')
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dir', required=True, help='directory with the per-run outputs')
    ap.add_argument('--out-dir', help='where to write summary.txt and the tables (default: --dir)')
    ap.add_argument('--compare', help='reference directory of per-run outputs')
    ap.add_argument('--tol', type=float, default=1e-9, help='tolerance for continuous metrics in --compare')
    a = ap.parse_args()
    out = a.out_dir or a.dir
    Path(out).mkdir(parents=True, exist_ok=True)
    summary_text(a.dir, out)
    tables(a.dir, out)
    if a.compare:
        sys.exit(1 if compare(a.dir, a.compare, a.tol) else 0)


if __name__ == '__main__':
    main()
