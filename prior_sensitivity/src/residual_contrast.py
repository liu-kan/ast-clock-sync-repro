"""Frequency-offset contrast left by each prior variant (Table S22) and the raw contrast of all
three constellations (Section S20, limitations).

The contrast of a date is the largest absolute least-squares slope, over the 12:00-16:00 GPS
window, of a satellite phase taken relative to the epoch-wise constellation median
(ns per 30-s epoch).

  python prior_sensitivity/src/residual_contrast.py --out-dir prior_sensitivity/results_repro
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_prior_sensitivity as rp   # noqa: E402

VARIANTS = ['raw', 'frozen', 'fresh', 'aged24', 'precfit', 'precfit_aged']
SYSTEMS = ['gps', 'galileo', 'bds3']


def slopes(x):
    """Least-squares slope of each satellite's median-relative phase, ns per 30-s epoch."""
    k = np.arange(x.shape[0], dtype=float)
    k -= k.mean()
    ph = x[:, :, 0] - np.median(x[:, :, 0], axis=1, keepdims=True)
    return (k @ (ph - ph.mean(0))) / (k @ k)


def write(path, rows):
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(f'wrote {len(rows)} rows to {path}', flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out-dir', default=str(rp.ROOT / 'prior_sensitivity/results_repro'))
    rp.add_common(ap)
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    def product(d, system, v):
        return rp.product_variant(d, system, v, a.proc_dir, a.raw_dir, a.nav_dir)

    rows = []
    for d in rp.ALL_DATES:
        raw_x = product(d, 'galileo', 'raw')[0]['x']
        raw_sl = slopes(raw_x)
        for v in VARIANTS:
            prod, info = product(d, 'galileo', v)
            sats = [str(s) for s in prod['satellites']]
            sl = slopes(prod['x'])
            steps = np.abs(np.diff(prod['x'][:, :, 0], axis=0)).max()
            j = int(np.argmax(np.abs(sl)))
            rows.append(dict(
                date=d, variant=v, nodes=len(sats), max_abs_slope_ns_per_epoch=float(np.abs(sl).max()), max_slope_sat=sats[j],
                p90_abs_slope=float(np.quantile(np.abs(sl), .9)),
                e14=float(sl[sats.index('E14')]) if 'E14' in sats else '', e11=float(sl[sats.index('E11')]) if 'E11' in sats else '',
                max_epoch_step_ns=float(steps),
                max_prior_age_h=max((i.get('age_start_h') or 0) for i in info.values()) if info else '',
                sources='/'.join(sorted({str(i.get('source')) for i in info.values()})) if info else '',
                uncorrected=' '.join(s for s, i in info.items() if i.get('source') is None),
                uncorrected_raw_slope=' '.join(f"{s}:{raw_sl[sats.index(s)]:+.3f}" for s, i in info.items() if i.get('source') is None)))
        print(d, 'done', flush=True)
    write(out / 'residual_contrast.csv', rows)

    rows = []
    for system in SYSTEMS:
        for d in rp.ALL_DATES:
            prod = product(d, system, 'raw')[0]
            sl = np.abs(slopes(prod['x']))
            sats = [str(s) for s in prod['satellites']]
            rows.append(dict(system=system, date=d, nodes=len(sats), max_abs_slope_ns_per_epoch=float(sl.max()),
                             max_slope_sat=sats[int(sl.argmax())], p90_abs_slope=float(np.quantile(sl, .9))))
    write(out / 'raw_contrast_three_systems.csv', rows)


if __name__ == '__main__':
    main()
