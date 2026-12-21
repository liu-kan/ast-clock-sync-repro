"""Compare Galileo satellite-clock increments on 2026-02-10 in GPST.

No interpolation, clock substitution, constellation mixing or common datum
assumption. The support table includes satellites absent from either product.
The independent six-date check is analyses/experiments/src/cross_check.py.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import timedelta
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
DATE = '2026-02-10'
N = 2880
FOCAL = ('E14', 'E11')
PROVIDERS = {'CODE': 'COD0MGXFIN', 'GFZ': 'GFZ0OPSFIN', 'ESA': 'ESA0MGNFIN',
             'GRG': 'GRG0OPSFIN'}
STEM = '_20260410000_01D_30S_CLK.CLK.gz'
WINDOWS = {'day': (0, 24), 'pre': (7, 9), 'post': (10, 12), 'trial': (12, 16)}
ENDPOINTS = (1105, 1106, 1107)  # 09:12:30, 09:13:00, 09:13:30 GPST
MISSING = 'absent from product'


@dataclass
class Product:
    name: str
    frame: pd.DataFrame
    declared: list[str]
    record: dict

    def full(self, lo=0, hi=N):
        return set(self.frame.iloc[lo:hi].dropna(axis=1).columns)


def read_clock(file: Path, label: str) -> Product:
    """Read satellite bias in ns. A missing epoch stays missing, even for E14."""
    sha = hashlib.sha256(file.read_bytes()).hexdigest()
    header, rows, declared = [], [], []
    end = False
    boundary = set()
    with gzip.open(file, 'rt', encoding='ascii') as fp:
        for line in fp:
            if not end:
                header.append(line.strip())
                if 'PRN LIST' in line:
                    declared.extend(re.findall(r'\b[A-Z]\d{2}\b', line.split('PRN LIST')[0]))
                if 'END OF HEADER' in line:
                    end = True
                continue
            if not line.startswith('AS'):
                continue
            z = line.split()
            if len(z) < 2 or not z[1].startswith('E'):
                continue
            if (z[0] != 'AS' or not re.fullmatch(r'E\d\d', z[1]) or len(z) < 10
                    or int(z[8]) < 1):
                raise ValueError(f'{label}: bad AS record: {line}')
            day = tuple(map(int, z[2:5]))
            hour, minute = map(int, z[5:7])
            sec = float(z[7])
            # GRG also provides next midnight. Exclude only that endpoint.
            if day == (2026, 2, 11) and (hour, minute, sec) == (0, 0, 0):
                if z[1] in boundary:
                    raise ValueError(f'{label}: duplicate boundary epoch')
                boundary.add(z[1])
                continue
            if day != (2026, 2, 10):
                raise ValueError(f'{label}: invalid date: {line}')
            if not (0 <= hour < 24 and 0 <= minute < 60 and sec in (0, 30)):
                raise ValueError(f'{label}: invalid 30 s epoch: {line}')
            ns = float(z[9].replace('D', 'E')) * 1e9
            if not np.isfinite(ns):
                raise ValueError(f'{label}: nonfinite bias')
            rows.append((hour * 120 + minute * 2 + int(sec / 30), z[1], ns))
    if not end or not rows or 'RINEX VERSION / TYPE' not in header[0]:
        raise ValueError(f'{label}: incomplete RINEX CLK file or no Galileo clocks')
    scale = next((s.split()[0] for s in header if 'TIME SYSTEM ID' in s), None)
    if scale and scale != 'GPS':
        raise ValueError(f'{label}: unsupported time scale {scale}')
    # pivot rejects duplicate satellite epochs. Never average duplicate records.
    frame = pd.DataFrame(rows, columns=['i', 'prn', 'bias_ns']).pivot(
        index='i', columns='prn', values='bias_ns').reindex(range(N))
    sats = sorted(k for k in declared if k.startswith('E'))
    counts = frame.count()
    mismatch = sorted(set(frame.columns) ^ set(sats))
    if len(sats) != len(set(sats)) or mismatch:
        raise ValueError(f'{label}: header/body PRN discrepancy {mismatch}')
    attrs = dict(product=label, file=file.name, sha256=sha, size=file.stat().st_size,
                 rinex=header[0].split()[0], time_system_header=scale,
                 broadcast_gps_comment=any('broadcast gps time' in s.lower() for s in header),
                 excluded_next_midnight=len(boundary), declared_satellites=len(declared), galileo=len(sats), galileo_records=len(rows),
                 complete_day=int((counts == N).sum()), E14_in_prn_list='E14' in sats,
                 E14_AS_epochs=int(counts.get('E14', 0)), E11_AS_epochs=int(counts.get('E11', 0)))
    return Product(label, frame, sats, attrs)


def load(files: dict[str, Path], verify=True) -> dict[str, Product]:
    if 'CODE' not in files or 'GFZ' not in files:
        raise ValueError('Supply both CODE and GFZ final products')
    products = {k: read_clock(v, k) for k, v in files.items()}
    if verify:
        manifest = json.loads((HERE / 'products.json').read_text(encoding='utf-8'))
        for label, data in products.items():
            if manifest[label]['sha256'] != data.record['sha256']:
                raise ValueError(f'Wrong input hash: {label}')
    return products


def coverage(products):
    union = sorted(set.union(*(set(d.frame.columns) for d in products.values())))
    for name, d in products.items():
        for sat in union:
            count = d.frame.reindex(columns=[sat]).iloc[:, 0].notna()
            yield dict(product=name, prn=sat, header=sat in d.declared, day=int(count.sum()),
                       trial=int(count.iloc[1440:1920].sum()), event_steps=int(sum(
                           count.iloc[i-1] and count.iloc[i] for i in ENDPOINTS)))


def paired(a: Product, b: Product):
    """Compare internal first differences only. No step crosses a window edge."""
    rows, focal, steps = [], [], []
    for window, (h1, h2) in WINDOWS.items():
        lo, hi = 120*h1, 120*h2
        sats = sorted(a.full(lo, hi) & b.full(lo, hi))
        if len(sats) < 5:
            raise ValueError(f'{b.name}: too few complete peers')
        diffs = [q.frame.iloc[lo:hi].diff().iloc[1:] for q in (a, b)]
        delta = (diffs[0][sats] - diffs[1][sats]).to_numpy()
        # Use the same projector Pi as the observer and retain a separate
        # median-based statistic for comparability with the six control days.
        centred = delta - delta.mean(axis=1, keepdims=True)
        rms = np.sqrt(np.mean(centred**2))
        raw_difference = (a.frame[sats] - b.frame[sats]).iloc[lo:hi].to_numpy()
        rel = raw_difference - raw_difference[:1]
        rel -= rel.mean(axis=1, keepdims=True)
        # All unordered pairs of contemporaneous satellite increments.
        all_pairs_rms = rms * np.sqrt(2*len(sats)/(len(sats)-1))
        key = dict(centre=b.name, window=window, h1=h1, h2=h2)
        rows.append(dict(**key, n=len(sats), prns=' '.join(sats), n_steps=hi-lo-1,
                         satellite_steps=centred.size, projected_increment_rms_ns=rms,
                         projected_increment_median_abs_ns=np.median(abs(centred)),
                         projected_increment_p95_abs_ns=np.quantile(abs(centred), .95),
                         projected_increment_max_abs_ns=abs(centred).max(),
                         pair_increment_rms_ns=all_pairs_rms,
                         initial_and_common_removed_phase_rms_ns=np.sqrt(np.mean(rel**2))))
        for target in FOCAL:
            # Fixed peer set. Exclude E14 when examining E11 even where
            # E14 is present, so a change in E14 cannot move its peer median.
            peers = sorted(set(sats) - {target, 'E14'})
            out = dict(**key, target=target, n_peers=len(peers), peers=' '.join(peers))
            series = []
            for d, x, code in zip((a,b), diffs, ('CODE','other')):
                ok = target in d.full(lo, hi)
                why = MISSING if target not in d.frame else 'incomplete window'
                out[code + '_status'] = 'complete' if ok else why
                # If partial, do not turn a subset into a complete-window median.
                v = x.reindex(columns=[target])[target] - x[peers].median(axis=1, skipna=False)
                out[code + '_median_ns'] = v.median() if ok else np.nan
                series.append(v)
            err = series[0] - series[1]
            out.update(paired_steps=int(err.count()),
                       median_abs_difference_ns=err.abs().median() if err.notna().all() else np.nan)
            focal.append(out)
            if window == 'day':
                for i in ENDPOINTS:
                    time = str(timedelta(seconds=30*i)).zfill(8)
                    steps.append(dict(centre=b.name, target=target, end_GPST=time, n_peers=len(peers),
                                      CODE_ns=series[0][i], other_ns=series[1][i],
                                      difference_ns=err[i], paired=bool(pd.notna(err[i]))))
    return rows, focal, steps


def aligned(products):
    """Use the exact same non-E14 panel in every comparison, including GRG."""
    code = products['CODE']
    group = sorted(set.intersection(*(x.full() for x in products.values())) - {'E14'})
    if len(group) != 27:
        raise ValueError('The fixed peer panel must contain 27 satellites')
    diffs = {k: x.frame[group].diff() for k,x in products.items()}
    detail, trial = [], []
    for k,x in products.items():
        d = diffs[k]
        z = x.frame.reindex(columns=['E14']).E14.diff() - d.median(axis=1)
        # Short relative series only, with no synthetic values inside gaps.
        for t in range(1099, 1114):
            detail.append(dict(product=k,end_GPST=str(timedelta(seconds=30*t)).zfill(8),
                               relative_E14_ns=z[t]))
        trial_diff = (d-diffs['CODE']).iloc[1441:1920].to_numpy()
        rel = trial_diff - trial_diff.mean(axis=1,keepdims=True)
        trial.append(dict(product=k, n=len(group), steps=len(rel), satellite_steps=rel.size,
                          prns=' '.join(group), projected_rms_ps=1e3*np.sqrt(np.mean(rel**2))))
    return detail,trial


def compare(products, out):
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise FileExistsError(f'Use an empty output folder: {out}')
    code = products['CODE']
    groups = {'common': [], 'focal': [], 'event': []}
    for name, product in products.items():
        if name == 'CODE':
            continue
        for rows, data in zip(groups.values(), paired(code, product)):
            rows.extend(data)
    groups['coverage'] = list(coverage(products))
    groups['adjacent'], groups['common_trial'] = aligned(products)
    for name, rows in groups.items():
        pd.DataFrame(rows).to_csv(out/(name+'.csv'), index=False, float_format='%.12g', lineterminator='\n')
    meta = {k:d.record for k,d in products.items()}
    (out/'sources.json').write_bytes((json.dumps(meta, indent=2)+'\n').encode())
    print(pd.DataFrame(meta).T[['galileo','galileo_records','E14_in_prn_list','E14_AS_epochs']])
    print(pd.DataFrame(groups['common'])[['centre','window','n','satellite_steps','projected_increment_rms_ns']].to_string(index=False))
    if 'E14' not in products['GFZ'].frame:
        print('GFZ final has no E14. E14 comparisons with GFZ are undefined.')


def input_args(p):
    p.add_argument('--code', type=Path, required=True)
    p.add_argument('--gfz', type=Path, required=True)
    for name in list(PROVIDERS)[2:]:
        p.add_argument('--'+name.lower(), type=Path, dest=name.lower())
    p.add_argument('--out', type=Path, required=True)


def paths(args):
    return {k: getattr(args, k.lower()).resolve()
            for k in PROVIDERS if getattr(args, k.lower(), None)}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    input_args(p)
    args = p.parse_args()
    compare(load(paths(args)), args.out.resolve())
