"""Galileo clock priors for the post hoc sensitivity analysis (Supplementary Section S20).

Broadcast priors from RINEX 3 merged navigation files (strictly causal with respect to the
12:00-16:00 GPS window):
  fresh   : at each epoch t, the latest I/NAV record with toc <= t - LATENCY
  frozen  : the latest I/NAV record with toc <= window start - LATENCY, held over the 4-h window
  aged24  : the latest I/NAV record with toc <= window start - 24 h - LATENCY (previous day)
The merged files do not record transmission times (field = 9.999e8), so causality is enforced
through toc with a conservative LATENCY of 10 min. I/NAV (E5b/E1 clock) is used for every
satellite; F/NAV is a fallback only. Constant per-satellite offsets, including inter-signal biases,
cancel in the gauge. Clock = af0 + af1 (t - toc) + af2 (t - toc)^2, in ns; the periodic
relativistic term is excluded, as it is in IGS/CODE clock products.

Precise-fit priors (independent of broadcast quality): a linear fit to the same day's CODE final
clock over an interval that ends before the window, extrapolated over the window.
  precfit      : fit 10:00-12:00 GPS, extrapolated 0-4 h
  precfit_aged : fit 00:00-04:00 GPS, extrapolated 8-12 h
"""
import gzip
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

GPS0 = datetime(1980, 1, 6)
FNAV_BITS = 2 | 256      # F/NAV E5a-I, clock for E5a/E1
INAV_BITS = 512          # clock for E5b/E1
LATENCY = timedelta(minutes=10)
FIT = {'precfit': (36000., 43200.), 'precfit_aged': (0., 14400.)}
CLK_SUBDIRS = ('code_mgex_candidates', 'code_mgex_qc_sample', 'external_2026')


def _f(s):
    s = s.strip().replace('D', 'E').replace('d', 'e')
    return float(s) if s else np.nan


def parse_galileo(path):
    recs = []
    with gzip.open(path, 'rt', encoding='ascii', errors='replace') as f:
        lines = f.readlines()
    k = next(i for i, line in enumerate(lines) if 'END OF HEADER' in line) + 1
    while k < len(lines):
        line = lines[k]
        if line[:1] == 'E' and line[1:3].strip().isdigit():
            block = lines[k:k + 8]
            if len(block) < 8:
                break
            sat = line[:3].replace(' ', '0')
            toc = datetime(int(line[4:8]), int(line[9:11]), int(line[12:14]), int(line[15:17]), int(line[18:20]), int(line[21:23]))
            af = [_f(line[23 + 19 * i:23 + 19 * (i + 1)]) for i in range(3)]
            orb = [[_f(b[4 + 19 * i:4 + 19 * (i + 1)]) for i in range(4)] for b in block[1:]]
            src = int(orb[4][1]) if np.isfinite(orb[4][1]) else 0
            week = orb[4][2]
            ttom = orb[6][0]
            trans = GPS0 + timedelta(weeks=week, seconds=ttom) if np.isfinite(week) and np.isfinite(ttom) and ttom < 7 * 86400 else None
            recs.append(dict(sat=sat, toc=toc, af=af, src=src, iod=orb[0][0], trans=trans,
                             sisa=orb[5][0], health=orb[5][1]))
            k += 8
        else:
            k += 1
    return recs


def select(recs, sat, when, bits=INAV_BITS):
    """Latest record for sat with toc <= when - LATENCY (datetime)."""
    cand = [r for r in recs if r['sat'] == sat and (r['src'] & bits) and r['toc'] <= when - LATENCY
            and np.isfinite(r['af']).all()]
    if not cand:
        return None
    return max(cand, key=lambda r: r['toc'])


def clock_ns(rec, t):
    dt = np.array([(x - rec['toc']).total_seconds() for x in t])
    a0, a1, a2 = rec['af']
    return (a0 + a1 * dt + a2 * dt * dt) * 1e9


def prior(recs_day, recs_prev, day, sats, gps_sod, variant):
    """Return (prior_ns[K, n], info) for a window on `day` (date string YYYY-MM-DD)."""
    base = datetime.fromisoformat(day)
    t = [base + timedelta(seconds=float(s)) for s in gps_sod]
    out = np.full((len(t), len(sats)), np.nan)
    info = {}
    for j, sat in enumerate(sats):
        for bits, label in ((INAV_BITS, 'I/NAV'), (FNAV_BITS, 'F/NAV')):
            if variant == 'fresh':
                col = np.full(len(t), np.nan)
                used = set()
                for k, tk in enumerate(t):
                    r = select(recs_day, sat, tk, bits)
                    if r is not None:
                        col[k] = clock_ns(r, [tk])[0]
                        used.add((r['toc'], r['iod']))
                ok = np.isfinite(col).all()
                meta = dict(source=label, records=len(used))
            else:
                if variant == 'frozen':
                    r = select(recs_day, sat, t[0], bits)
                elif variant == 'aged24':
                    r = select(recs_prev + recs_day, sat, t[0] - timedelta(hours=24), bits)
                else:
                    raise ValueError(variant)
                ok = r is not None
                col = clock_ns(r, t) if ok else None
                meta = dict(source=label, toc=str(r['toc']) if ok else None,
                            age_start_h=(t[0] - r['toc']).total_seconds() / 3600 if ok else None,
                            af1=r['af'][1] if ok else None, health=r['health'] if ok else None)
            if ok:
                out[:, j] = col
                info[sat] = meta
                break
        else:
            info[sat] = dict(source=None)
    return out, info


_CACHE = {}


def nav_file(folder, day):
    d = datetime.fromisoformat(day)
    stem = f"{d.year}{d.timetuple().tm_yday:03d}0000_01D_MN.rnx.gz"
    p = Path(folder) / ("BRDC00WRD_S_" + stem)
    if not p.exists():          # two 2026 days exist only as the IGS merged file
        p = Path(folder) / ("BRDC00IGS_R_" + stem)
    if not p.exists():
        raise FileNotFoundError(f'no broadcast navigation file for {day} in {folder} '
                                '(run prior_sensitivity/src/download_broadcast_navigation.py)')
    return p


def nav_records(folder, day):
    p = nav_file(folder, day)
    if p not in _CACHE:
        _CACHE[p] = parse_galileo(p)
    return _CACHE[p]


def residual_x(clock_product_ns, prior_ns, dt=30.):
    """Same gauge as the original preparation: subtract initial value, then constellation mean."""
    raw = clock_product_ns - prior_ns
    aligned = raw - raw[0]
    aligned -= aligned.mean(axis=1, keepdims=True)
    drift = np.zeros_like(aligned)
    drift[1:] = np.diff(aligned, axis=0) / dt
    return np.stack((aligned, drift), axis=2)


def clk_file(raw_dir, day):
    d = datetime.fromisoformat(day)
    name = f"COD0MGXFIN_{d.year}{d.timetuple().tm_yday:03d}0000_01D_30S_CLK.CLK.gz"
    for sub in CLK_SUBDIRS:
        if (Path(raw_dir) / sub / name).exists():
            return Path(raw_dir) / sub / name
    raise FileNotFoundError(f'{name} not found under {raw_dir}/{{{",".join(CLK_SUBDIRS)}}}')


def precise_prior(raw_dir, day, sats, gps_sod, variant):
    base = datetime.fromisoformat(day)
    a, b = FIT[variant]
    samples = {s: ([], []) for s in sats}
    with gzip.open(clk_file(raw_dir, day), 'rt', encoding='ascii') as f:
        for line in f:
            if line.startswith('AS E'):
                p = line.split()
                if p[1] in samples:
                    t = (datetime(*map(int, p[2:7]), int(float(p[7]))) - base).total_seconds()
                    if a <= t < b:
                        samples[p[1]][0].append(t)
                        samples[p[1]][1].append(float(p[9]) * 1e9)
    out = np.full((len(gps_sod), len(sats)), np.nan)
    info = {}
    need = 0.8 * (b - a) / 30.
    for j, s in enumerate(sats):
        t, y = map(np.asarray, samples[s])
        if len(t) >= need:
            c1, c0 = np.polyfit(t - b, y, 1)
            out[:, j] = c0 + c1 * (np.asarray(gps_sod) - b)
            info[s] = dict(source='CODE fit', age_start_h=(gps_sod[0] - b) / 3600 + (b - a) / 7200, fit_points=len(t))
        else:
            info[s] = dict(source=None)
    return out, info
