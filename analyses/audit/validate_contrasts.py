"""Read paired outputs and recover Table S18 without using the study runner.
Verify exact sign counts by convolution of two half-sample distributions.
"""
from bisect import bisect_left, bisect_right
from collections import defaultdict, Counter
from itertools import product
import csv, math, statistics, json, gzip, hashlib, argparse
from pathlib import Path
import numpy as np

U = Path(__file__).resolve().parents[1]


def signed_means(x):
    n = len(x)
    def signed(v):
        return sorted(math.fsum(a*b for a, b in zip(v, row)) for row in product((-1, 1), repeat=len(v)))
    left, right = signed(x[:n//2]), signed(x[n//2:])
    cutoff = abs(math.fsum(x)) - n*1e-12
    if cutoff <= 0:
        return 1., 2**n
    # Count y <= -cutoff - v and y >= cutoff - v, preserving multiplicities.
    wins = sum(bisect_right(right, -cutoff-v) + len(right) - bisect_left(right, cutoff-v) for v in left)
    assert wins % 2 == 0
    return wins / (2**n), wins


def step_down(rows, raw, adj):
    level = 0.
    for i, r in enumerate(sorted(rows, key=lambda r: r[raw])):
        level = max(level, min(1., (len(rows)-i)*r[raw]))
        r[adj] = level


def interval(x, i):
    # Linear quantile on sorted resampled means.
    u = i * (len(x) - 1)
    return float((1 - u % 1) * x[math.floor(u)] + (u % 1) * x[math.ceil(u)])


def matched(events, params):
    data = defaultdict(dict)
    for e in events:
        if e['suite'] == 'long_24h':
            continue
        k = (e['network'], e['scenario'], e['method'])
        j = (e['date'], e['system'], e['repetition'])
        assert j not in data[k], k
        data[k][j] = e
    for c in params['primary_contrasts']:
        a, b = [data[c['network'], c['scenario'], c[k]] for k in ['method', 'comparator']]
        assert len(a) == 180 and a.keys() == b.keys()
        perdate = defaultdict(list)
        for j in sorted(a):
            t = c['metric']
            perdate[j[0]].append(float(a[j][t]) - float(b[j][t]))
        assert len(perdate) == 20 and all(len(group) == 9 for group in perdate.values())
        yield {date: statistics.fmean(group) for date, group in perdate.items()}


def attainable(x, pick):
    # Each element is a difference in raw proportions based on exactly 9 pairs
    # for one date or 18 for one two-date month. Test boundaries as integers.
    n = len(x)
    vals = np.asarray(x)
    mult = 9 if n == 20 else 18
    a = np.rint(vals * mult).astype(np.int64)
    assert np.max(abs(a / mult - vals)) < 1e-13
    obs = int(a.sum())
    gaps = np.abs(a[pick].sum(axis=1) - obs) - abs(obs)
    float_gaps = abs(vals[pick].mean(axis=1) - vals.mean()) - abs(vals.mean())
    tied = np.where(gaps == 0)[0]
    assert not np.any((gaps != 0) & ((gaps > 0) != (float_gaps > 0)))
    # Independently compute the finite empirical bootstrap distribution by
    # convolving integer cluster totals. This check has no Monte Carlo error.
    counts = Counter({0: 1})
    freq = Counter(map(int, a))
    for _ in range(n):
        new = Counter()
        for key, num in counts.items():
            for z, times in freq.items():
                new[key + z] += times * num
        counts = new
    denom = n ** n
    assert sum(counts.values()) == denom
    exact = sum(m for v, m in counts.items() if abs(v - obs) >= abs(obs))
    floor = 1 / (1 + len(pick))
    return dict(
        cluster_sums=list(map(int, a)),
        sum=obs,
        strict_exceedances=int((gaps > 0).sum()),
        ties=len(tied),
        tie_indices_zero_based=tied.tolist(),
        tie_margins_direct_float=float_gaps[tied].tolist(),
        direct_float_probability=max(floor, float((float_gaps >= 0).mean())),
        integer_probability=max(floor, float((gaps >= 0).mean())),
        full_empirical_distribution_numerator=exact,
        denominator=denom,
        full_empirical_probability=exact / denom,
    )


def check(base, root):
    raw = (base / 'configs/external_2026_freeze.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest() == '1f22b33131f50af7d3586f2ad903fd9d5b87ca914ca93c0e1aea820427703890'
    plan = json.loads(raw)['statistical_plan']
    assert len(plan['primary_contrasts']) == 9
    with gzip.open(root / 'compound_and_fixed.csv.gz', 'rt', encoding='utf8') as f:
        dayvalues = list(matched(csv.DictReader(f), plan))
    def rd(name):
        with (root / name).open(encoding='utf-8-sig') as f:
            return list(csv.DictReader(f))
    refs = rd('S18_recomputed.csv')
    datevals = rd('contrast_differences_by_date.csv')
    maxday = max(abs(dayvalues[j][r['date']] - float(r['C' + str(j + 1)])) for r in datevals for j in range(9))
    assert maxday < 1e-11
    result = {
        'matched_pairs_per_contrast': 180,
        'n_contrasts': 9,
        'date_mean_max_difference': maxday,
        'resamples': plan['bootstrap_resamples'],
        'seed': plan['bootstrap_seed'],
    }
    for unit, n in [('date', 20), ('month', 10)]:
        ns = plan['bootstrap_resamples']
        pick = np.random.Generator(np.random.PCG64(plan['bootstrap_seed'])).integers(n, size=(ns, n))
        weights = np.stack([np.bincount(row, minlength=n) for row in pick])
        rows = []
        special = {}
        for j, seq in enumerate(dayvalues):
            groups = defaultdict(list)
            for d, v in seq.items():
                groups[d if unit == 'date' else d[:7]].append(v)
            x = [statistics.fmean(z) for z in groups.values()]
            mu = statistics.fmean(x)
            signs, num = signed_means(x)
            boot = np.sort(weights @ np.asarray(x) / n)
            interval95 = interval(boot, .025), interval(boot, .975)
            prob = max(1 / (ns + 1), np.count_nonzero(abs(boot - mu) >= abs(mu)) / ns)
            if refs[j]['metric'] == 'offline_attained':
                special[str(j + 1)] = audit = attainable(x, pick)
                audit['stored_probability'] = float(refs[j][unit + '_raw_p'])
                prob = audit['integer_probability']
            rows.append(dict(
                mean=mu,
                median=statistics.median(x),
                low=interval95[0],
                high=interval95[1],
                raw_p=prob,
                flip=signs,
                signs_counted=num,
            ))
        step_down(rows, 'raw_p', 'bootstrap_holm')
        step_down(rows, 'flip', 'flip_holm')
        for j, row in enumerate(rows):
            for k, v in row.items():
                if k == 'signs_counted':
                    continue
                prev = float(refs[j][unit + '_' + k])
                if abs(v - prev) > 1e-11:
                    if (unit, j + 1, k) != ('date', 8, 'raw_p'):
                        raise ValueError((unit, j + 1, k, v, prev))
                    audit = special['8']
                    assert audit['ties'] == 3 and audit['strict_exceedances'] == 0 and v == .0003
                    assert abs(prev - 1 / 10001) < 1e-15 and abs(row['bootstrap_holm'] - .0008999100089991) < 1e-14
        result[unit] = rows
        result[unit + '_count_audit'] = special
    assert result['date_count_audit']['8']['ties'] == 3
    return result


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable assertions')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results', type=Path, default=U / 'experiments/results')
    p.add_argument('--save', type=Path)
    a = p.parse_args()
    report = check(U.parent, a.results)
    if a.save:
        a.save.write_text(json.dumps(report, indent=2, default=float) + '\n')
    print('Table S18 – nine matched contrasts, two resampling units and both sign distributions verified.')
    print('Maximum day-mean difference', report['date_mean_max_difference'])
