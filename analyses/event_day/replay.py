"""Paired clock substitutions at fixed CODE geometry, 2026-02-10 12:00–16:00 GPST.

Requires the prepared Galileo product and the corresponding broadcast navigation
file. Set AST_DATA for the study data root. The centre is the source of the
clock field, not a source of real inter-satellite observations.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from multiprocessing import get_context
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from compare import HERE, DATE, input_args, load, paths

PUBLIC = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / 'experiments/src'))
import service as service
import run_panels as panel

METRICS = ['offline_attained', 'restricted_confirmation_s', 'tail_mean_rmse_ns',
           'post_fault_mean_rmse_ns']
KEY = ['network', 'scenario', 'repetition', 'variant', 'method']
GROUP = ['roster', 'product', 'variant', 'network', 'scenario', 'method']
VARIANTS = ('raw', 'frozen')


def prepare(products):
    d, _ = service.inputs(DATE)
    sats = d['satellites'].tolist()
    code = products['CODE'].frame.iloc[1440:1920][sats].to_numpy()
    np.testing.assert_allclose(code, d['clock_product_ns'], atol=1.e-7, rtol=0)
    rosters = {'unfiltered': sats, 'common': sorted(products['GFZ'].full(1440,1920) & set(sats)),
               'service': sorted(service.official(DATE) & set(sats))}
    if (list(map(len, rosters.values())) != [28, 27, 26] or
            set(sats)-set(rosters['common']) != {'E14'} or
            set(sats)-set(rosters['service']) != {'E14','E18'}):
        raise ValueError('Unexpected comparison roster')
    nav = service.bp.nav_records(service.NAV, DATE)
    sets, counts = {}, []
    for roster, names in rosters.items():
        columns = [sats.index(k) for k in names]
        geom = dict(satellites=d['satellites'][columns], time_s=d['time_s'],
                    positions_km=d['positions_km'][:,columns,:])
        prior, _ = service.bp.prior(nav, [], DATE, names, d['gps_seconds_of_day'], 'frozen')
        if not np.isfinite(prior).all():
            raise ValueError('Missing frozen prior')
        states = {}
        for label, product in products.items():
            if not set(names).issubset(product.full(1440,1920)):
                continue  # no padding, no substitution from another centre
            clock = product.frame.iloc[1440:1920][names].to_numpy()
            for variant, correction in [('raw', 0.), ('frozen', prior)]:
                x = service.bp.residual_x(clock, correction)
                if label == 'CODE' and roster == 'unfiltered' and variant == 'raw':
                    np.testing.assert_allclose(x, d['x'], rtol=0., atol=1e-7)
                    x = d['x']  # exact reference path, including round-off
                states[label, variant] = x
                drift = 30*x[1:,:,1].mean(axis=0)
                counts.append(dict(roster=roster, product=label, variant=variant, n=len(names),
                    satellites=' '.join(names), max_absolute_mean_increment_ns=abs(drift).max(),
                    argmax=names[abs(drift).argmax()], E11_mean_increment_ns=drift[names.index('E11')],
                    E14_mean_increment_ns=drift[names.index('E14')] if 'E14' in names else np.nan))
        sets[roster] = geom, states
    return sets, pd.DataFrame(counts)


def init(sets):
    global SETS
    SETS = sets
    panel.init()


def run(task):
    roster, scenario, repetition = task
    geom, states = SETS[roster]
    cfg, rp = panel.R._G['cfg'], panel.rp
    seed = panel.seed_day(DATE)
    n = len(geom['satellites'])
    ij, vis, dist = rp.topology(geom['positions_km'], cfg['public_protocol']['neighbors'], 6371.)
    du = np.random.default_rng(np.random.SeedSequence(
        [cfg['experiment_seed'], seed, repetition, 260])).random(vis.shape)
    base, masks, answer = None, {}, []
    for (centre, variant), x in states.items():
        obs = rp.construct_observations(cfg, seed, panel.R._G['scenarios'][scenario], repetition,
                                        dict(geom, x=x.copy()))
        if base is None:
            base = obs
            np.testing.assert_array_equal(ij, obs['ij'])
            np.testing.assert_array_equal(vis, obs['original_available'])
        else:
            for k in ('ij', 'available', 'original_available', 'sigma', 'beta', 'contamination'):
                np.testing.assert_array_equal(base[k], obs[k])
            phase = obs['x'][:,:,0] - base['x'][:,:,0]
            np.testing.assert_allclose(obs['z'] - base['z'], phase[:,ij[0]] - phase[:,ij[1]],
                                       rtol=0., atol=1e-8)
        for net in panel.NETS:
            deliver = rp.simulate_delivery(ij, n, obs['time_s'], vis, dist,
                obs['available'], obs['z'], obs['sigma'], panel.R._G['proto']['modes'][net], du)
            mask = deliver['available']
            if net in masks:
                np.testing.assert_array_equal(masks[net], mask)
            else:
                masks[net] = mask
            mid = hashlib.sha256(np.packbits(mask, bitorder='big').tobytes()).hexdigest()
            labels = dict(roster=roster, product=centre, variant=variant, network=net,
                          scenario=scenario, repetition=repetition, delivered=int(mask.sum()),
                          mask_sha256=mid)
            for v in panel.run_methods(obs, mask, panel.ALL, labels):
                answer.append({k:v[k] for k in [*labels, 'method', *METRICS]})
    return answer


def join_check(result, ref):
    if set(result['method']) != set(ref['method']):
        raise ValueError('Method set changed')
    pairs = result[KEY+METRICS].merge(ref[KEY+METRICS], on=KEY, how='outer',
                                    validate='one_to_one', indicator=True)
    if not pairs._merge.eq('both').all():
        raise ValueError('Unpaired historical runs')
    diff = {}
    for item in METRICS:
        x, y = pairs[item+'_x'], pairs[item+'_y']
        np.testing.assert_allclose(x, y, atol=1.e-9, rtol=1.e-10)
        diff[item] = float(abs(x-y).max())
    return {'runs':len(pairs), 'max_abs_differences':diff}


def check_reference(runs):
    folder = PUBLIC / 'prior_sensitivity/results'
    old = pd.concat(pd.read_csv(folder/f'{name}.csv') for name in ('nominal_broadcast','fault_scenarios'))
    old = old[(old.date==DATE) & old.variant.isin(VARIANTS)]
    subset = runs[runs['product']=='CODE']
    first = subset[(subset.roster=='unfiltered') & (subset.method!='H1')]
    service_runs = pd.read_csv(HERE.parent/'experiments/results/service.csv.gz')
    return {'prior':join_check(first,old),
            'service':join_check(subset[subset.roster=='service'],service_runs[service_runs.date==DATE])}


def summarise(runs):
    if runs.duplicated(GROUP+['repetition']).any() or not (
            runs.groupby(GROUP).size().eq(3).all() and runs.repetition.isin([0,1,2]).all()):
        raise ValueError('Unexpected count of paired runs')
    if runs[METRICS].isna().any().any() or not runs.offline_attained.isin([0,1]).all():
        raise ValueError('Invalid metrics')
    if not runs.groupby(['roster','network','scenario','repetition']).mask_sha256.nunique().eq(1).all():
        raise ValueError('Mismatched delivery masks')
    summary = runs.groupby(GROUP,as_index=False).agg(
        attained=('offline_attained','sum'), runs=('method','size'),
        mean_tail_ns=('tail_mean_rmse_ns','mean'), mean_post_fault_ns=('post_fault_mean_rmse_ns','mean'),
        mean_restricted_confirmation_s=('restricted_confirmation_s','mean'))
    key = ['roster', *KEY]
    a = runs[runs['product']=='CODE']
    b = runs[runs['product']!='CODE']
    z = b.merge(a, on=key, suffixes=('','_CODE'), validate='many_to_one')
    if len(z) != len(b):
        raise ValueError('An observer result lacks a CODE pair')
    z['disagree'] = (z.offline_attained!=z.offline_attained_CODE).astype(int)
    z['tail_diff'] = z.tail_mean_rmse_ns - z.tail_mean_rmse_ns_CODE
    z['abs_diff'] = abs(z.tail_diff)
    pairs = z.groupby(GROUP,as_index=False).agg(
        n=('repetition','size'),disagreements=('disagree','sum'),delta_tail_ns=('tail_diff','mean'),
        mean_abs_diff_ns=('abs_diff','mean'),max_abs_diff_ns=('abs_diff','max'))
    return summary,pairs


def checked_task(job):
    ident, task = job
    return ident,run(task)


def progress(out, clocks, sets, coverage, tasks, resume, workers):
    """Persist completed groups in case a long local replay is interrupted."""
    cache = out/'work'
    cache.mkdir(exist_ok=True)
    # Fingerprint inputs, calculated states and numerical source files. All
    # shard files are local JSON. Refuse to resume a different computation.
    digest = hashlib.sha256()
    for source in [Path(__file__), HERE/'compare.py', *sorted(
            (HERE.parent/'experiments/src').glob('*.py'))]:
        digest.update(source.read_bytes())
    for rel in ['src','configs','baseline','prior_sensitivity/src']:
        for source in sorted((PUBLIC/rel).rglob('*')):
            if source.suffix in ('.py','.json','.yaml') and source.is_file():
                digest.update(source.read_bytes())
    for roster,(geometry,states) in sets.items():
        for item in [*geometry.values(), *states.values()]:
            if item.dtype.hasobject:
                digest.update(json.dumps(item.tolist()).encode())
            else:
                digest.update(np.ascontiguousarray(item).tobytes())
    meta = {'hash':digest.hexdigest(),'tasks':[list(k) for k in tasks],
            'inputs':{k:v.record['sha256'] for k,v in clocks.items()},
            'variants':len(coverage),'numpy':np.__version__,'pandas':pd.__version__,
            'python':sys.version}
    signature = cache/'context.json'
    if signature.exists():
        if not resume or json.loads(signature.read_bytes()) != meta:
            raise ValueError('Unexpected or changed checkpoint. Use a new directory.')
    else:
        if any(cache.iterdir()):
            raise ValueError('Unidentified checkpoint. Use a new directory.')
        signature.write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')

    def store_file(j):
        return cache / ('part_%03d.json'%j)

    def check(j,items):
        roster,scenario,rep=tasks[j]
        n = len(sets[roster][1])*len(panel.NETS)*len(panel.ALL)
        if len(items)!=n or any((x['roster'],x['scenario'],x['repetition'])!=
                                    (roster,scenario,rep) for x in items):
            raise ValueError(('Invalid shard',j))

    rows, pending = [],[]
    for j,task in enumerate(tasks):
        path=store_file(j)
        if path.exists():
            data=json.loads(path.read_text(encoding='utf-8'))
            items=data['rows']
            if data['sha256']!=hashlib.sha256(json.dumps(items,sort_keys=True).encode()).hexdigest():
                raise ValueError(('Corrupt shard',j))
            check(j,items)
            rows.extend(items)
        else:
            pending.append((j,task))
    done=len(tasks)-len(pending)
    if done:
        print('Reused',done,'verified shards.',flush=True)
    if pending:
        with get_context('fork' if os.name=='posix' else 'spawn').Pool(
                workers, initializer=init, initargs=(sets,)) as pool:
            for j,items in pool.imap_unordered(checked_task,pending):
                check(j,items)
                raw=json.dumps(items,sort_keys=True,allow_nan=False,
                               default=lambda x:x.item())
                path=store_file(j)
                part=path.with_suffix('.part')
                part.write_text('{"sha256":"'+hashlib.sha256(raw.encode()).hexdigest()+
                                '","rows":'+raw+'}\n',encoding='utf-8')
                part.replace(path)
                rows.extend(items)
                done+=1
                print(f'Task {done}/{len(tasks)}, {len(rows)} runs.',flush=True)
    return rows


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    parser = argparse.ArgumentParser(description=__doc__)
    input_args(parser)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--resume',action='store_true',help='Reuse verified local shards')
    a = parser.parse_args()
    out = a.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    if a.workers<1 or (any(out.iterdir()) and not (a.resume and (out/'work/context.json').is_file())):
        parser.error('Use a positive worker count and an empty output directory.')
    products = load(paths(a))
    sets, coverage = prepare(products)
    tasks = [(k,sc,rep) for rep in range(3) for sc in panel.SCS for k in sets]
    expected = len(coverage)*len(panel.SCS)*len(panel.NETS)*len(panel.ALL)*3
    print(f'{len(coverage)} inputs. Expecting {expected} runs.',flush=True)
    rows = progress(out,products,sets,coverage,tasks,a.resume,a.workers)
    columns = ['roster','product','variant','network','scenario','repetition','delivered',
               'mask_sha256','method',*METRICS]
    if len(rows) != expected:
        raise ValueError('Missing runs')
    runs = pd.DataFrame(rows,columns=columns).sort_values(GROUP+['repetition']).reset_index(drop=True)
    summary,pairs = summarise(runs)
    refs = check_reference(runs)
    for name,data in [('inputs',coverage),('runs',runs),('summary',summary),('pairs',pairs)]:
        raw = data.to_csv(index=False,lineterminator='\n',float_format='%.15g').encode()
        if name == 'runs':
            (out/'runs.csv.gz').write_bytes(gzip.compress(raw,mtime=0))
        else:
            (out/(name+'.csv')).write_bytes(raw)
    (out/'reference_check.json').write_bytes((json.dumps(refs,indent=2)+'\n').encode())
    print(refs)
    print(pairs.groupby(['roster','product'])[['n','disagreements']].sum())


if __name__ == '__main__':
    main()
