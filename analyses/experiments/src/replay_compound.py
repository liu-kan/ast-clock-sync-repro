"""Recover the intended two-transition chain in memory. Never overwrite frozen outputs."""
import sys, inspect, argparse, os
from pathlib import Path
from multiprocessing import get_context
import pandas as pd
DIR=Path(__file__).resolve().parents[1]
ROOT=DIR.parents[1]
PKG=Path(os.environ.get('AST_PUBLIC',ROOT)).resolve()
PROC=Path(os.environ.get('AST_DATA',ROOT/'data')).resolve()/'processed'
sys.path.insert(0,str(PKG/'src'))
import run_external_2026_study as R

def init():
    R._init_worker(str(PROC))
    fn=R._make_randomized_obs
    src=inspect.getsource(fn)
    old='u_nb[kk] >= pgb'
    assert src.count(old)==1
    namespace={}
    exec(compile(src.replace(old,'u_nb[kk] >= pbg'),'<repaired P(B->G)>','exec'),fn.__globals__,namespace)
    R._make_randomized_obs=namespace[fn.__name__]
    R._G['freeze'].update(randomized_scenarios=['rand_compound'],long24h_scenarios=['rand_compound'])

def shard(task):
    suite,day,system=task
    if suite!='core_4h':
        return R._run_date_system_shard(task)
    f=R._G['freeze']
    cells={}
    for c in f['statistical_plan']['primary_contrasts']:
        if c['scenario']!='rand_compound':
            cells.setdefault((c['network'],c['scenario']),set()).update([c['method'],c['comparator']])
    rows=[]
    for (net,sc),methods in cells.items():
        f.update(core_networks=[net],core_scenarios=[sc],methods=sorted(methods))
        rows.extend(R._run_date_system_shard(task))
    R._init_worker(str(PROC))
    R._G['freeze'].update(randomized_scenarios=['rand_compound'],long24h_scenarios=['rand_compound'])
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--out',type=Path,default=DIR/'results')
    a=p.parse_args()
    out=a.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    R._init_worker(str(PROC))
    f=R._G['freeze']
    assert not R.frozen_source_mismatches(f)
    todo=[(s,d,n) for s in ['rand_4h','long_24h','core_4h'] for d in f['dates_24h' if s=='long_24h' else 'dates_4h'] for n in f['systems']]
    rows=[]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for i,rr in enumerate(pool.imap_unordered(shard,todo)):
            rows.extend(rr)
            print(i+1,len(todo),len(rows),flush=True)
    df=pd.DataFrame(rows).sort_values(['suite','date','system','scenario','network','method','repetition'])
    df.to_csv(out/'compound_and_fixed.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(df.groupby('suite').size())

if __name__=='__main__':
    main()
