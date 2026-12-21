"""Standard-library checks for the date aggregates and published nominal T0 curves."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import csv
import json
import math
import argparse
import statistics

def read(path):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument('--public',type=Path,required=True)
    a=parser.parse_args()
    assert __debug__
    freeze=json.loads((a.public/'configs/external_2026_freeze.json').read_text())
    fields=('oadev','tdev_ns')
    taus=(30,60,120,300,600,1200,3600,7200)
    needed=set(product(freeze['methods'],taus,freeze['dates_24h'],freeze['systems']))
    published=[r for r in read(a.public/'results_summary/external_2026_24h_summary.csv')
               if r['network']=='T0_geometry' and r['scenario']=='normal']
    assert len(published)==11 and len(needed)==1584
    compare={r['method']:r for r in published}
    values=defaultdict(list)
    def equal(x,y,k):
        assert math.isclose(float(x),float(y),rel_tol=1.e-10,abs_tol=1.e-25 if k=='oadev' else 1.e-13),(x,y,k)
    for r in read(a.source/'per_run.csv'):
        t=int(r['tau_s'])
        tag=(r['method'],t,r['date'])
        needed.remove(tag+(r['system'],))
        assert int(r['overlapping_tdev_terms'])==1441-t//10
        assert int(r['nonoverlap_blocks'])==14400//t
        for k in fields:
            v=float(r[k])
            assert math.isfinite(v) and v>=0
        values[tag].append(r)
    assert not needed
    seen=set()
    for r in read(a.source/'date_means.csv'):
        key=r['method'],int(r['tau_s']),r['date']
        assert key not in seen and len(values[key])==3
        seen.add(key)
        for k in fields:equal(statistics.mean(float(x[k]) for x in values[key]),r[k],k)
    assert seen==set(values)
    keys=set(product(freeze['methods'],taus))
    for r in read(a.source/'summary.csv'):
        m,t=r['method'],int(r['tau_s'])
        keys.remove((m,t))
        assert int(compare[m]['records'])==18
        for field,col in zip(fields,(f'oadev_tau{t}s',f'tdev_tau{t}s_ns')):
            rows=[values[m,t,d] for d in freeze['dates_24h']]
            dates=[statistics.mean(float(x[field]) for x in group) for group in rows]
            avg=statistics.mean(float(x[field]) for group in rows for x in group)
            equal(r[field],avg,field)
            equal(r['min_date_'+field],min(dates),field)
            equal(r['max_date_'+field],max(dates),field)
            equal(compare[m][col],avg,field)
    assert not keys
    print('Checked 198 trajectories, 528 system-averaged date rows and 176 nominal T0 summary values.')

if __name__=='__main__':main()
