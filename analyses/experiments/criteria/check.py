"""Audit the hold sensitivity records with Python's standard library."""
import argparse
import csv
import gzip
import lzma
import json
import math
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product

HERE=Path(__file__).resolve().parent
S0=0.025/299792458*1e9

def read(path):
    opener={'.gz':gzip.open,'.xz':lzma.open}.get(path.suffix,open)
    with opener(path,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)

def key(d):
    return d['date'],int(d.get('repetition',d.get('rep'))),d['arm'],d.get('pattern',''),int(d.get('A',0))

def targets(path):
    out={}
    def add(d,name):
        k=key(dict(d,arm=name))
        assert k not in out,k
        out[k]=(int(d.get('offline_attained',d.get('attained'))),
                float(d.get('tail_mean_rmse_ns',d.get('tail_ns',d.get('tail')))),
                d.get('re_loss_after_attain',d.get('reloss')))
    for d in read(path/'history_trajectory.csv'):
        add(d,d['variant']+('_H1' if d['method']=='H1' else ''))
    for d in read(path/'diagnostic.csv'):
        if d['variant'] in ('frozen_E14','frozen_E11') and d['center']=='CODE':
            add(d,d['variant'][-3:])
    for d in read(path/'service.csv.gz'):
        if d['variant']=='frozen' and d['method']=='ea_adts' and d['scenario']=='normal':
            if d['network'] in ('T0_geometry','T1_cap1'):
                add(d,'screen' if d['network']=='T0_geometry' else 'T1')
    for d in read(path/'ramp.csv.gz'):
        if d['method'] in ('ea_adts','H1') and d['network']=='T0_geometry' and abs(int(d['A'])) in (4,8,12,16,20,24):
            add(d,'ramp'+str(abs(int(d['A'])))+('_H1' if d['method']=='H1' else ''))
    for d in read(path/'increments.csv.gz'):
        if d['network']=='hold3_setup_loss' and d['variant'] in ('original','long_only'):
            add(d,('T2_' if d['variant']=='original' else 'long_')+d['scenario'])
    assert len(out)==8256
    return out

def verify(source,results):
    assert __debug__
    reference=targets(results)
    dates={d[0] for d in reference}
    arms={d[2] for d in reference}
    assert len(dates)==32 and len(arms)==26
    expect=set()
    for a,day,rep in product(arms,dates,range(3)):
        if a.startswith('ramp'):
            for v,p in product((-1,1),('one','same','opposite')):
                expect.add((day,rep,a,p,v*int(a.split('_')[0][4:])))
        else:
            expect.add((day,rep,a,'',0))
    assert set(reference)==expect
    scores={}
    for x in read(source/'scores.csv'):
        k=key(x)
        assert k not in scores
        scores[k]=x
    assert set(scores)==expect
    hits=defaultdict(Counter)
    counted=Counter()
    gap=math.inf
    diff=0.
    rechecked=0
    envelope=defaultdict(list)
    for r in read(source/'errors.csv.xz'):
        k=key(r)
        x=scores.pop(k)
        a=k[2]
        counted[a]+=1
        y=[float(r['k'+str(k)]) for k in range(240,480)]
        assert len(r)==245 and all(math.isfinite(t) and t>=0. for t in y)
        met,tail,loss=reference[k]
        group='T2' if a.startswith(('T2_','long_')) else ('T1' if a=='T1' else 'T0')
        envelope[group].append((met,float(x['peak_5']),float(x['peak_30'])))
        actual=math.fsum(y[-100:])/100
        diff=max(diff,abs(tail-actual))
        assert abs(float(x['tail_ns'])-actual)<1e-10 and abs(tail-actual)<1e-9,k
        # Evaluate runs of qualifying samples sequentially, independently of the
        # vectorized rolling maxima and the original offline utility.
        for m in (1,2,4):
            longest=run=0
            lost=False
            for z in y:
                run=run+1 if z<=m*S0 else 0
                longest=max(longest,run)
                if longest>=15 and not run:
                    lost=True
            if m==2:
                assert int(longest>=15)==met,k
                if loss is not None:
                    assert int(lost)==int(loss),k
                    rechecked+=1
            for h in (5,15,30):
                peak=float(x['peak_'+str(h)])
                if m==1:
                    assert peak==min(max(y[j:j+h]) for j in range(241-h)),k
                assert (peak<=m*S0)==(longest>=h),k
                gap=min(gap,abs(peak-m*S0))
                hits[a][f't{m}_h{h}']+=int(longest>=h)
    assert not scores and len(counted)==26
    for d in read(source/'summary.csv'):
        a=d['arm']
        assert int(d['n'])==counted.pop(a)
        v=hits[a]
        assert len(v)==9 and len(d)==12 and all(int(d[k])==v[k] for k in v),a
    assert not counted and rechecked==7680
    # The best achievable peak cannot decrease as the requested hold grows.
    # Score changes on the entire rectangle are bounded by its opposite corners.
    bounds={}
    for group,vals in sorted(envelope.items()):
        on=[v[2] for v in vals if v[0]]
        off=[v[1] for v in vals if not v[0]]
        bounds[group]=dict(n=len(vals),hits=len(on),misses=len(off),
            max_peak30_among_hits_ns=max(on,default=None),
            min_peak5_among_misses_ns=min(off,default=None),
            status_changes_somewhere=sum(S0<r and l<=4*S0 for _,l,r in vals))
    assert [bounds[z]['n'] for z in ('T0','T1','T2')]==[7584,96,576]
    return dict(groups=len(arms),trajectories=len(expect),post_samples=len(expect)*240,
                score_checks=len(expect)*9,matched_old_decisions=len(reference),
                matched_old_reloss=rechecked,max_abs_tail_error_ns=diff,
                min_abs_distance_to_tolerance_ns=gap,hold_envelope=bounds)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=HERE)
    p.add_argument('--results',type=Path,default=HERE.parent/'results')
    a=p.parse_args()
    v=verify(a.source,a.results)
    if (a.source/'report.json').exists():
        old=json.loads((a.source/'report.json').read_text())
        assert set(old)==set(v)
        def same(a,b):
            if isinstance(a,dict):
                return a.keys()==b.keys() and all(same(a[k],b[k]) for k in a)
            if isinstance(a,float):
                return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-9)
            return a==b
        assert same(v,old)
    print(json.dumps(v,indent=2))
