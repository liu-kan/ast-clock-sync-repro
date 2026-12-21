"""Recompute residual OADEV and TDEV from the nominal T0 states in the 24-hour experiment."""
import argparse
import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from itertools import product
from collections import defaultdict
from statistics import fmean
from time import monotonic

for var in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
HERE=Path(__file__).resolve().parent
TAUS=(30,60,120,300,600,1200,3600,7200)
MEAS=('oadev','tdev_ns')
def independent(err):
    # Form three consecutive phase averages per window. No rolling sum of
    # second differences, no imported metrology functions.
    assert err.shape[0]==1440 and np.isfinite(err).all()
    vals={}
    p=np.vstack([np.zeros((1,err.shape[1])),np.cumsum(err,axis=0,dtype=np.longdouble)])
    for tau in TAUS:
        m=tau//30
        a=err[2*m:]-err[m:-m]-(err[m:-m]-err[:-2*m])
        means=(p[m:]-p[:-m])/m
        d=(means[2*m:]-means[m:-m])-(means[m:-m]-means[:-2*m])
        assert len(d)==1440-3*m+1 and len(a)==1440-2*m
        vals[tau]=(float(np.sqrt(np.mean(a*a)/(2*tau**2))*1.e-9),float(np.sqrt(np.mean(d*d)/6)))
    return vals

def init(base,data):
    global R,original,streams
    sys.path.insert(0,str(base/'src'))
    import run_external_2026_study as R
    R._init_worker(str(data/'processed'))
    pack=R._G['freeze']
    assert not R.frozen_source_mismatches(pack)
    assert 'T0_geometry' in pack['long24h_networks'] and 'normal' in pack['long24h_scenarios']
    assert pack['long24h_repetitions']==1
    # Select the complete nominal T0 subset. All methods, products and filters
    # stay unchanged. The hook observes estimates only after state reconstruction.
    R._G['freeze']=dict(pack,long24h_scenarios=['normal'],long24h_networks=['T0_geometry'])
    original=getattr(R.compute_aerospace_metrics,"_prior",R.compute_aerospace_metrics)
    streams=[]
    def measure(estimate,truth,times,cfg,**kw):
        supplied=original(estimate,truth,times,cfg,**kw)
        assert kw['compute_stability'] and tuple(kw['taus_s'])==TAUS
        assert np.array_equal(times,np.arange(2880)*30.)
        v=estimate[-1440:,:,0]-truth[-1440:,:,0]
        # A separate, nonlinear common phase history checks the reference invariance.
        common=(50*np.sin(np.arange(1440)*.004)+np.arange(1440)*.05)[:,None]
        def drop(x):
            return x-x.mean(axis=1,keepdims=True)
        base=independent(drop(v))
        shifted=independent(drop(v+common))
        streams.append((base,shifted))
        return supplied
    measure._prior=original
    R.compute_aerospace_metrics=measure

def at(item):
    date,system,out=item
    start=monotonic()
    streams.clear()
    rows=R._run_date_system_shard(('long_24h',date,system))
    assert len(rows)==len(streams)==11
    table=[]
    for row,(calc,repeat) in zip(rows,streams):
        assert row['date']==date and row['system']==system
        assert row['network']=='T0_geometry' and row['scenario']=='normal'
        for tau in TAUS:
            oa,td=calc[tau]
            assert np.isclose(oa,row[f'oadev_tau{tau}s'],rtol=5e-11,atol=1.e-25)
            assert np.isclose(td,row[f'tdev_tau{tau}s_ns'],rtol=5e-11,atol=1.e-14)
            m=tau//30
            table.append(dict(date=date,system=system,method=row['method'],nodes=row['nodes'],tau_s=tau,
                overlapping_tdev_terms=1440-3*m+1,nonoverlap_blocks=1440//(3*m),
                oadev=oa,tdev_ns=td,
                abs_oadev_difference=abs(oa-row[f'oadev_tau{tau}s']),
                abs_tdev_difference_ns=abs(td-row[f'tdev_tau{tau}s_ns']),
                common_oadev_change=abs(oa-repeat[tau][0]),common_tdev_change_ns=abs(td-repeat[tau][1])))
    write(out,table)
    return f'{date} {system} verified in {monotonic()-start:.1f} s'

def write(dest,rows):
    with dest.with_suffix('.part').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    dest.with_suffix('.part').replace(dest)

def gather(files,dest,base):
    def read(path):
        with path.open(encoding='utf-8-sig',newline='') as f:
            return list(csv.DictReader(f))
    public={r['method']:r for r in read(base/'results_summary/external_2026_24h_summary.csv')
            if r['scenario']=='normal' and r['network']=='T0_geometry'}
    allrows=[r for file in sorted(files) for r in read(file)]
    assert len(allrows)==198*len(TAUS)
    allrows.sort(key=lambda x:(x['date'],x['system'],x['method'],int(x['tau_s'])))
    bydate=defaultdict(list)
    for r in allrows:
        bydate[r['method'],int(r['tau_s']),r['date']].append(r)
    dates=[]
    grouped=defaultdict(list)
    for (alg,t,day),rows in sorted(bydate.items()):
        assert len(rows)==3 and {r['system'] for r in rows}=={'galileo','bds3','gps'}
        v=dict(method=alg,tau_s=t,date=day,**{k:fmean(float(r[k]) for r in rows) for k in MEAS})
        dates.append(v)
        grouped[alg,t].append(v)
    stats=[]
    gaps=defaultdict(float)
    for (alg,t),q in sorted(grouped.items()):
        reference=public[alg]
        assert len(q)==6 and int(reference['records'])==18
        line=dict(method=alg,tau_s=t)
        for measure,original_field in zip(MEAS,(f'oadev_tau{t}s',f'tdev_tau{t}s_ns')):
            arr=[d[measure] for d in q]
            x=fmean(arr)
            delta=abs(x-float(reference[original_field]))
            assert delta <= abs(x)*1.e-9+(1.e-14 if measure=='tdev_ns' else 1.e-25),(measure,alg,t,x,delta)
            gaps[measure]=max(gaps[measure],delta)
            line[measure]=x
            line['min_date_'+measure]=min(arr)
            line['max_date_'+measure]=max(arr)
        stats.append(line)
    assert len(stats)==88 and len(dates)==528
    maxima={k:max(float(r[k]) for r in allrows) for k in allrows[0] if k.startswith(('abs_','common_'))}
    assert maxima['common_tdev_change_ns']<1e-10 and maxima['common_oadev_change']<1e-21
    write(dest/'per_run.csv',allrows)
    write(dest/'date_means.csv',dates)
    write(dest/'summary.csv',stats)
    report=dict(trajectories=len(allrows)//len(TAUS),window_samples=1440,tau_s=TAUS,
                series_values=len(allrows)*2,aggregate_values=len(stats)*2,
                largest_absolute_differences=maxima,largest_difference_from_published_mean=dict(gaps))
    (dest/'receipt.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    out=a.out.resolve()
    assert __debug__ and out!=HERE and a.workers>0
    src=Path(os.environ['AST_PUBLIC']).resolve()
    data=Path(os.environ['AST_DATA']).resolve()
    init(src,data)
    frozen=R._G['freeze']
    assert len(frozen['dates_24h'])==6
    tmp=out/'work'
    tmp.mkdir(exist_ok=True,parents=True)
    files=[]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=init,initargs=(src,data)) as pool:
        tasks=[]
        for day,s in product(frozen['dates_24h'],frozen['systems']):
            target=tmp/(day+'_'+s+'.csv')
            files.append(target)
            if a.resume and target.is_file():continue
            tasks.append(pool.submit(at,(day,s,target)))
        for task in as_completed(tasks):print(task.result(),flush=True)
    gather(files,out,src)
if __name__=='__main__':
    main()
