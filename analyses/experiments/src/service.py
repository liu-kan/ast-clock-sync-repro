"""Repeatable intersection of time-specific GSC service lists and 4 h Galileo data.
See sources/status25.md, status26.md. The set is constant inside each sampled window.
"""
from pathlib import Path
import sys,os,argparse,csv
from functools import lru_cache
import hashlib
from datetime import datetime,timedelta
import numpy as np
import pandas as pd
DIR=Path(__file__).resolve().parents[1]
ROOT=DIR.parents[1]
PKG=Path(os.environ.get('AST_PUBLIC',ROOT)).resolve()
DATA=Path(os.environ.get('AST_DATA',ROOT/'data')).resolve()
PROC,RAW=DATA/'processed',DATA/'raw'
NAV=Path(os.environ.get('AST_NAV',RAW/'broadcast_navigation')).resolve()
sys.path.insert(0,str(PKG/'prior_sensitivity/src'))
import run_prior_sensitivity as rp
R,bp=rp.R,rp.bp
DATES=sorted(rp.ALL_DATES)

@lru_cache(maxsize=1)
def rosters():
    # The dated study selections and their GSC citations live in the data record.
    with (DIR/'sources/service_rosters.csv').open(encoding='utf-8',newline='') as f:
        rows=list(csv.DictReader(f))
    if [r['date'] for r in rows]!=DATES:
        raise ValueError('Service roster dates do not match the study protocol')
    out={}
    for row in rows:
        sats=frozenset(row['prns'].split())
        if len(sats)!=int(row['count']) or {'E14','E18'}&sats:
            raise ValueError('Invalid service roster for '+row['date'])
        out[row['date']]=sats
    return out

def official(day):
    return set(rosters()[day])

def inputs(day):
    file=PROC/rp.FOLDER[day]/(day.replace('-','')+'_galileo.npz')
    with np.load(file,allow_pickle=False) as f:
        x={k:f[k] for k in ('x','time_s','positions_km','satellites','gps_seconds_of_day','clock_product_ns')}
    assert np.array_equal(x['gps_seconds_of_day'],43200+np.arange(480)*30)
    return x,file

def load(day):
    data,file=inputs(day)
    service=official(day)
    sats=data['satellites'].tolist()
    keep=np.array([s in service for s in sats])
    sat=data['satellites'][keep]
    assert sat.tolist()==sorted(set(sats)&service)
    clock=data['clock_product_ns'][:,keep]
    nav=bp.nav_records(NAV,day)
    prior,info=bp.prior(nav,[],day,sat,data['gps_seconds_of_day'],'frozen')
    assert np.isfinite(prior).all(),(day,info)
    x={'raw':bp.residual_x(clock,0.),'frozen':bp.residual_x(clock,prior)}
    assert np.max(np.abs((data['x'][:,keep,0]-data['x'][:,keep,0].mean(axis=1,keepdims=True))-x['raw'][:,:,0]))<1e-6
    prod=dict(satellites=sat,time_s=data['time_s'],positions_km=data['positions_km'][:,keep,:])
    return prod,x,info

def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()

def roster(out):
    summary=[]; records=[]
    for day in DATES:
        d,file=inputs(day)
        prod,x,info=load(day)
        service=official(day)
        n=set(d['satellites'].tolist())
        kept=set(prod['satellites'].tolist())
        def csv(s): return ' '.join(sorted(s))
        row=dict(date=day,official=len(service),product=len(n),retained=len(kept),excluded=csv(n-service),
            absent_from_product=csv(service-n),retained_prns=csv(kept),npz_sha256=digest(file),
            nav_sha256=digest(bp.nav_file(NAV,day)))
        for mode,state in x.items():
            row[mode+'_max_abs_mean_step_ns']=np.max(np.abs(np.mean(30*state[1:,:,1],axis=0)))
        summary.append(row)
        nav=bp.nav_records(NAV,day)
        start=datetime.fromisoformat(day)+timedelta(hours=12)
        for sat in sorted(n|service):
            m=dict(date=day,prn=sat,in_os=int(sat in service),in_product=int(sat in n),retained=int(sat in kept))
            rec=bp.select(nav,sat,start) or bp.select(nav,sat,start,bp.FNAV_BITS)
            if rec:
                m.update(toc=rec['toc'].isoformat(),src=rec['src'],age_min=(start-rec['toc']).total_seconds()/60,
                    health=rec['health'],sisa=rec['sisa'],tx_known=int(rec['trans'] is not None),af1=rec['af'][1])
                if sat in kept: assert str(rec['toc'])==info[sat]['toc']
            records.append(m)
    df=pd.DataFrame(summary); detail=pd.DataFrame(records)
    df.to_csv(out/'service_dates.csv',index=False)
    detail.to_csv(out/'service_records.csv',index=False)
    print(df.iloc[:,:6].to_string(index=False))
    print(df[['official','product','retained']].sum())
    print(detail[detail.retained==1].groupby(['health','src','tx_known'],dropna=False).size())
    print(detail[detail.retained==1][['age_min','sisa']].describe())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=DIR/'results')
    args=p.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    roster(args.out)
