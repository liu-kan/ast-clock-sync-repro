"""Ordered products for the shared-matrix observer, with pathwise hold tests (S14, S22).
Only record full-precision weights and ages. Do not provide reference data to the observer.
"""
import argparse, inspect, json, os, time
from pathlib import Path
from functools import lru_cache
from multiprocessing import get_context
from run_panels import DATES, PROC, RAW, NAV, R, init, np, observe, pd, rp, seed_day, transmit

NET=('T0_geometry','T1_cap1','T2_cap1')
IDS=['roster','variant','A','network','method']
TERMS=('signal','phase','difference','reset')
TOL=1.e-8

@lru_cache(maxsize=1)
def traced():
    code=inspect.getsource(R.orig_run)
    line='        hat = predicted + update'
    assert code.count(line)==1
    ns=dict(R.orig_run.__globals__)
    code=code.replace(line,'        record(k,w,gap)\n'+line)
    exec(compile(code,'<record shared weights and gaps>','exec'),ns)
    return ns['run']

def center(a):
    return a-a.mean(axis=1,keepdims=True)

def rms(a):
    return np.sqrt(np.mean(a*a,axis=1))

def peak(a):
    return np.lib.stride_tricks.sliding_window_view(a[240:],15).max(axis=1)

def ramp(base,focal,ampl,noisy):
    x=np.zeros_like(base['x'])
    step=np.zeros(x.shape[1])
    step[focal]=ampl
    step-=step.mean()
    x[:,:,0]=np.arange(len(x))[:,None]*step
    x[1:,:,1]=step/30.
    i,j=base['ij']
    z=x[:,i,0]-x[:,j,0]
    if noisy:
        b=base['x'][:,:,0]
        z+=base['z']-(b[:,i]-b[:,j])
    return dict(base,x=x,z=z)

def assess(raw,mask,method,clean):
    cfg,scale=R._G['cfg'],R._G['scale']
    alpha=cfg['algorithm']['alpha']
    theta=cfg['metrics']['threshold_ns']*scale
    i,j=raw['ij']
    b=raw['x'][:,:,0]
    T,n=b.shape
    assert T==480 and len(i)==len(set(zip(i,j))) and (i<j).all()
    assert np.max(abs(b[0]))==0. and np.allclose(b.mean(axis=1),0.,rtol=0.,atol=1e-9)
    w=np.empty(mask.shape)
    gap=np.empty(mask.shape,dtype=np.int64)
    def record(k,wk,gk):
        w[k]=wk
        gap[k]=gk
    obs=dict(ij=raw['ij'],time_s=raw['time_s'],available=mask,
             z=np.where(mask,raw['z'],np.nan)/scale,sigma=np.where(mask,raw['sigma'],np.nan)/scale,
             geom=np.zeros_like(raw['sigma']),hw=np.zeros_like(raw['sigma']))
    sim=traced()
    sim.__globals__['record']=record
    try:
        res=sim(obs,cfg,'no_history' if method=='H1' else 'ea_adts')
    finally:
        del sim.__globals__['record']
    assert np.array_equal(res['admitted'],w>0) and not w[0].any()
    est=res['estimate']*scale
    assert not est[0].any()
    score=rp.compute_aerospace_metrics(est,raw['x'],raw['time_s'],cfg,extra_result=res,compute_stability=False)
    assert score['threshold_ns']==theta

    # Rebuild M directly from edges, independent of the observer's two-state update.
    M=np.broadcast_to(np.eye(n),(T,n,n)).copy()
    M[:,i,j]=M[:,j,i]=alpha*w
    diag=np.arange(n)
    M[:,diag,diag]-=M.sum(axis=2)-1.
    assert M.min()>=0 and np.max(abs(M.sum(axis=2)-1.))<1.e-13
    k,e=np.where(w>0)
    g=gap[k,e]
    prv=k-g
    assert (g>0).all() and (prv>=0).all() and mask[prv,e].all() and mask[k,e].all()
    ii,jj=i[e],j[e]
    d=np.diff(b,axis=0,prepend=b[:1])
    d[0]=d[1]
    assert np.max(abs(d[1:]-raw['x'][1:,:,1]*30.))<1.e-9
    c=np.diff(d,axis=0,prepend=d[:1])
    mc=-(M@c[:,:,None])[:,:,0]
    def flow(x):
        z=x*(alpha*w[k,e])
        return (np.bincount(k*n+ii,z,minlength=T*n)-np.bincount(k*n+jj,z,minlength=T*n)).reshape(T,n)
    true=b[:,i]-b[:,j]
    xi=raw['z']-true
    P=flow(xi[k,e])
    Q=flow((xi[k,e]-xi[prv,e])/g)
    D=flow((true[k,e]-true[prv,e])/g-(d[k,ii]-d[k,jj]))
    Z=center(res['phase_resets']*scale)
    # Time ordered product plus four propagated source terms. At epoch zero
    # the reference and estimate are anchored. Define d[0]=d[1] in this identity.
    v=-d[0].copy()
    vp=np.zeros((n,4))
    vd=np.zeros((n,4))
    phase=np.zeros((T,n,4))
    delta=np.zeros((T,n))
    delta[0]=v
    for h in range(1,T):
        v=M[h]@v
        vp=M[h]@(vp+vd)
        vd=M[h]@vd
        vp[:,0]+=mc[h]
        vd[:,0]+=mc[h]+D[h]
        vp[:,1]+=P[h]
        vd[:,2]+=Q[h]
        vp[:,3]+=Z[h]
        phase[h]=vp
        phase[h,:,0]+=h*v
        delta[h]=vd[:,0]+vd[:,2]+v
    ep=phase.sum(axis=2)
    if clean:
        # Exact relative phases still permit the autonomous detector to trigger a replacement.
        assert not P.any() and not Q.any(),(np.max(abs(P)),np.max(abs(Q)))
        assert np.max(abs(vp[:,0]))<TOL,np.max(abs(vp[:,0]))
        if not Z.any():
            assert np.max(abs(ep[-1]-(T-1)*v))<TOL
    observed=center(est[:,:,0]-b)
    actual_d=center(est[:,:,1]-d)
    ep_err=np.max(abs(observed-ep))
    de_err=np.max(abs(actual_d-delta))
    # Independent reverse traversal of the explicit sum at start and end of evaluation.
    fp=mc+P+Z
    fd=mc+D+Q
    prod_err=0.
    for end in (240,479):
        J=np.eye(n)
        total=np.zeros(n)
        for u in range(end,0,-1):
            total+=J@(fp[u]+(end-u)*fd[u])
            J=J@M[u]
        total-=end*(J@d[0])
        prod_err=max(prod_err,np.max(abs(total-observed[end])))
    assert max(ep_err,de_err,prod_err)<TOL,(ep_err,de_err,prod_err)
    # Do not infer a miss merely because the sum of the norms exceeds the threshold.
    z=rms(phase)
    upper=z.sum(axis=1)
    individual=2*z-upper[:,None]
    lower=np.maximum(0.,individual.max(axis=1))
    err=rms(observed)
    assert (lower-err).max()<TOL and (err-upper).max()<TOL
    lo,hi=peak(lower).min(),peak(upper).min()
    good=np.flatnonzero(peak(err)<=theta)
    attained=int(len(good)>0)
    sec=(good[0]+14)*30 if attained else 7170
    hit,miss=int(hi<=theta-TOL),int(lo>theta+TOL)
    assert not (hit and not attained) and not (miss and attained)
    assert attained==score['offline_attained'] and sec==score['restricted_confirmation_s']
    assert abs(err[-100:].mean()-score['tail_mean_rmse_ns'])<1e-13
    rec=dict(attained=attained,confirm_s=sec,tail_ns=err[-100:].mean(),cert_hit=hit,cert_miss=miss,
        open_case=1-hit-miss,min_peak_lower=lo,min_peak_upper=hi,min_peak_actual=peak(err).min(),
        phase_error=ep_err,increment_error=de_err,reverse_error=prod_err,
        replacements=int(score['release_events']),detections=int(score['detection_events']),
        runs_with_release=int(score['release_events']>0),condition_ns=theta)
    for l,name in enumerate(TERMS):
        rec[name+'_tail']=z[-100:,l].mean()
        rec[name+'_miss']=int(peak(individual[:,l]).min()>theta+TOL)
        assert rec[name+'_miss']<=miss
    return rec


def sample(task):
    day,kind,out,skip=task
    file=out/'work'/f'window_{day}_{kind}.json'
    if skip and file.is_file():return
    rows=[]
    def collect(raw,mask,roster,variant,A,net,method,rep):
        v=assess(raw,mask,method,variant=='exact')
        rows.append(dict(date=day,repetition=rep,roster=roster,variant=variant,A=A,network=net,method=method,**v))
    if kind=='full':
        for source in ('raw','frozen'):
            prod=rp.product_variant(day,'galileo',source,PROC,RAW,NAV)[0]
            for rep in range(3):
                a=rp.construct_observations(R._G['cfg'],seed_day(day),R._G['scenarios']['normal'],rep,prod)
                for method in ('ea_adts','H1'):
                    collect(a,a['available'],'all',source,0,NET[0],method,rep)
    else:
        rep=int(kind)
        base,du=observe(day,'normal',rep,'frozen')
        focal=DATES.index(day)%base['x'].shape[1]
        for net in NET:
            mask=transmit(day,base,du,net)['available']
            collect(base,mask,'screened','frozen',0,net,'ea_adts',rep)
            for A in (8,24):
                for label in ('exact','noisy'):
                    a=ramp(base,focal,A,label=='noisy')
                    for method in (('ea_adts','H1') if net==NET[0] else ('ea_adts',)):
                        collect(a,mask,'screened',label,A,net,method,rep)
    file.with_suffix('.part').write_text(json.dumps(rows,allow_nan=False,default=lambda x:x.item()))
    file.with_suffix('.part').replace(file)

def verify_old(df,ref):
    def read(name):return pd.read_csv(ref/name,float_precision='round_trip')
    a=read('history_trajectory.csv').rename(columns={'rep':'repetition'})
    b=read('service.csv.gz')
    b=b[(b.method=='ea_adts')&(b.scenario=='normal')&(b.variant=='frozen')&b.network.isin(NET)]
    cols=['date','repetition']+IDS+['attained','tail_ns']
    old=pd.concat([a.assign(roster='all',network=NET[0],A=0)[cols],b.assign(roster='screened',A=0).rename(
        columns={'offline_attained':'attained','tail_mean_rmse_ns':'tail_ns'})[cols]],ignore_index=True)
    m=df[df.A==0].merge(old,on=cols[:-2],validate='one_to_one',suffixes=('','_ref'))
    assert len(m)==len(old)==672 and (m.attained==m.attained_ref).all()
    deviation=max(abs(m.tail_ns-m.tail_ns_ref))
    assert deviation<1.e-11,deviation
    print('672 reference trajectories, maximum tail difference (ns)',deviation)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    out=a.out.resolve()
    (out/'work').mkdir(exist_ok=True,parents=True)
    jobs=[(day,k,out,a.resume) for k in ('full','0','1','2') for day in DATES]
    clock=time.monotonic()
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for k,_ in enumerate(pool.imap_unordered(sample,jobs),1):
            if k%8==0:print(k,'of',len(jobs),'elapsed',round(time.monotonic()-clock),'s',flush=True)
    records=[r for day,k,_,__ in jobs for r in json.loads((out/'work'/f'window_{day}_{k}.json').read_text())]
    df=pd.DataFrame(records).sort_values(IDS+['date','repetition'])
    assert len(df)==2208 and not df.duplicated(IDS+['date','repetition']).any()
    verify_old(df,out if (out/'history_trajectory.csv').is_file() else Path(__file__).resolve().parents[1]/'results')
    print('maximum errors',df[['phase_error','increment_error','reverse_error']].max())
    df.to_csv(out/'finite_window.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    sums=['attained','cert_hit','cert_miss','open_case','runs_with_release','replacements','detections']+[t+'_miss' for t in TERMS]
    means=['tail_ns','min_peak_lower','min_peak_actual','min_peak_upper']+[t+'_tail' for t in TERMS]
    g=df.groupby(IDS)
    h=pd.concat([g.size().rename('n'),g[sums].sum(),g[means].mean()],axis=1).reset_index()
    assert (h.n==96).all() and ((h.cert_hit+h.cert_miss+h.open_case)==h.n).all()
    h.to_csv(out/'finite_summary.csv',index=False)

if __name__=='__main__':main()
