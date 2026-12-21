"""Fixed-state Rayleigh quotients and whole-trajectory history intervention on full Galileo T0."""
from mechanism import *
from mechanism import weights
def trace_one(day,mode,rep,prod):
    G=R._G; scale=G['scale']
    raw=rp.construct_observations(G['cfg'],seed_day(day),G['scenarios']['normal'],rep,prod)
    obs=dict(ij=raw['ij'],time_s=raw['time_s'],available=raw['available'],z=raw['z']/scale,sigma=raw['sigma']/scale,
             geom=np.zeros_like(raw['sigma']),hw=np.zeros_like(raw['sigma']))
    sims=instrument()
    T=[]
    def audit(k,ij,n,eligible,q,ramp,g,H,w):
        i,j=ij
        def sums(x):return np.bincount(i,x,minlength=n)+np.bincount(j,x,minlength=n)
        def cf(b):
            degree=sums(eligible)
            mu=np.divide(sums(b*eligible),degree,out=np.zeros(n),where=degree>0)
            den=mu[i]+mu[j]
            return weights(np.divide(2*b,den,out=np.zeros_like(b),where=den>0)*ramp*eligible*g,ij,n)
        assert np.array_equal(w,cf(H*q))
        T.append([w.copy(),cf(q),cf(q)*0.+eligible, H.copy(),g.copy()])
    sims.__globals__['audit']=audit
    orig=sims(obs,G['cfg'],'ea_adts')
    extra=R.orig_run(obs,G['cfg'],'ea_adts')
    assert np.array_equal(extra['estimate'],orig['estimate'])
    cc=deepcopy(G['cfg']);cc['algorithm']['history_rate']=0.
    fixed=R.orig_run(obs,cc,'ea_adts')
    ablation=R.orig_run(obs,G['cfg'],'no_history')
    assert np.array_equal(ablation['estimate'],fixed['estimate'])
    est=extra['estimate']*scale
    diff=est[:-1,:,0]+est[:-1,:,1]-raw['x'][1:,:,0]
    diff-=diff.mean(axis=1,keepdims=True)
    norm2=np.sum(diff**2,axis=1)
    i,j=raw['ij']
    we,cf,valid,H,g=np.array(T,dtype=float)[1:].transpose(1,0,2)
    assert (norm2>0).all()
    ray=lambda w:np.sum(w*(diff[:,i]-diff[:,j])**2,axis=1)/norm2
    a,b=ray(we),ray(cf)
    sat=np.array(prod['satellites'])
    ids={s:np.where(sat==s)[0][0] for s in ('E11','E14','E16') if s in sat}
    nd=np.argmax(abs(diff),axis=1)
    starts=dict(early=(1,60),acquisition=(60,120),middle=(120,240),evaluation=(240,480),tail=(380,480))
    trace=[]
    for block,(start,stop) in starts.items():
        loc=slice(start-1,stop-1)
        r=dict(date=day,variant=mode,rep=rep,block=block,weight=we[loc].sum(axis=1).mean(),
            weight_cf=cf[loc].sum(axis=1).mean(),rho=a[loc].mean(),rho_cf=b[loc].mean(),
            rho_ratio=a[loc].sum()/b[loc].sum() if b[loc].sum()>0 else np.nan,
            rms_forecast=np.sqrt(norm2[loc]/len(sat)).mean(),
            largest=sat[np.argmax(np.bincount(nd[loc]))],pred_max=np.max(abs(diff[loc])))
        for s,idx in ids.items():
            cut=(i==idx)|(j==idx)
            offered=valid[loc][:,cut]
            r[s+'_w']=we[loc][:,cut].sum(axis=1).mean()
            r[s+'_w1']=cf[loc][:,cut].sum(axis=1).mean()
            r[s+'_H']=float((H[loc][:,cut]*offered).sum()/offered.sum()) if offered.sum()>0 else np.nan
            r[s+'_G']=float((g[loc][:,cut]*offered).sum()/offered.sum()) if offered.sum()>0 else np.nan
        trace.append(r)
    rows=[]
    for name,data in [('ea_adts',orig),('H1',fixed)]:
        v=rp.compute_aerospace_metrics(data['estimate']*scale,raw['x'],raw['time_s'],G['cfg'],extra_result=data)
        rows.append(dict(date=day,variant=mode,rep=rep,method=name,tail_ns=v['tail_mean_rmse_ns'],
                        attained=v['offline_attained'],events=v['detection_events'],releases=v['release_events']))
    return rows,trace

def one(task):
    day,mode=task
    prod=rp.product_variant(day,'galileo',mode,PROC,RAW,NAV)[0]
    rows=[];trace=[]
    for rep in range(3):
        a,b=trace_one(day,mode,rep,prod)
        rows+=a;trace+=b
    return rows,trace
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    out=a.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    init()
    rows=[];trace=[]
    tasks=[(d,m) for d in DATES for m in ('raw','frozen')]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for r,t in pool.imap(one,tasks):
            rows+=r;trace+=t
            print(len(rows),len(trace),flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(out/'history_trajectory.csv',index=False)
    pd.DataFrame(trace).to_csv(out/'rayleigh_probe.csv',index=False)
    print(df.groupby(['variant','method']).agg({'attained':['sum','size'],'tail_ns':'mean','events':'sum'}))
if __name__=='__main__':main()
