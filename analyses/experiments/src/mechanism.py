"""Evaluate one-step history removal at the realized prediction and excitation transfer."""
import argparse,inspect,time
from multiprocessing import get_context
from run_panels import *
from service import inputs,PKG
from src.network_model import weights

def scores(ij,vis,state,offsets):
    """L_k^+ (b_{k+1}-b_k) on nominal T0, 0<=k<=14. Project out the mean."""
    n=state.shape[1]
    deltas=np.diff(state[:16,:,0],axis=0)
    i,j=ij
    out=[]
    for k in range(15):
        w=weights(vis[k].astype(float),ij,n)
        L=np.zeros((n,n))
        L[i,j]=L[j,i]=-w
        np.fill_diagonal(L,-np.sum(L,axis=1))
        E,V=np.linalg.eigh(L)
        inv=np.divide(1.,E,out=np.zeros_like(E),where=E>1.e-10)
        D=deltas[k]+offsets
        D-=D.mean(axis=1,keepdims=True)
        out.append(np.linalg.norm(((D@V)*inv)@V.T,axis=1)/np.sqrt(n))
    return np.mean(out,axis=0)

def sweep(day):
    prod,x,ij,vis,dist=prepare(day)
    idx=DATES.index(day)
    data,_=inputs(day)
    labs=[];offsets=[]
    for pat in PATTERNS:
        for A in [s*a for a in LEVELS for s in [-1,1]]:
            n=x['frozen'].shape[1]
            a=np.zeros(n)
            a[idx%n]=A
            a[(idx+n//2)%n]=A*{'one':0.,'same':.5,'opposite':-.5}[pat]
            labs.append(dict(date=day,variant='ramp',pattern=pat,A=A))
            offsets.append(a)
    values=scores(ij,vis,x['frozen'],np.array(offsets))
    for lab,v in zip(labs,values): lab.update(excitation_ns=v)
    for label,state in x.items():
        v=scores(ij,vis,state,np.zeros((1,state.shape[1])))[0]
        labs.append(dict(date=day,variant='os_'+label,pattern='',A=0,excitation_ns=v))
    pairs,origvis,_=rp.topology(data['positions_km'],5,6371.)
    for label in ('raw','frozen'):
        f=rp.product_variant(day,'galileo',label,PROC,RAW,NAV)[0]['x']
        v=scores(pairs,origvis,f,np.zeros((1,f.shape[1])))[0]
        labs.append(dict(date=day,variant='all_'+label,pattern='',A=0,excitation_ns=v))
    return labs

def instrument():
    """Read-only hook before the consensus accumulation. The original update still executes."""
    src=inspect.getsource(R.orig_run)
    old='        update = np.zeros((n, 2))'
    new='        audit(k, ij, n, admitted_now, quality, ramp, g, history, w)\n'+old
    assert src.count(old)==1
    env=dict(R.orig_run.__globals__)
    exec(compile(src.replace(old,new),'<read-only weight audit>','exec'),env)
    return env['run']

def diagnostic(sim,raw,focal):
    G=R._G
    cfg,scale=G['cfg'],G['scale']
    i,j=raw['ij']; cut=(i==focal)|(j==focal)
    trace=[]
    def audit(k,ij,n,eligible,q,ramp,g,H,w):
        if not 1<=k<60:return
        def sums(x):
            return np.bincount(i,x,minlength=n)+np.bincount(j,x,minlength=n)
        def cf(base):
            degree=sums(eligible)
            mu=np.divide(sums(base*eligible),degree,out=np.zeros(n),where=degree>0)
            den=mu[i]+mu[j]
            score=np.divide(2*base,den,out=np.zeros_like(base),where=den>0)*ramp*eligible*g
            return weights(score,ij,n)
        assert np.array_equal(w,cf(q*H))
        w1=cf(q)
        a=cut&eligible
        trace.append([k,w[cut].sum(),w1[cut].sum(),a.sum(),H[a].sum(),g[a].sum()])
    sim.__globals__['audit']=audit
    norm=dict(ij=raw['ij'],time_s=raw['time_s'][:60],available=raw['available'][:60],
              z=raw['z'][:60]/scale,sigma=raw['sigma'][:60]/scale,
              geom=np.zeros_like(raw['z'][:60]),hw=np.zeros_like(raw['z'][:60]))
    r=sim(norm,cfg,'ea_adts')
    r0=R.orig_run(norm,cfg,'ea_adts')
    for k in ['weights','history_final','estimate','admitted','events','states']:
        assert np.array_equal(r[k],r0[k])
    T=np.array(trace)
    assert T.shape==(59,6)
    cutw=T[:,1].sum(); cf=T[:,2].sum()
    assert cf>0
    return dict(weight=cutw/59,counterfactual=cf/59,ratio=cutw/cf,H_admitted=T[:,4].sum()/T[:,3].sum(),
                G_admitted=T[:,5].sum()/T[:,3].sum(),incident_count=int(T[:,3].sum()),
                more_weight_steps=int((T[:,1]-T[:,2]>1e-12).sum()),
                less_weight_steps=int((T[:,1]-T[:,2]<-1e-12).sum()))

def task(day):
    sim=instrument()
    labs=sweep(day)
    records=[]
    for mode in ['raw','frozen']:
        prod,_=rp.product_variant(day,'galileo',mode,PROC,RAW,NAV)
        b=prod['satellites'].tolist().index('E14')
        for rep in range(3):
            raw=rp.construct_observations(R._G['cfg'],seed_day(day),R._G['scenarios']['normal'],rep,prod)
            records.append(dict(date=day,rep=rep,variant='all_'+mode,A=0,target='E14',
                                **diagnostic(sim,raw,b)))
    for rep in range(3):
        base,_=observe(day,'normal',rep,'frozen')
        for A in [0]+[s*a for a in LEVELS for s in [-1,1]]:
            raw,b,c=ramp_data(base,DATES.index(day),A,'one')
            records.append(dict(date=day,rep=rep,variant='os_frozen' if not A else 'one',A=A,
                                target=raw['satellites'][b],**diagnostic(sim,raw,b)))
    return records,labs

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    out=args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    init()
    records=[]; labs=[]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(args.workers,initializer=init) as pool:
        for a,b in pool.imap(task,DATES):
            records+=a;labs+=b
            print(len(records),len(labs),flush=True)
    src=pd.read_csv(PKG/'results_summary/clock_trajectory_physics_12dates.csv')
    df=pd.DataFrame(labs)
    u=df[(df.variant=='all_raw')&(df.date<'2026')].excitation_ns
    assert np.allclose(u,src[src.system=='galileo'].sort_values('day').lpinv_d_rms_0_15_ns,rtol=0,atol=1e-10)
    df.to_csv(out/'graph_excitation.csv',index=False)
    pd.DataFrame(records).to_csv(out/'weight_probe.csv',index=False)
if __name__=='__main__': main()
