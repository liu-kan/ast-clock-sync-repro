"""Diagnostic only. Compare S7 and weight reallocation at fixed total instantaneous gain."""
import argparse,inspect,os
from multiprocessing import get_context
from service import *
import constructive_observers as C
from src.network_model import weights

def reallocate(w,weighted,ij,n):
    """Preserve the channel weight sum and degree <1 on the modified trajectory."""
    target=w.sum()
    if target<=0:return w
    i,j=ij
    ref=weighted*(target/weighted.sum())
    def degrees(x):
        return np.bincount(i,x,minlength=n)+np.bincount(j,x,minlength=n)
    d=degrees(w)
    v=degrees(ref)-d
    plus=v>0
    # Move toward rescaled S7 as far as possible up to the original unit degree cap.
    t=min(1.,float(np.min((1.-1e-10-d[plus])/v[plus],initial=1.)))
    assert 0<=t<=1
    ans=w+t*(ref-w)
    assert abs(ans.sum()-target)<1.e-11 and degrees(ans).max()<1
    return ans

def modified(arm):
    if arm=='base':return C._run_core
    src=inspect.getsource(C._run_core)
    mark='        val_p = alpha * w_p * residual[:, 0]'
    lines="""        qual = np.maximum(ac['quality_floor'], 1. / (1. + variance))
        qp = weights(base * qual * g_phase, ij, n)
        qd = weights(base * qual * g_drift, ij, n)
"""
    if arm=='quality': lines+='        w_p,w_d=qp,qd\n'
    else:lines+='        w_p,w_d=reallocate(w_p,qp,ij,n),reallocate(w_d,qd,ij,n)\n'
    assert src.count(mark)==1
    env=dict(C._run_core.__globals__,reallocate=reallocate)
    exec(compile(src.replace(mark,lines+mark),'<quality diagnostic>','exec'),env)
    return env['_run_core']

def init():
    R._init_worker(str(PROC))
    R._G['test']={name:modified(name) for name in ['base','quality','matched_gain']}
def run(task):
    day,system,sc,rep=task
    data=rp.product_variant(day,system,'raw',PROC,RAW,NAV)[0]
    G=R._G; cfg=G['cfg'];scale=G['scale']
    seed_day=int(day.replace('-',''))*10+rp.SYSTEMS[system]
    raw=rp.construct_observations(cfg,seed_day,G['scenarios'][sc],rep,data)
    zero=np.zeros_like(raw['sigma'])
    obs=dict(ij=raw['ij'],time_s=raw['time_s'],available=raw['available'],z=raw['z']/scale,
           sigma=raw['sigma']/scale,geom=zero,hw=zero)
    rows=[]
    for arm,f in G['test'].items():
        result=f(obs,cfg,method='bdsr_async',compute_spectral=False)
        v=rp.compute_aerospace_metrics(result['estimate']*scale,raw['x'],raw['time_s'],cfg,extra_result=result)
        rows.append(dict(date=day,system=system,scenario=sc,rep=rep,arm=arm,attained=v['offline_attained'],
            tail_ns=v['tail_mean_rmse_ns'],post_ns=v['post_fault_mean_rmse_ns']))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    out=args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    init()
    design=R._G['design']
    tasks=[(d,s,c,r) for d in design['reserved_dates'] for s in design['systems']
        for c in ('heterogeneous_5','storm_100') for r in range(10 if c=='heterogeneous_5' else 30)]
    results=[]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(args.workers,initializer=init) as pool:
        for i,rows in enumerate(pool.imap(run,tasks)):
            results.extend(rows)
            if i%20==0:print(i,len(tasks),flush=True)
    df=pd.DataFrame(results)
    df.to_csv(out/'quality_probe.csv',index=False)
    src=pd.read_csv(PKG/'results_summary/extension_summary.csv')
    for sc,a in df[df.arm=='base'].groupby('scenario'):
        v=src[(src.scenario==sc)&(src.method=='bdsr_async')&(src.network=='T0_geometry')].iloc[0]
        assert abs(a.tail_ns.mean()-v.tail_mean_ns)<1e-10 and (1-a.attained).sum()==v.not_attained
    print(df.groupby(['scenario','arm']).agg({'tail_ns':['mean','median','max'],'attained':'sum'}))
