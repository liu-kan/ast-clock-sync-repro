"""Audit all T2 sensitivity inputs. Isolate age eligibility from extrapolation."""
from service import *
from multiprocessing import get_context
import constructive_observers as C
def init():
    R._init_worker(str(PROC))
def shard(inp):
    day,system,sc=inp
    g=R._G
    product=rp.product_variant(day,system,'raw',PROC,RAW,NAV)[0]
    seed=int(day.replace('-',''))*10+rp.SYSTEMS[system]
    scale,cfg=g['scale'],g['cfg']
    raw=rp.construct_observations(cfg,seed,g['scenarios'][sc],0,product)
    ij,vis,dist=rp.topology(product['positions_km'],5,6371.)
    du=np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'],seed,0,260])).random(vis.shape)
    rows=[]; counts=[]
    for net in g['freeze']['oosm_sensitivity_networks']:
        labels=dict(date=day,system=system,scenario=sc,network=net)
        dv=rp.simulate_delivery(ij,len(product['satellites']),raw['time_s'],vis,dist,raw['available'],
                             raw['z'],raw['sigma'],g['proto']['modes'][net],du)
        arr=dv['arrival_epoch']
        a=dv['available']
        sk=np.arange(len(arr))[:,None]
        assert np.all((arr<0)|(arr>=sk)) and np.array_equal(a,arr==sk)
        st=dv['packet_status']
        assert np.array_equal((st>0),arr>=0) and np.array_equal(st==1,a)
        K=len(arr)
        fresh,late1,late2,pending=[int((st==j).sum()) for j in [1,2,3,4]]
        assert np.array_equal(st==4,arr>=K)
        seen=np.logical_or.accumulate(a,axis=0)
        delayed=(arr>sk)&(arr<K)
        k,e=np.where(delayed)
        at=arr[k,e]
        used=seen[at,e]
        assert (at-k>=1).all() and (at-k<=2).all()
        assert np.array_equal(st==2,delayed&(arr-sk==1))
        assert np.array_equal(st==3,delayed&(arr-sk==2))
        counts.append(dict(**labels,captured=int((st>0).sum()),fresh=fresh,late1=late1,late2=late2,pending=pending,
            used1=int((used&(at-k==1)).sum()),used2=int((used&(at-k==2)).sum()),
            fresh_same_arrival=int(a[at,e].sum()),same_source=int(a[k,e].sum())))
        obs=dict(ij=ij,time_s=raw['time_s'],available=a,z=dv['z']/scale,sigma=dv['sigma']/scale,
               geom=np.zeros_like(a,dtype=float),hw=np.zeros_like(a,dtype=float))
        A=C._run_core(obs,cfg,'bdsr_async')['estimate']
        for age in range(3):
            allowed=np.where(arr-sk<=age,arr,-1)
            B,coverage=C._run_edge_memory_track(obs,cfg,q_ns=.001,nu=3.,gain=.5,use_oosm=age>0,
                        arrival_epochs=allowed,raw_z_all=raw['z'],raw_sigma_all=raw['sigma'])
            mask=(np.arange(K)>=30)&(coverage<.5)
            for m,est in [('student_t',B),('bdsr_async_plus',np.where(mask[:,None,None],B,A))]:
                v=rp.compute_aerospace_metrics(est*scale,raw['x'],raw['time_s'],cfg,compute_stability=False)
                rows.append(dict(**labels,method=m,limit=age,tail_ns=v['tail_mean_rmse_ns'],
                         attained=v['offline_attained'],confirmation_s=v['restricted_confirmation_s']))
    return rows,counts

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    opt=p.parse_args()
    out=opt.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    init()
    f=R._G['freeze']
    tasks=[(d,s,c) for d in f['dates_4h'] for s in f['systems'] for c in f['oosm_sensitivity_scenarios']]
    results=[];packets=[]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(opt.workers,initializer=init) as pool:
        for i,(r,q) in enumerate(pool.imap(shard,tasks),1):
            results.extend(r);packets.extend(q)
            if i%10==0:print('OOSM',i,len(tasks),flush=True)
    df=pd.DataFrame(results); ct=pd.DataFrame(packets)
    assert len(df)==2160 and len(ct)==360 and ct.same_source.sum()==0
    df.to_csv(out/'oosm_limits.csv',index=False)
    ct.to_csv(out/'oosm_packets.csv',index=False)
    summary=pd.read_csv(PKG/'results_summary/external_2026_oosm_sensitivity.csv').set_index(['network','scenario','method'])
    ag=df.groupby(['network','scenario','method','limit']).agg({'tail_ns':'mean','attained':'sum','confirmation_s':'mean'})
    for (net,sc,m,age),a in ag.iterrows():
        if age==1:continue
        code=m+'_oosm' if age==2 else (m if m!='student_t' else 'student_t_q0.001_a0.5')
        b=summary.loc[net,sc,code]
        assert a.attained==b.attained_count and abs(a.tail_ns-b.tail_mean_ns)<1e-9 and abs(a.confirmation_s-b.restricted_confirmation_s)<1e-8,(net,sc,m,age)
    print(ct.groupby('network').sum(numeric_only=True).to_string())
    print(ag.to_string())
if __name__=='__main__':main()
