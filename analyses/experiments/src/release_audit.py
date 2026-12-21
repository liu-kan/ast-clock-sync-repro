"""Audit the origin of a stored increment on cached release, including mixed detection paths.
A separate sensitivity arm initializes the reference at synchronous detections only.
No file in the base study is modified. No change is made to the candidate time window.
"""
from service import *
from multiprocessing import get_context
import inspect
import constructive_observers as C

def version(refresh):
    s=inspect.getsource(C._run_core)
    def insert(key,extra):
        nonlocal s
        assert s.count(key)==1,key
        s=s.replace(key,extra+key)
    insert('    node_pre_jump_d = np.zeros(n, dtype=float)', '''    detection=np.zeros(n,dtype=int)
    sync_ref=np.zeros(n)
    audit=[]
    count_gaps=0
''')
    insert('            if async_window > 0 and np.any(a):\n                active_nodes =', '''            detection[detected]=1
            sync_ref[detected]=predicted[detected,1]
'''+('            node_pre_jump_d[detected]=sync_ref[detected]\n' if refresh else ''))
    insert('                        node_pre_jump_d[node] = d_ref','                        detection[node]=2\n')
    insert('                            if abs(d12 - d01) <= slope_tol:', '''                            if max(t1-t0,t2-t1)>1:
                                count_gaps+=1
''')
    insert('                    d_ref = node_pre_jump_d[node]', '''                    audit.append((k,node,detection[node],node_pre_jump_d[node],sync_ref[node],predicted[node,1],node_det_k[node],node_jump_start_k[node]))
''')
    insert('        estimate=trajectory,','        audit=audit, nonconsecutive=count_gaps,\n')
    ns=dict(C._run_core.__globals__)
    exec(compile(s,'<audit cached release>', 'exec'),ns)
    return ns['_run_core']
def init():
    R._init_worker(str(PROC))
    R._G['audit']=[version(False),version(True)]
def run(task):
    d,sy,sc,rep=task
    cfg,proto,freeze,scale=R._G['cfg'],R._G['proto'],R._G['freeze'],R._G['scale']
    product=rp.product_variant(d,sy,'raw',PROC,RAW,NAV)[0]
    seed=int(d.replace('-',''))*10+rp.SYSTEMS[sy]
    pairs,vis,dist=rp.topology(product['positions_km'],cfg['public_protocol']['neighbors'],6371.)
    raw=rp.construct_observations(cfg,seed,R._G['scenarios'][sc],rep,product)
    du=np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'],seed,rep,260])).random(vis.shape)
    rows=[];events=[]
    for net in rp.NETWORKS:
        labels=dict(date=d,system=sy,scenario=sc,repetition=rep,network=net)
        dv=rp.simulate_delivery(pairs,raw['x'].shape[1],raw['time_s'],vis,dist,
                                raw['available'],raw['z'],raw['sigma'],proto['modes'][net],du)
        zero=np.zeros_like(dv['sigma'])
        obs=dict(ij=pairs,time_s=raw['time_s'],available=dv['available'],z=dv['z']/scale,sigma=dv['sigma']/scale,geom=zero,hw=zero)
        base,refresh=R._G['audit']
        res=base(obs,cfg,'bdsr_async')
        if rep==0 and d.endswith('01-10'):
            assert np.array_equal(res['estimate'], C._run_core(obs,cfg,'bdsr_async')['estimate'])
        e=res['audit']
        mixed=0
        for k,node,flag,stored,sync,pred,det,old in e:
            assert flag in (1,2)
            mixed+=int(flag==1)
            events.append(dict(**labels,k=int(k),node=int(node),detection='sync' if flag==1 else 'cache',
                      ref=stored*scale,synchronous_prediction=sync*scale if flag==1 else np.nan,
                      at_release=pred*scale,trigger_k=int(det),origin_k=int(old)))
        def measures(o):
            z=rp.compute_aerospace_metrics(o['estimate']*scale,raw['x'],raw['time_s'],cfg,extra_result=o,compute_stability=False)
            return [z['offline_attained'],z['tail_mean_rmse_ns'],z['post_fault_mean_rmse_ns'],z['restricted_confirmation_s']]
        a=measures(res)
        if mixed:
            alt=refresh(obs,cfg,'bdsr_async')
            b=measures(alt)
            diff=np.max(abs(res['estimate'][:,:,0]-alt['estimate'][:,:,0]))*scale
        else:
            b=a;diff=0.
        row=dict(**labels,detect=int((res['events']==1).sum()),release=int((res['events']==2).sum()),cache=len(e),
                via_sync=mixed,gapped=res['nonconsecutive'],peak_uncentred_change_ns=diff)
        for key,x,y in zip(['attained','tail','post','conf'],a,b):
            row[key]=x
            row['refresh_'+key]=y
        rows.append(row)
    return rows,events
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=5)
    p.add_argument('--resume',action='store_true')
    opt=p.parse_args()
    out=opt.out.resolve()
    tmp=out/'work'
    tmp.mkdir(exist_ok=True,parents=True)
    import json
    init()
    f=R._G['freeze']
    todo=[(d,sy,sc,r) for d in f['dates_4h'] for sy in f['systems'] for sc in f['core_scenarios'] for r in range(3)]
    assert len(todo)==900
    files={task:tmp/('release_'+'_'.join(map(str,task))+'.json') for task in todo}
    pending=[k for k,v in files.items() if not opt.resume or not v.exists()]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(opt.workers,initializer=init) as pool:
        for i,(k,data) in enumerate(zip(pending,pool.imap(run,pending)),1):
            a=files[k]
            a.with_suffix('.tmp').write_text(json.dumps(data))
            a.with_suffix('.tmp').replace(a)
            if i%30==0:print('release',i,len(pending),flush=True)
    rows=[];ev=[]
    for file in files.values():
        a,b=json.loads(file.read_text());rows.extend(a);ev.extend(b)
    df=pd.DataFrame(rows)
    g=pd.DataFrame(ev)
    ref=pd.read_csv(PKG/'results_summary/external_2026_core_summary.csv')
    ref=ref[ref.method=='bdsr_async'].set_index(['network','scenario'])
    assert len(df)==4500 and len(g)==df.cache.sum()
    for k,sub in df.groupby(['network','scenario']):
        a=ref.loc[k]
        assert len(sub)==a.records and sub.attained.sum()==a.attained_count
        for key,target in [('tail','tail_mean_ns'),('post','post_mean_ns'),('conf','restricted_confirmation_s')]:
            assert abs(sub[key].mean()-a[target])<1e-8,(k,key)
    for a,name in [(df,'release_paths'),(g,'cached_releases')]:
        a.to_csv(out/(name+'.csv.gz'),index=False,compression=dict(method='gzip',mtime=0))
    print(df.groupby('network')[['detect','release','cache','via_sync','gapped','attained','refresh_attained']].sum().to_string())
    print('changed',int((df.peak_uncentred_change_ns>0).sum()),'mixed runs',int((df.via_sync>0).sum()))
if __name__=='__main__':main()
