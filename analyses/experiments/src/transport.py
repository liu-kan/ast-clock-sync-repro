"""Apply unchanged matching interventions to the original three-constellation 2026 records."""
from increments import *
import json
def group(task):
    day,sy,rep=task
    prod,_=rp.product_variant(day,sy,'raw',PROC,RAW,NAV)
    seed=int(day.replace('-',''))*10+rp.SYSTEMS[sy]
    cfg=R._G['cfg']
    ij,vis,dist=rp.topology(prod['positions_km'],5,6371.)
    du=np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'],seed,rep,260])).random(vis.shape)
    rows=[]
    for sc in R._G['freeze']['core_scenarios']:
        raw=rp.construct_observations(cfg,seed,R._G['scenarios'][sc],rep,prod)
        for net in ('T1_cap1','T2_cap1'):
            dv=rp.simulate_delivery(ij,len(prod['satellites']),raw['time_s'],vis,dist,raw['available'],
                                    raw['z'],raw['sigma'],R._G['proto']['modes'][net],du)
            est,aux=replay(raw,dv['available'])
            for variant,tr in zip(VARIANTS,est):
                v=rp.compute_aerospace_metrics(tr,raw['x'],raw['time_s'],cfg,compute_stability=False)
                rows.append(dict(date=day,system=sy,repetition=rep,network=net,scenario=sc,variant=variant,
                        **aux,attained=v['offline_attained'],tail=v['tail_mean_rmse_ns'],
                        post=v['post_fault_mean_rmse_ns'],confirmation_s=v['restricted_confirmation_s'],
                        reloss=v['re_loss_after_attain'],above_s=v['total_outage_post_s']))
    return rows
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    a.out=a.out.resolve()
    tmp=a.out/'work'
    tmp.mkdir(exist_ok=True,parents=True)
    init()
    freeze=R._G['freeze']
    tasks=list(itertools.product(freeze['dates_4h'],freeze['systems'],range(3)))
    files={p:tmp/('transport_'+'_'.join(map(str,p))+'.json') for p in tasks}
    todo=[p for p in tasks if not a.resume or not files[p].is_file()]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for j,(task,data) in enumerate(zip(todo,pool.imap(group,todo)),1):
            f=files[task]
            f.with_suffix('.tmp').write_text(json.dumps(data))
            f.with_suffix('.tmp').replace(f)
            if j%10==0:print(j,len(todo),flush=True)
    x=pd.DataFrame([r for p in tasks for r in json.loads(files[p].read_text())])
    assert len(x)==7200
    raw=pd.read_csv(PKG/'results_summary/external_2026_by_date.csv')
    raw=raw[(raw.method=='ea_adts')&raw.network.isin(['T1_cap1','T2_cap1'])]
    idx=['date','network','scenario']
    a0=x[x.variant=='original'].groupby(idx).agg(attained_count=('attained','sum'),
            tail_mean_ns=('tail','mean'),post_mean_ns=('post','mean'),
            restricted_confirmation_s=('confirmation_s','mean'))
    ref=raw.set_index(idx).loc[a0.index,a0.columns]
    err=(a0-ref).abs().max()
    print('core absolute differences',err,flush=True)
    assert len(a0)==200 and err.max()<1.e-9
    x.to_csv(a.out/'transport.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    for extra in [[],['system']]:
        m=x.groupby(extra+['network','scenario','variant']).agg(n=('date','size'),attained=('attained','sum'),
            tail=('tail','mean'),confirmation_s=('confirmation_s','mean'),reloss=('reloss','sum'),
            mean_above_s=('above_s','mean'),post=('post','mean'))
        m.to_csv(a.out/('transport_system.csv' if extra else 'transport_summary.csv'))
        if not extra:print(m.to_string(),flush=True)
if __name__=='__main__':main()
