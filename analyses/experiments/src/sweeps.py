"""Reconstruct the 29 by 144 development sensitivity evaluations and test selection dependence."""
from service import *
from multiprocessing import get_context
from copy import deepcopy
from variation import run_bdsr_variant
from external_sota_observers import run as sota
import json
def init():
    R._init_worker(str(PROC))
    R._G['grid']=pd.read_csv(PKG/'results_summary/bdsr_sensitivity_dev_val.csv')[['parameter','value']].to_dict('records')
def job(x):
    panel,day,sy,sc,rep=x
    product=rp.product_variant(day,sy,'raw',PROC,RAW,NAV)[0]
    seed=int(day.replace('-',''))*10+rp.SYSTEMS[sy]
    G=R._G
    cfg,scale=G['cfg'],G['scale']
    raw=rp.construct_observations(cfg,seed,G['scenarios'][sc],rep,product)
    ij,vis,dist=rp.topology(product['positions_km'],5,6371.)
    du=np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'],seed,rep,260])).random(vis.shape)
    rows=[]
    for net in (('T0_geometry','T1_cap1','T2_cap4') if panel=='sensitivity' else rp.NETWORKS):
        labels=dict(date=day,system=sy,repetition=rep,scenario=sc,network=net)
        dv=rp.simulate_delivery(ij,len(product['satellites']),raw['time_s'],vis,dist,raw['available'],
                             raw['z'],raw['sigma'],G['proto']['modes'][net],du)
        zero=np.zeros_like(dv['sigma'])
        obs=dict(ij=ij,time_s=raw['time_s'],available=dv['available'],z=dv['z'],sigma=dv['sigma'],geom=zero,hw=zero)
        def add(est,kw):
            v=rp.compute_aerospace_metrics(est,raw['x'],raw['time_s'],cfg,compute_stability=False)
            rows.append(dict(**labels,**kw,attained=v['offline_attained'],tail_ns=v['tail_mean_rmse_ns'],
                post_ns=v['post_fault_mean_rmse_ns'],confirmation_s=v['restricted_confirmation_s']))
        if panel=='sensitivity':
            norm=dict(obs,z=dv['z']/scale,sigma=dv['sigma']/scale)
            for par in G['grid']:
                kw=dict(decoupled_drift=True,precision_weighted=True,drift_reset=True,async_window=8)
                key=par['parameter']
                kw['kappa' if key=='huber_kappa' else key]=par['value']
                est=run_bdsr_variant(norm,cfg,**kw)
                add(est*scale,par)
        else:
            for gamma in [0.0,0.2]:
                est=sota(obs,method='dkcf',process_sd_ns_per_step=.001,consensus_gain=gamma)['estimate']
                add(est,dict(gain=gamma))
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--panels',nargs='+',choices=['sensitivity','gain'],default=['sensitivity','gain'])
    opt=p.parse_args();out=opt.out.resolve()
    tmp=out/'work'
    tmp.mkdir(exist_ok=True,parents=True)
    init()
    f=R._G['freeze']
    for panel in opt.panels:
        if panel=='sensitivity':
            tasks=[(panel,d,s,c,0) for d in DATES[:8] for s in f['systems'] for c in ['clock_jump','storm_100']]
            assert max(DATES[:8])=='2025-10-24'
        else:
            tasks=[(panel,d,s,c,r) for d in f['dates_4h'] for s in f['systems'] for c in f['core_scenarios'] for r in range(3)]
        files={k:tmp/('_'.join(map(str,k))+'.json') for k in tasks}
        pending=[k for k,v in files.items() if not opt.resume or not v.exists()]
        with get_context('fork' if os.name=='posix' else 'spawn').Pool(opt.workers,initializer=init) as pool:
            for i,(task,rs) in enumerate(zip(pending,pool.imap(job,pending)),1):
                a=files[task]
                a.with_suffix('.tmp').write_text(json.dumps(rs))
                a.with_suffix('.tmp').replace(a)
                if i%4==0:print(panel,i,len(pending),flush=True)
        df=pd.DataFrame([r for a in files.values() for r in json.loads(a.read_text())])
        df.to_csv(out/(panel+'.csv.gz'),index=False,compression=dict(method='gzip',mtime=0))
        if panel=='sensitivity':
            a=pd.read_csv(PKG/'results_summary/bdsr_sensitivity_dev_val.csv').set_index(['parameter','value'])
            assert len(df)==4176
            m=df.groupby(['parameter','value']).agg(tail_mean_ns=('tail_ns','mean'),post_mean_ns=('post_ns','mean'),
                conf_s=('confirmation_s','mean'),attained_pct=('attained',lambda x:100*x.mean()))
            assert len(m)==len(a)==29
            print((m-a).abs().max().to_string(),flush=True)
            assert (m-a).abs().max().max()<1e-8
        else:
            a=pd.read_csv(PKG/'results_summary/external_2026_core_summary.csv')
            a=a[a.method=='dkcf'].set_index(['network','scenario'])
            assert len(df)==9000
            m=df.groupby(['network','scenario','gain']).agg(tail_mean_ns=('tail_ns','mean'),post_mean_ns=('post_ns','mean'),
                restricted_confirmation_s=('confirmation_s','mean'),attained_count=('attained','sum'))
            m.to_csv(out/'gain_summary.csv')
            err=(m.xs(.2,level='gain')-a[m.columns]).abs().max()
            print(err)
            assert err.max()<1e-8
if __name__=='__main__':main()
