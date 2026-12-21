"""Post hoc panels on historical GSC service rosters. No writes in the public tree."""
import argparse, itertools, os, time
from pathlib import Path
from copy import deepcopy
from functools import lru_cache
from multiprocessing import get_context
from service import DATES, rp, R, PROC, RAW, NAV, DIR, load, np, pd
NETS=tuple(rp.NETWORKS)
SCS=('normal','clock_jump','storm_100','frequency_010','bias_5sigma')
ALL=tuple(rp.FREEZE['methods'])+('H1',)
RAMP=('ea_adts','H1','bdsr','rdif')
LINK=('ea_adts','bdsr','bdsr_async_plus','rdif')
MODES=('T0_geometry','T2_cap4')
LEVELS=(4,8,12,16,20,24)
PATTERNS=('one','same','opposite')
LINK_STRESS=('cone75','cone65','endpoint05','endpoint20','cycle05','cycle20','lag05','lag15','joint')
def init():
    rp.init_worker(PROC,RAW,NAV,'stable')
def seed_day(day):
    return int(day.replace('-',''))*10+rp.SYSTEMS['galileo']

@lru_cache(maxsize=2)
def prepare(day):
    prod,x,meta=load(day)
    cfg=R._G['cfg']
    ij,vis,dist=rp.topology(prod['positions_km'],cfg['public_protocol']['neighbors'],6371.)
    return prod,x,ij,vis,dist

def observe(day,scenario,rep,variant):
    prod,x,ij,vis,dist=prepare(day)
    cfg=R._G['cfg']
    seed=seed_day(day)
    raw=rp.construct_observations(cfg,seed,R._G['scenarios'][scenario],rep,dict(prod,x=x[variant]))
    assert np.array_equal(ij,raw['ij']) and np.array_equal(vis,raw['original_available'])
    du=np.random.default_rng(np.random.SeedSequence([cfg['experiment_seed'],seed,rep,260])).random(vis.shape)
    return raw,du

def transmit(day,raw,du,net,mask=None):
    prod,x,ij,vis,dist=prepare(day)
    if mask is not None: vis=vis&mask
    return rp.simulate_delivery(ij,len(prod['satellites']),raw['time_s'],vis,dist,
        raw['available']&vis,raw['z'],raw['sigma'],R._G['proto']['modes'][net],du)

def support(ij,n,mask):
    k,m=mask.shape
    keys=np.arange(k,dtype='int64')[:,None]*n
    def counts(a):
        vals=sum(np.bincount((keys+row[None,:])[a],minlength=k*n).reshape(k,n) for row in ij)
        return vals
    d=counts(mask)
    short=np.zeros_like(mask)
    short[1:]=mask[:-1]
    short[2:]|=mask[:-2]
    ds=counts(short&mask)
    return dict(fresh_degree=d.mean(),fresh_ge3=(d>=3).mean(),short_ge3=(ds>=3).mean(),fresh_zero=(d==0).mean())

def run_methods(raw,mask,methods,labels,focal=None):
    G=R._G
    cfg,scale=G['cfg'],G['scale']
    obs=dict(ij=raw['ij'],time_s=raw['time_s'],available=mask,
        z=np.where(mask,raw['z'],np.nan),sigma=np.where(mask,raw['sigma'],np.nan),
        geom=np.zeros_like(raw['sigma']),hw=np.zeros_like(raw['sigma']))
    norm=dict(obs,z=obs['z']/scale,sigma=obs['sigma']/scale)
    supp=support(raw['ij'],raw['x'].shape[1],mask)
    i,j=raw['ij']
    for method in methods:
        if method=='H1':
            cc=deepcopy(cfg)
            cc['algorithm']['history_rate']=0.
            extra=R.orig_run(norm,cc,'ea_adts')
            assert np.all(extra['history_final']==1.)
            est=extra['estimate']*scale
        else:
            est,extra=R._run_method(method,norm,obs,cfg,scale,G['freeze'])
        assert np.isfinite(est).all(), (labels,method)
        v=rp.compute_aerospace_metrics(est,raw['x'],raw['time_s'],cfg,extra_result=extra,compute_stability=False)
        s={k:v[k] for k in ('offline_attained','restricted_confirmation_s','tail_mean_rmse_ns',
            'post_fault_mean_rmse_ns','drift_tail_mean_rmse_ns_s','worst_node_tail_max_ns',
            're_loss_after_attain','total_outage_post_s','detection_events','release_events')}
        if focal is not None and method in ('ea_adts','H1'):
            cut=(i==focal)|(j==focal)
            w=extra['weights'][1:60,cut]
            e=est[59,:,1]-30*raw['x'][59,:,1]
            s.update(early_weight=w.sum(axis=1).mean(),early_updates=(w>0).sum(axis=1).mean(),
                offset_error_59=abs(e[focal]-e.mean()),final_history=extra['history_final'][cut&mask.any(axis=0)].mean()
                if (cut&mask.any(axis=0)).any() else np.nan)
        yield dict(**labels,method=method,**supp,**s)

def cases(day,rep):
    for sc in SCS:
        a,du=observe(day,sc,rep,'raw')
        b,du2=observe(day,sc,rep,'frozen')
        for k in ('ij','available','sigma','beta','contamination'):
            assert np.array_equal(a[k],b[k]),k
        assert np.array_equal(du,du2)
        i,j=a['ij']
        diff=a['x'][:,:,0]-b['x'][:,:,0]
        assert np.max(np.abs((a['z']-b['z'])-(diff[:,i]-diff[:,j])))<1e-8
        for net in NETS:
            d=transmit(day,a,du,net)
            for mode,raw in [('raw',a),('frozen',b)]:
                labs=dict(date=day,repetition=rep,network=net,scenario=sc,variant=mode)
                focal=DATES.index(day)%raw['x'].shape[1] if sc=='normal' else None
                yield from run_methods(raw,d['available'],ALL,labs,focal)

def ramp_data(raw,idx,A,pattern):
    n=raw['x'].shape[1]
    b=idx%n
    c=(b+n//2)%n
    step=np.zeros(n)
    step[b]=A
    step[c]=A*{'one':0.,'same':.5,'opposite':-.5}[pattern]
    step-=step.mean()
    phase=np.arange(len(raw['time_s']))[:,None]*step[None,:]
    x=raw['x'].copy()
    x[:,:,0]+=phase
    x[1:,:,1]+=step[None,:]/30.
    i,j=raw['ij']
    z=raw['z']+(phase[:,i]-phase[:,j])
    assert np.allclose(np.diff(x[:,:,0],axis=0)/30,x[1:,:,1],atol=1.e-11,rtol=0)
    return dict(raw,x=x,z=z),b,c

def ramps(day,rep,pattern):
    a,du=observe(day,'normal',rep,'frozen')
    masks={net:transmit(day,a,du,net)['available'] for net in NETS}
    for amp,sign in itertools.product(LEVELS,(-1,1)):
        raw,b,c=ramp_data(a,DATES.index(day),sign*amp,pattern)
        for net,mask in masks.items():
            labs=dict(date=day,repetition=rep,network=net,pattern=pattern,A=amp*sign,
                first=raw['satellites'][b],second=raw['satellites'][c] if pattern!='one' else '')
            yield from run_methods(raw,mask,RAMP,labs,b)


def run_one(task):
    panel,day,rep,part,tmp,overwrite=task
    shard=tmp/f'{panel}_{day}_{rep}_{part}.csv'
    if not overwrite and shard.exists():
        return len(pd.read_csv(shard))
    if panel=='service':
        rows=list(cases(day,rep))
        assert len(rows)==len(SCS)*len(NETS)*2*len(ALL)
    elif panel=='ramp':
        rows=list(ramps(day,rep,part))
        assert len(rows)==len(NETS)*2*len(LEVELS)*len(RAMP)
    else:
        rows=list(links(day,rep))
        assert len(rows)==len(MODES)*len(LINK_STRESS)*2*len(LINK)
    pd.DataFrame(rows).to_csv(shard.with_suffix('.part'),index=False)
    shard.with_suffix('.part').replace(shard)
    return len(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--panels',nargs='+',default=['service','ramp','link'],choices=['service','ramp','link'])
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--cache',type=Path)
    p.add_argument('--resume',action='store_true',help='Reuse only completed shards of an identical design')
    p.add_argument('--dates',nargs='+',default=DATES)
    a=p.parse_args()
    out=a.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    tmp=a.cache.resolve() if a.cache else out/'work'
    tmp.mkdir(exist_ok=True,parents=True)
    init()
    assert not R.frozen_source_mismatches(R._G['freeze'])
    t0=time.time()
    for panel in a.panels:
        tasks=[(panel,d,r,part,tmp,not a.resume) for d in a.dates for r in range(3)
                for part in (PATTERNS if panel=='ramp' else ('all',))]
        rows=0
        with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
            for idx,nrows in enumerate(pool.imap_unordered(run_one,tasks)):
                rows+=nrows
                print(panel,idx+1,len(tasks),rows,round(time.time()-t0,2),flush=True)
        files=[tmp/f'{panel}_{d}_{rep}_{part}.csv' for panel0,d,rep,part,_,_ in tasks]
        df=pd.concat([pd.read_csv(f,float_precision='round_trip') for f in files],ignore_index=True)
        assert len(df)==rows
        df.to_csv(out/f'{panel}.csv.gz',index=False,compression={'method':'gzip','mtime':0})


def unit_rms(x):
    return x/np.sqrt(np.mean(x*x))

def link_fields(day,rep):
    prod,x,ij,vis,dist=prepare(day)
    n=len(prod['satellites'])
    i,j=ij
    xyz=prod['positions_km']
    delta=(xyz[:,j,:]-xyz[:,i,:])/dist[:,:,None]
    nadir=-xyz/np.linalg.norm(xyz,axis=2)[:,:,None]
    both=np.minimum(np.einsum('kmi,kmi->km',delta,nadir[:,i,:]),
                   -np.einsum('kmi,kmi->km',delta,nadir[:,j,:]))
    rng=np.random.default_rng(np.random.SeedSequence([20261218,seed_day(day),rep,743]))
    a=rng.normal(size=n)
    grad=unit_rms(a[i]-a[j])
    g=rng.normal(size=len(i))
    def div(u):
        return np.bincount(i,u,minlength=n)-np.bincount(j,u,minlength=n)
    h=div(g)/n
    cycle=unit_rms(g-(h[i]-h[j]))
    assert np.max(abs(div(cycle)))<1.e-10 and abs(grad@cycle)<1.e-10
    y=x['raw'][:,:,1]
    red=-(y[:,i]-y[:,j])/2.
    return {'cone75':(both>=np.cos(np.deg2rad(75)),0.),
            'cone65':(both>=np.cos(np.deg2rad(65)),0.),
            'endpoint05':(None,.05*grad),'endpoint20':(None,.20*grad),
            'cycle05':(None,.05*cycle),'cycle20':(None,.20*cycle),
            'lag05':(None,.5*red),'lag15':(None,1.5*red),
            'joint':(both>=np.cos(np.deg2rad(65)),.20*grad+.20*cycle+1.5*red)}

def links(day,rep):
    fields=link_fields(day,rep)
    for sc in ('normal','storm_100'):
        a,du=observe(day,sc,rep,'frozen')
        for net in MODES:
            masks={'none':transmit(day,a,du,net)['available']}
            for label in LINK_STRESS:
                geo,zoff=fields[label]
                key='none' if geo is None else ('cone75' if label=='cone75' else 'cone65')
                if key not in masks:
                    masks[key]=transmit(day,a,du,net,geo)['available']
                mm=masks[key]
                labs=dict(date=day,repetition=rep,network=net,scenario=sc,variant=label,
                    added_rms=np.sqrt(np.mean(np.square(np.broadcast_to(zoff,mm.shape)[mm]))))
                yield from run_methods(dict(a,z=a['z']+zoff),mm,LINK,labs)

if __name__=='__main__': main()
