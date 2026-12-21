"""Decompose the noisy phase correction along the realized Full OMCO prediction error.
This is a read-only diagnostic. An unmodified run supplies all observations and gates.
The reference is used only for scoring. No modified state is fed back.
"""
from run_panels import *
from src.network_model import weights
import inspect,json
GRAPHS=('T0_geometry','T1_cap4','T2_cap4')

@lru_cache(maxsize=1)
def traced():
    src=inspect.getsource(R.orig_run)
    target='        hat = predicted + update'
    assert src.count(target)==1
    body=src.replace(target,'        save(k, predicted, update, residual, w, admitted_now, quality, ramp, g)\n'+target)
    ns=dict(R.orig_run.__globals__)
    exec(compile(body,'<read-only phase projection>', 'exec'),ns)
    return ns['run']

def assess(raw,mask):
    G=R._G
    cfg,scale=G['cfg'],G['scale']
    alpha=cfg['algorithm']['alpha']
    i,j=raw['ij']
    T,n=raw['x'].shape[:2];m=len(i)
    assert T==480 and abs(alpha-.8)<1.e-14
    obs=dict(ij=raw['ij'],time_s=raw['time_s'],available=mask,
        z=np.where(mask,raw['z'],np.nan)/scale,sigma=np.where(mask,raw['sigma'],np.nan)/scale,
        geom=np.zeros_like(raw['sigma']),hw=np.zeros_like(raw['sigma']))
    wh=np.empty((T,m));w1=np.empty_like(wh)
    y=np.empty_like(wh);pred=np.empty((T,n));step=np.empty_like(pred)
    def save(k,predicted,update,residual,w,eligible,q,ramp,g):
        # Same pairwise residuals, current clipping and admission, changing just H in the weight calculation.
        def sums(x):return np.bincount(i,x,minlength=n)+np.bincount(j,x,minlength=n)
        d=sums(eligible)
        mu=np.divide(sums(q*eligible),d,out=np.zeros(n),where=d>0)
        den=mu[i]+mu[j]
        w1[k]=weights(np.divide(2*q,den,out=np.zeros(m),where=den>0)*ramp*eligible*g,raw['ij'],n)
        wh[k]=w
        y[k]=residual[:,0]*scale
        pred[k]=predicted[:,0]*scale
        step[k]=update[:,0]*scale
    sim=traced()
    sim.__globals__['save']=save
    res=sim(obs,cfg,'ea_adts')
    del sim.__globals__['save']
    assert np.array_equal(wh>0,w1>0) and np.array_equal(wh>0,res['admitted'])
    s=rp.compute_aerospace_metrics(res['estimate']*scale,raw['x'],raw['time_s'],cfg,extra_result=res,compute_stability=False)
    def apply(w):
        z=alpha*w*y
        index=np.arange(T,dtype=np.int64)[:,None]*n
        return (np.bincount((index+i).ravel(),z.ravel(),minlength=T*n)-
                np.bincount((index+j).ravel(),z.ravel(),minlength=T*n)).reshape(T,n)
    # Independently reconstruct the update in physical units.
    np.testing.assert_allclose(step,apply(wh),atol=1.e-10,rtol=1.e-12)
    st1=apply(w1)
    u=pred-raw['x'][:,:,0]
    u-=u.mean(axis=1,keepdims=True)
    contrast=u[:,i]-u[:,j]
    noise=y+contrast
    active=wh>0
    e=raw['z']-(raw['x'][:,i,0]-raw['x'][:,j,0])
    np.testing.assert_allclose(noise[active],e[active],atol=1.e-9,rtol=1.e-10)
    # u is the common forecast error in both arms. No resets are added to either ordinary update.
    dot=lambda a,b:(a*b).sum(axis=1)
    total,base=wh.sum(axis=1),w1.sum(axis=1)
    ratio=np.divide(total,base,out=np.ones(T),where=base>0)
    mass=alpha*(ratio-1)*dot(w1,contrast**2)
    spatial=alpha*dot(wh-ratio[:,None]*w1,contrast**2)
    disturbance=-alpha*dot(wh-w1,contrast*noise)
    def score(x,st):
        correction=-dot(u,st)
        decrease=2*correction-dot(st,st)
        np.testing.assert_allclose(correction,alpha*dot(x,contrast*(contrast-noise)),atol=1.e-9,rtol=1.e-10)
        np.testing.assert_allclose(decrease,dot(u,u)-dot(u+st,u+st),atol=1.e-8,rtol=1.e-9)
        return correction,decrease
    ah,dh=score(wh,step)
    a1,d1=score(w1,st1)
    np.testing.assert_allclose(ah-a1,mass+spatial+disturbance,atol=1.e-9,rtol=1.e-10)
    out=dict(attained=s['offline_attained'],tail=s['tail_mean_rmse_ns'],releases=s['release_events'],
             detections=s['detection_events'],identity_max=float(np.max(abs(ah-a1-mass-spatial-disturbance))))
    for label,b in (('initial',slice(1,60)),('second',slice(240,480))):
        denom=dot(u[b],u[b]).sum()
        assert denom>0
        out[label+'_prediction_rms']=np.sqrt(denom/u[b].size)
        for key,v in [('pH',ah),('p1',a1),('dH',dh),('d1',d1),('mass',mass),('redistribution',spatial),
                      ('noise',disturbance),('projection_gap',ah-a1),('squared_gap',dh-d1)]:
            out[label+'_'+key]=float(v[b].sum()/denom)
    return out

def sample(task):
    day,kind,out,skip=task
    file=out/'work'/f'feedback_{day}_{kind}.json'
    if skip and file.is_file():return
    records=[]
    if kind=='full':
        for source in ('raw','frozen'):
            prod=rp.product_variant(day,'galileo',source,PROC,RAW,NAV)[0]
            for rep in range(3):
                raw=rp.construct_observations(R._G['cfg'],seed_day(day),R._G['scenarios']['normal'],rep,prod)
                records.append(dict(date=day,roster='all',variant=source,repetition=rep,network=GRAPHS[0],
                    pattern='none',A=0,**assess(raw,raw['available'])))
    else:
        rep=int(kind)
        base,du=observe(day,'normal',rep,'frozen')
        masks={net:transmit(day,base,du,net)['available'] for net in GRAPHS}
        for amp,pat in [(0,'none')]+[(a*s,p) for a in LEVELS for s in (-1,1) for p in PATTERNS]:
            trial=ramp_data(base,DATES.index(day),amp,pat)[0] if amp else base
            for net in GRAPHS:
                records.append(dict(date=day,roster='screened',variant='frozen',repetition=rep,network=net,
                    pattern=pat,A=amp,**assess(trial,masks[net])))
    file.with_suffix('.part').write_text(json.dumps(records,default=lambda x:x.item()))
    file.with_suffix('.part').replace(file)

def verify(out,df):
    def read(name):return pd.read_csv(out/name,float_precision='round_trip')
    a=read('history_trajectory.csv')
    a=a[a.method=='ea_adts'].rename(columns={'tail_ns':'tail','rep':'repetition'})
    b=read('service.csv.gz')
    b=b[(b.method=='ea_adts')&(b.scenario=='normal')&(b.variant=='frozen')&b.network.isin(GRAPHS)]
    c=read('ramp.csv.gz')
    c=c[(c.method=='ea_adts')&c.network.isin(GRAPHS)]
    cols=['date','repetition','network','pattern','A','variant','roster','attained','tail']
    ref=pd.concat([a.assign(roster='all',network=GRAPHS[0],pattern='none',A=0)[cols]]+
        [z.assign(roster='screened',variant='frozen').rename(columns={'offline_attained':'attained','tail_mean_rmse_ns':'tail'})[cols]
         for z in [b.assign(pattern='none',A=0),c]],ignore_index=True)
    m=df.merge(ref,on=cols[:-2],validate='one_to_one',suffixes=('','_ref'))
    assert len(m)==len(df)==len(ref)==10848
    assert (m.attained==m.attained_ref).all() and (m['tail']-m['tail_ref']).abs().max()<1.e-9
    print('max tail deviation',abs(m['tail']-m['tail_ref']).max(),'max projection residual',df.identity_max.max(),flush=True)

def summarize(out):
    tasks=[out/'work'/f'feedback_{day}_{kind}.json' for day in DATES for kind in ('full','0','1','2')]
    df=pd.DataFrame([x for f in tasks for x in json.loads(f.read_text())])
    verify(out,df)
    df.to_csv(out/'feedback.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    summaries=[]
    df['level']=abs(df.A)
    by=['roster','network','variant','level']
    for keys,s in df.groupby(by):
        for tag,z in [('overall',s),('hit',s[s.attained==1]),('miss',s[s.attained==0])]:
            if z.empty:continue
            for name in ('initial','second'):
                data=z.filter(regex='^'+name+'_').rename(columns=lambda k:k[len(name)+1:])
                d=dict(zip(by,keys))
                d.update(group=tag,block=name,count=len(z),attained=int(z.attained.sum()),resets=int(z.releases.sum()),
                         weaker=int((data.projection_gap< -1.e-12).sum()),less_decrease=int((data.squared_gap< -1.e-12).sum()),
                         negative_spatial=int((data.redistribution< -1.e-12).sum()),positive_mass=int((data.mass>1.e-12).sum()))
                d.update({'median_'+k:v for k,v in data.median().to_dict().items()})
                d.update({'mean_'+k:v for k,v in data.mean().to_dict().items()})
                summaries.append(d)
    pd.DataFrame(summaries).to_csv(out/'feedback_summary.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    out=a.out.resolve()
    (out/'work').mkdir(exist_ok=True,parents=True)
    clock=time.monotonic()
    jobs=[(day,kind,out,a.resume) for kind in ('full','0','1','2') for day in DATES]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for i,_ in enumerate(pool.imap_unordered(sample,jobs),1):
            if i%4==0:print(i,'of',len(jobs),'elapsed',round(time.monotonic()-clock),'s',flush=True)
    summarize(out)
