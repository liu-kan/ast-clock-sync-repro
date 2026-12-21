"""Diagnostic and causal increment interventions on graphs of matchings only."""
from run_panels import *
from service import PKG
VARIANTS=('original','oracle_short','prefer_long','long_only')
def replay(raw,mask):
    # Exact reduced form on matchings: no 3-vote trigger, no probation and
    # no residual quality/history multiplier after endpoint normalization.
    n=raw['x'].shape[1]
    K,m=mask.shape
    ii,jj=raw['ij']
    cfg=R._G['cfg']
    ac=cfg['algorithm']
    assert ac['min_vote_neighbors']>=3 and ac['history_max_gap_steps']==20
    scale=R._G['scale']
    Z=raw['z']/scale
    sig=raw['sigma']/scale
    true=raw['x'][:,:,0]/scale
    k0=np.arange(K)[:,None]
    latest=np.maximum.accumulate(np.where(mask,k0,-10000),axis=0)
    pred=np.zeros((4,n,2))
    conf=np.full((4,n),400.)
    trajectory=np.empty((4,K,n,2))
    lengths=np.zeros(5)
    for k in range(K):
        pred[:,:,0]+=pred[:,:,1]
        upd=np.zeros_like(pred)
        if k>0:
            es=np.where(mask[k]&(k-latest[k-1]<=20))[0]
            if len(es):
                i=ii[es];j=jj[es]
                assert len(np.unique(np.r_[i,j]))==2*len(es)
                prev=latest[k-1,es]
                g=k-prev
                recent=latest[k-3,es] if k>=3 else np.full_like(es,-10000)
                eligible=(k-recent<=20)
                assert np.all(k-recent>=3)
                old=np.where(eligible,recent,prev)
                z=Z[k,es]
                # y is the measured change per epoch, not the phase rate in ns/s.
                basic=(z-Z[prev,es])/g
                longer=(z-Z[old,es])/(k-old)
                true_change=(true[k,i]-true[k,j]-true[prev,i]+true[prev,j])/g
                lengths+=np.array([len(g),np.sum(g<3),np.sum((g<3)&eligible),np.sum(~eligible),np.sum((basic-true_change)**2)])
                dif=pred[:,i]-pred[:,j]
                residual=-dif
                residual[:,:,0]+=z
                residual[0,:,1]+=basic
                residual[1,:,1]+=np.where(g<3,true_change,basic)
                residual[2:, :,1]+=longer
                residual[3,~eligible,1]=0.
                variance=sig[k,es]**2*(1+2/g**2)/2
                background=np.maximum(conf[:,i]+conf[:,j],ac['scale_floor_ns']**2)
                t=np.linalg.norm(residual,axis=2)/np.sqrt(variance+background)
                gate=np.minimum(1.,ac['huber_kappa']/np.maximum(t,1e-12))
                value=ac['alpha']*(gate/(1.+gate))[:,:,None]*residual
                upd[:,i]=value
                upd[:,j]=-value
        pred+=upd
        conf=np.maximum(ac['scale_floor_ns']**2/2,0.9*conf+0.1*np.sum(upd**2,axis=2))
        trajectory[:,k]=pred
    assert np.isfinite(trajectory).all()
    return trajectory*scale,dict(usable=int(lengths[0]),short=int(lengths[1]),replaced=int(lengths[2]),
            no_long=int(lengths[3]),input_increment_rmse=np.sqrt(lengths[4]/lengths[0])*scale)

def job(params):
    day,rep=params
    rows=[]
    cfg=R._G['cfg']
    scale=R._G['scale']
    for sc in ('normal','clock_jump','storm_100'):
        raw,du=observe(day,sc,rep,'frozen')
        u=transmit(day,raw,du,'T1_cap1')
        v=transmit(day,raw,du,'T2_cap1')
        selected=v['selected']&raw['available']
        cnt=int(v['available'].sum())
        cand=np.flatnonzero(u['capture'])
        thin=np.zeros_like(u['capture'])
        order=np.argsort(du.ravel()[cand],kind='stable')
        thin.flat[cand[order[:cnt]]]=True
        assert int(thin.sum())==cnt
        for arm,mask in [('hold1',u['available']),('hold1_matched',thin),('hold3',selected),('hold3_setup_loss',v['available'])]:
            est,aux=replay(raw,mask)
            if rep==0 or sc=='clock_jump':
                zero=np.zeros_like(raw['sigma'])
                norm=dict(ij=raw['ij'],time_s=raw['time_s'],available=mask,z=raw['z']/scale,
                         sigma=raw['sigma']/scale,geom=zero,hw=zero)
                control=R.orig_run(norm,cfg,'ea_adts')
                assert np.array_equal(est[0],control['estimate']*scale),np.max(np.abs(est[0]-control['estimate']*scale))
                assert not control['events'].any()
            for variant,state in zip(VARIANTS,est):
                z=rp.compute_aerospace_metrics(state,raw['x'],raw['time_s'],cfg,compute_stability=False)
                rows.append(dict(date=day,repetition=rep,network=arm,scenario=sc,variant=variant,**aux,
                    attained=z['offline_attained'],tail=z['tail_mean_rmse_ns'],post=z['post_fault_mean_rmse_ns'],
                    confirmation_s=z['restricted_confirmation_s'],reloss=z['re_loss_after_attain']))
    return rows
def main():
    import json
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    (a.out/'work').mkdir(exist_ok=True,parents=True)
    tasks=list(itertools.product(DATES,range(3)))
    files={p:a.out/'work'/f'increments_{p[0]}_{p[1]}.json' for p in tasks}
    targets=[p for p in tasks if not a.resume or not files[p].is_file()]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for j,(task,data) in enumerate(zip(targets,pool.imap(job,targets)),1):
            f=files[task]
            f.with_suffix('.tmp').write_text(json.dumps(data))
            f.with_suffix('.tmp').replace(f)
            if j%8==0:print(j,len(targets),flush=True)
    x=pd.DataFrame([r for p in tasks for r in json.loads(files[p].read_text())])
    assert len(x)==4608
    y=pd.read_csv(a.out/'slot.csv.gz',float_precision='round_trip')
    ref=y[y.method=='ea_adts']
    u=x[(x.variant=='original')&(x.scenario!='clock_jump')].merge(ref,on=['network','scenario','date','repetition'],validate='one_to_one')
    assert len(u)==768 and (u.attained==u.offline_attained).all()
    assert (u['tail']==u.tail_mean_rmse_ns).all() and (u.confirmation_s==u.restricted_confirmation_s).all()
    x.to_csv(a.out/'increments.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    z=x.groupby(['scenario','network','variant']).agg(attained=('attained','sum'),tail=('tail','mean'),
        confirmation_s=('confirmation_s','mean'),post=('post','mean'),reloss=('reloss','sum'),
        increment_rmse=('input_increment_rmse','mean'),uses=('usable','sum'),short=('short','sum'),replaced=('replaced','sum'),omitted=('no_long','sum'))
    z.to_csv(a.out/'increment_summary.csv')
    print(z.to_string())
if __name__=='__main__':main()
