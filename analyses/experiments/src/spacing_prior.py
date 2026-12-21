"""Vary only the retained fraction of the broadcast term on the same T2/1 inputs."""
from increments import *
import json

def group(job):
    day,rep=job
    out=[]
    for sc in ('normal','clock_jump','storm_100'):
        a,du=observe(day,sc,rep,'frozen')
        b,other=observe(day,sc,rep,'raw')
        assert np.array_equal(du,other)
        dv=transmit(day,a,du,'T2_cap1')
        mask=dv['available']
        assert np.array_equal(mask,transmit(day,b,du,'T2_cap1')['available'])
        i,j=a['ij']
        dx=b['x']-a['x']
        dz=dx[:,i,0]-dx[:,j,0]
        assert np.allclose((b['z']-a['z'])[mask],dz[mask],atol=1.e-10,rtol=0)
        assert np.array_equal(a['sigma'][mask],b['sigma'][mask])
        for m in (range(11) if sc=='normal' else [0,10]):
            lam=m/10
            raw=a if m==0 else b if m==10 else dict(a,x=a['x']+lam*dx,z=a['z']+lam*dz)
            assert not np.any(raw['x'][0])
            est,aux=replay(raw,mask)
            for v,trajectory in zip(VARIANTS,est):
                z=rp.compute_aerospace_metrics(trajectory,raw['x'],raw['time_s'],R._G['cfg'],compute_stability=False)
                out.append(dict(date=day,repetition=rep,scenario=sc,retained=lam,variant=v,
                    attained=z['offline_attained'],tail=z['tail_mean_rmse_ns'],post=z['post_fault_mean_rmse_ns'],
                    confirmation_s=z['restricted_confirmation_s'],reloss=z['re_loss_after_attain'],
                    above_s=z['total_outage_post_s'],**aux))
    return out
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    dest=a.out.resolve()
    temp=dest/'work'
    temp.mkdir(parents=True,exist_ok=True)
    tasks=list(itertools.product(DATES,range(3)))
    files={k:temp/f'spacing_{k[0]}_{k[1]}.json' for k in tasks}
    todo=[k for k in tasks if not a.resume or not files[k].exists()]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for j,(k,rows) in enumerate(zip(todo,pool.imap(group,todo)),1):
            f=files[k]
            f.with_suffix('.tmp').write_text(json.dumps(rows))
            f.with_suffix('.tmp').replace(f)
            if j%8==0:print(j,len(todo),flush=True)
    x=pd.DataFrame([r for k in tasks for r in json.loads(files[k].read_text())])
    assert len(x)==5760
    old=pd.read_csv(dest/'increments.csv.gz',float_precision='round_trip')
    idx=['date','repetition','scenario','variant']
    y=old[old.network=='hold3_setup_loss'].set_index(idx)
    h=x[x.retained==0].set_index(idx).loc[y.index]
    for f in ('attained','tail','post','reloss','confirmation_s'):
        assert np.array_equal(h[f],y[f])
    raw=pd.read_csv(dest/'service.csv.gz',float_precision='round_trip')
    raw=raw[(raw.network=='T2_cap1')&(raw.method=='ea_adts')&(raw.variant=='raw')]
    g=x[(x.retained==1)&(x.variant=='original')].set_index(idx[:3])
    ref=raw.set_index(idx[:3]).loc[g.index]
    assert len(g)==288 and np.array_equal(ref.offline_attained,g.attained)
    assert np.max(np.abs(ref.tail_mean_rmse_ns-g['tail']))<1.e-10
    x.to_csv(dest/'spacing_prior.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    summary=x.groupby(['scenario','retained','variant']).agg(n=('date','size'),attained=('attained','sum'),
            tail=('tail','mean'),confirmation_s=('confirmation_s','mean'),reloss=('reloss','sum'),
            mean_above_s=('above_s','mean'),post=('post','mean'))
    summary.to_csv(dest/'spacing_prior_summary.csv')
    print(summary.xs('long_only',level=2).to_string())
if __name__=='__main__':main()
