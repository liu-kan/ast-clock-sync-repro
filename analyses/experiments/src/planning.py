"""Compare post-selection blocking and visibility-aware neighbour selection."""
import argparse,time
from unittest.mock import patch
from multiprocessing import get_context
from run_panels import (DATES,rp,R,DIR,init,prepare,observe,support,run_methods,link_fields,MODES,
                        LINK,np,pd,Path,os)
import product_observations as po
def visible_set(xyz,ij,dist,maxang=None,margin=0):
    i,j=ij
    dx=xyz[:,j,:]-xyz[:,i,:]
    u=np.clip(-np.einsum('kmi,kmi->km',xyz[:,i],dx)/dist**2,0.,1.)
    h=np.linalg.norm(xyz[:,i]+u[:,:,None]*dx,axis=2)
    good=h>6371.+margin
    if maxang:
        nadir=-xyz/np.linalg.norm(xyz,axis=2)[:,:,None]
        c=np.minimum(np.einsum('kmi,kmi->km',dx,nadir[:,i,:]),
                     -np.einsum('kmi,kmi->km',dx,nadir[:,j,:]))/dist
        good &= c>=np.cos(np.deg2rad(maxang))
    return good
def five(ij,n,dist,keep):
    i,j=ij
    k=dist.shape[0]
    d=np.full((k,n,n),np.inf)
    d[:,i,j]=d[:,j,i]=np.where(keep,dist,np.inf)
    directed=np.zeros_like(d,dtype=bool)
    np.put_along_axis(directed,np.argsort(d,axis=2)[:,:,:5],True,axis=2)
    return keep&(directed[:,i,j]|directed[:,j,i])
def graphs(day):
    prod,x,ij,vis,dist=prepare(day)
    xyz=prod['positions_km']
    def select(mask):return five(ij,len(prod['satellites']),dist,mask)
    assert np.array_equal(select(visible_set(xyz,ij,dist)),vis)
    a=visible_set(xyz,ij,dist,60)
    return {'cone60':vis&a,'plan60':select(a),'limb':select(visible_set(xyz,ij,dist,margin=1000)),
            'plan60limb':select(visible_set(xyz,ij,dist,60,1000))}
def series(task):
    day,rep,tmp,resume=task
    shard=tmp/f'planning_{day}_{rep}_all.csv'
    if resume and shard.exists():return len(pd.read_csv(shard))
    prod,x,ij,vis,dist=prepare(day)
    gg=graphs(day)
    zoff=link_fields(day,rep)['joint'][1]
    n=len(prod['satellites'])
    rows=[]
    for sc in ('normal','storm_100'):
        base,du=observe(day,sc,rep,'frozen')
        for label,avail in gg.items():
            with patch.object(po,'topology',return_value=(ij,avail,dist)):
                raw=rp.construct_observations(R._G['cfg'],int(day.replace('-',''))*10+rp.SYSTEMS['galileo'],
                                            R._G['scenarios'][sc],rep,dict(prod,x=x['frozen']))
            for col in ('x','z','sigma','contamination','beta'):
                assert np.array_equal(raw[col],base[col])
            assert np.array_equal(raw['original_available'],avail)
            assert np.array_equal(raw['available']&vis,base['available']&avail)
            for net in MODES:
                mask=rp.simulate_delivery(ij,n,raw['time_s'],avail,dist,raw['available'],raw['z'],
                        raw['sigma'],R._G['proto']['modes'][net],du)['available']
                for z in ([0.,zoff] if label=='plan60limb' else [0.]):
                    labs=dict(date=day,repetition=rep,network=net,scenario=sc,
                        variant='plan_joint' if np.ndim(z) else label,
                        opportunities=int(avail.sum()),changed_vs_base=int((avail!=vis).sum()),
                        changed_vs_plan60=int((avail!=gg['plan60']).sum()),
                        added_rms=np.sqrt(np.mean(np.square(np.broadcast_to(z,mask.shape)[mask]))))
                    rows.extend(run_methods(dict(raw,z=raw['z']+z),mask,LINK,labs))
    assert len(rows)==80
    pd.DataFrame(rows).to_csv(shard.with_suffix('.part'),index=False)
    shard.with_suffix('.part').replace(shard)
    return len(rows)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    out=args.out.resolve(); tmp=out/'work'
    tmp.mkdir(exist_ok=True,parents=True)
    init()
    tasks=[(d,r,tmp,args.resume) for d in DATES for r in range(3)]
    t0=time.time()
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(args.workers,initializer=init) as pool:
        for idx,n in enumerate(pool.imap_unordered(series,tasks)):
            print(idx+1,len(tasks),n,round(time.time()-t0,1),flush=True)
    df=pd.concat([pd.read_csv(tmp/f'planning_{d}_{r}_all.csv',float_precision='round_trip')
                  for d,r,*_ in tasks],ignore_index=True)
    assert len(df)==7680
    df.to_csv(out/'planning.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':main()
