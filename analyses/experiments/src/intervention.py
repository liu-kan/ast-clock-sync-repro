"""Exploratory Galileo T0 diagnostics. Full-product and counterfactual arms from the earlier seven-question review.
Only existing local products and the published experiment code are read.
Outputs go to a separate directory. No change to the study or its results.
"""
import os
for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[var] = '1'
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import sys
import csv
import json
from hashlib import sha256
from collections import Counter
import numpy as np
from service import DIR, PKG as PUB, PROC, RAW, NAV
PR=PUB/"prior_sensitivity"
import run_prior_sensitivity as rp
from residual_contrast import slopes

def init():
    rp.init_worker(PROC, RAW, NAV, 'stable')

def simulate(day, variant, sats, x, geom, original_sats, src, rep, center='CODE'):
    g=rp.R._G
    cfg=g['cfg']
    pairs, vis, dist = geom
    k=len(sats)
    ids=np.array([original_sats.index(s) for s in sats])
    idx=np.arange(len(original_sats))
    lookup=np.full((len(idx),len(idx)),-1,dtype=int)
    lookup[tuple(src['ij'])]=np.arange(src['ij'].shape[1])
    p=lookup[ids[pairs[0]],ids[pairs[1]]]
    assert (p>=0).all()
    # Preserve the observation noise in satellite-pair order even if nodes drop.
    # The nominal generator draws z for all pairs, including previously hidden ones.
    delta=x[:,:,0]-src['x'][:,ids,0]
    z=src['z'][:,p].copy()
    if variant.startswith(('deslope_', 'frozen_')) or center=='GFZ':
        z+=delta[:,pairs[0]]-delta[:,pairs[1]]
    else:
        assert np.max(np.ptp(delta,axis=1)) < 1e-9
    sigma=src['sigma'][:,p]
    t=src['time_s']
    # T0 has no delay, acquisition, loss or capacity limit in the nominal scenario.
    if variant=='original':
        assert np.array_equal(vis,src['available'])
    # Check that remapping the original noise has not introduced a second signal.
    clean=src['x'][:,ids[pairs[0]],0]-src['x'][:,ids[pairs[1]],0]
    change=z-(x[:,pairs[0],0]-x[:,pairs[1],0])
    assert np.max(np.abs(change-(src['z'][:,p]-clean)))<1e-9
    phy=dict(ij=pairs,available=vis,z=z,sigma=sigma,geom=np.zeros_like(sigma),
             hw=np.zeros_like(sigma),time_s=t)
    scale=g['scale']
    norm=dict(phy,z=z/scale,sigma=sigma/scale)
    est,extra=rp.R._run_method('ea_adts',norm,phy,cfg,scale,g['freeze'])
    v=rp.compute_aerospace_metrics(est,x,t,cfg,extra_result=extra,compute_stability=False)
    d=slopes(x)
    return dict(date=day,variant=variant,center=center,rep=rep,n=k,
                E14_offset=d[sats.index('E14')] if 'E14' in sats else '',
                E11_offset=d[sats.index('E11')] if 'E11' in sats else '',
                max_offset=np.max(np.abs(d)),max_sat=sats[np.argmax(np.abs(d))],
                attained=int(v['offline_attained']),tail_ns=v['tail_mean_rmse_ns'])

def run(day):
    g=rp.R._G
    cfg=g['cfg']
    assert g['proto']['modes']['T0_geometry']['capacity'] is None
    assert g['proto']['modes']['T0_geometry']['delay_epochs']==[0]
    sc=g['scenarios']['normal']
    product,_=rp.product_variant(day,'galileo','raw',PROC,None,None)
    full=list(product['satellites'])
    assert all(s in full for s in ['E14','E18','E11'])
    seed=int(day.replace('-',''))*10+rp.SYSTEMS['galileo']
    assert len(full)==len(set(full)) and ref_time(product['time_s'])
    data=[]
    def geometry(pos):
        return rp.topology(pos,cfg['public_protocol']['neighbors'],6371.)
    def observe(pr):
        return [rp.construct_observations(cfg,seed,sc,r,pr) for r in range(3)]
    obs=observe(product)
    ref=product['x']
    geo=geometry(product['positions_km'])
    def compare(label,names,x,group,source=obs,parents=full,center='CODE'):
        for rep,src in enumerate(source):
            data.append(simulate(day,label,names,x,group,parents,src,rep,center))
    compare('original',full,ref,geo)
    # Carry over the S20 prior selection rule. This is an ablation, not an
    # operational health screen. All non-target satellites keep the raw clocks.
    path=PROC/rp.FOLDER[day]/(day.replace('-','')+'_galileo.npz')
    with np.load(path,allow_pickle=False) as f:
        sod=f['gps_seconds_of_day']
        assert np.array_equal(sod,43200+product['time_s'])
        clocks=f['clock_product_ns']
        pr,meta=rp.bp.prior(rp.bp.nav_records(NAV,day),[],day,full,sod,'frozen')
        assert all(meta[s].get('source') for s in ('E14','E11'))
        pr[:,~np.isfinite(pr).all(axis=0)]=0.
        for arm in ('all','E14','E11'):
            p=pr.copy()
            if arm!='all':
                p[:,np.array(full)!=arm]=0.
            y=rp.bp.residual_x(clocks,p)
            compare('frozen_'+arm,full,y,geo)
    # A pure clock diagnostic, using the entire window (never an online prior).
    # Relative slopes use the S20 estimator. Subtract the fitted ramp only.
    for sat in ('E14','E11'):
        j=full.index(sat)
        y=ref.copy()
        y[:,j,0]-=np.arange(len(y))*slopes(ref)[j]
        y=rp.bp.residual_x(y[:,:,0],np.zeros_like(y[:,:,0]))
        compare('deslope_'+sat,full,y,geo)
    for removed in (['E14'],['E18'],['E11'],['E14','E18']):
        keep=[j for j,n in enumerate(full) if n not in removed]
        y=ref[:,keep,:].copy()
        y-=y.mean(axis=1,keepdims=True)
        compare('drop_'+'_'.join(removed),[full[i] for i in keep],y,
                geometry(product['positions_km'][:,keep,:]))
    path=PROC/'external_2026_matched'/(day.replace('-','')+'_galileo.npz')
    if path.is_file():
        with np.load(path,allow_pickle=False) as m:
            assert np.array_equal(m['time_s'],product['time_s'])
            names=list(m['satellites'])
            assert 'E14' in names and 'E11' in names and ref_time(m['time_s'])
            common=dict(satellites=m['satellites'],positions_km=m['positions_km'],x=m['CODE_x'],time_s=m['time_s'])
            assert np.array_equal(common['positions_km'],m['CODE_native_positions_km'])
            match=observe(common)
            geom=geometry(common['positions_km'])
            for center in ('CODE','GFZ'):
                compare('matched',names,m[center+'_x'],geom,match,names,center)
    return data

def ref_time(t):
    return np.array_equal(t,np.arange(480)*30)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--out',type=Path,default=Path(__file__).parent/'recheck')
    args=parser.parse_args()
    out=args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    records=[]
    with (PR/'broadcast_navigation_files.csv').open() as f:
        nav={row['navigation_day']:row for row in csv.DictReader(f)}
    for day in rp.ALL_DATES:
        assert sha256((NAV/nav[day]['file']).read_bytes()).hexdigest()==nav[day]['sha256']
    with ProcessPoolExecutor(args.workers,initializer=init) as pool:
        for i,rows in enumerate(pool.map(run,rp.ALL_DATES),1):
            records+=rows
            if i%4==0: print(i,'dates',flush=True)
    with (PR/'results/nominal_broadcast.csv').open() as f:
        base={(r['date'],int(r['repetition']),r['variant']):r for r in csv.DictReader(f)
               if r['variant'] in ('raw','frozen') and r['method']=='ea_adts' and r['network']=='T0_geometry'}
    errors={'original':[], 'frozen_all':[]}
    groups={}
    for r in records:
        if r['variant'] in errors:
            control=base[r['date'],r['rep'],'raw' if r['variant']=='original' else 'frozen']
            assert int(control['offline_attained'])==r['attained']
            errors[r['variant']].append(abs(float(control['tail_mean_rmse_ns'])-r['tail_ns']))
        g=groups.setdefault(r['variant']+'_'+r['center'],[])
        g.append(r)
    assert len(base)==192 and all(len(e)==96 and max(e)<1e-9 for e in errors.values())
    assert len(records)==10*96+2*18
    assert len(set((r['date'],r['variant'],r['rep'],r['center']) for r in records))==len(records)
    with (out/'diagnostic.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(records)
    result={'python':sys.version.split()[0],'numpy':np.__version__,'rows':len(records),
            'checks_per_reference':96,'max_abs_err_vs_public_ns':{k:max(v) for k,v in errors.items()},'groups':{}}
    for label,rows in groups.items():
        misses=Counter(r['date'] for r in rows if not r['attained'])
        result['groups'][label]=dict(total=len(rows),misses=sum(misses.values()),
            dates_with_misses=dict(misses),mean_tail_ns=float(np.mean([r['tail_ns'] for r in rows])),
            largest_abs_offset_ns_per_epoch=max(r['max_offset'] for r in rows))
        print(label,len(rows),sum(misses.values()),sorted(misses))
    (out/'diagnostic.json').write_text(json.dumps(result,indent=2)+'\n')
    print('replayed max error',result['max_abs_err_vs_public_ns'])

if __name__=='__main__':
    main()
