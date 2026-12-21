"""Recover the 24 unfiltered, nominal T0 error paths in Table S26b.

The metric is centred phase RMSE across 28 nodes at each sample. Only aggregate
post-anchor errors are saved. This is a second reading of existing cases.
"""
import argparse
import copy
import gzip
import hashlib
from itertools import product
import numpy as np
import pandas as pd

from compare import DATE, input_args, load, paths
from replay import panel, prepare


def rebuild(data):
    panel.init()
    rp=panel.rp
    geom,states=data['unfiltered']
    global_settings=panel.R._G
    cfg=global_settings['cfg']
    seed=panel.seed_day(DATE)
    limit=cfg['metrics']['threshold_ns']*cfg['public_protocol']['reference_ns']
    dt=cfg['dt_s']
    anchor=int(round(cfg['fault']['epoch_s']/dt))
    hold=cfg['metrics']['hold_steps']
    tail=cfg['metrics']['tail_steps']
    if (dt,anchor,hold,tail)!=(30,240,15,100):
        raise ValueError('Unexpected scoring convention')
    ij,visible,distance=rp.topology(geom['positions_km'],cfg['public_protocol']['neighbors'],6371.)
    net='T0_geometry'
    repeats=[]
    for rep in range(3):
        uniform=np.random.default_rng(np.random.SeedSequence(
            [cfg['experiment_seed'],seed,rep,260])).random(visible.shape)
        for (centre,prior),state in states.items():
            raw=rp.construct_observations(cfg,seed,global_settings['scenarios']['normal'],rep,
                                          dict(geom,x=state.copy()))
            mask=rp.simulate_delivery(ij,28,raw['time_s'],visible,distance,raw['available'],
                    raw['z'],raw['sigma'],global_settings['proto']['modes'][net],uniform)['available']
            # This path calls the historical observer directly for both settings.
            obs=dict(ij=raw['ij'],time_s=raw['time_s'],available=mask,
                     z=np.where(mask,raw['z'],np.nan)/global_settings['scale'],
                     sigma=np.where(mask,raw['sigma'],np.nan)/global_settings['scale'],
                     geom=np.zeros_like(raw['sigma']),hw=np.zeros_like(raw['sigma']))
            for method in ('ea_adts','H1'):
                settings=copy.deepcopy(cfg)
                if method=='H1':
                    settings['algorithm']['history_rate']=0.
                out=panel.R.orig_run(obs,settings,'ea_adts')
                err=out['estimate'][:,:,0]*global_settings['scale']-raw['x'][:,:,0]
                err-=err.mean(axis=1)[:,None]
                post=np.linalg.norm(err[anchor:],axis=1)/np.sqrt(28)
                if len(post)!=240 or not np.isfinite(post).all():
                    raise ValueError('Invalid error path')
                context=dict(product=centre,variant=prior,repetition=rep,method=method,
                             mask_sha256=hashlib.sha256(np.packbits(mask).tobytes()).hexdigest())
                repeats.extend(dict(**context,s_after_anchor=int(t),phase_rmse_ns=v,threshold_ns=limit)
                               for t,v in zip(raw['time_s'][anchor:]-raw['time_s'][anchor],post))
    return pd.DataFrame(repeats).sort_values(
        ['product','variant','method','repetition','s_after_anchor'],ignore_index=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    input_args(p)
    a=p.parse_args()
    inputs=load(paths(a))
    if set(inputs)!={'CODE','GFZ','ESA','GRG'}:
        p.error('Provide all four products to reproduce the filtering checks.')
    data,_=prepare(inputs)
    result=rebuild(data)
    a.out.mkdir(parents=True,exist_ok=True)
    dest=a.out/'paths.csv.gz'
    raw=result.to_csv(index=False,lineterminator='\n',float_format='%.15g').encode()
    with dest.open('xb') as f:
        f.write(gzip.compress(raw,mtime=0))
    print(len(result),'post-anchor samples across 24 existing cases')


if __name__=='__main__':
    main()
