"""Hook-disable regression, causal inputs and coherence support contracts."""
from pathlib import Path
from copy import deepcopy
import argparse
import json
import numpy as np
from coherence_history_observer import CoherentHistoryRelease,run
from src.error_aware_observer import run as original_observer

ROOT=Path(__file__).resolve().parent.parent


def main(args):
    pairs=np.array([[0,0,0],[1,2,3]])
    residual=np.array([[30.,0.],[30.,0.],[30.,0.]])
    def step(rule,rr=residual,mask=np.ones(3,bool)):
        return rule.step(pairs,rr,np.ones(3),mask,np.zeros(4,bool),2.)
    rule=CoherentHistoryRelease(4)
    assert not step(rule)[0].any()
    assert not step(rule)[0].any()
    edges,nodes,_,_=step(rule)
    assert edges.all() and nodes.tolist()==[True,False,False,False]
    assert not step(rule,-residual)[0].any()
    assert not step(rule,-residual)[0].any()
    assert step(rule,-residual)[0].all()
    assert not step(rule,mask=np.array([True,True,False]))[0].any()
    assert not step(rule,-residual)[0].any()
    bad=residual.copy();bad[:,0]=[100,0,0]
    assert not step(rule,bad)[0].any()

    protocol=json.loads((ROOT/'configs/dynamic_development_protocol.json').read_text(encoding='utf-8'))
    cfg=protocol['base_configuration']
    cases=(('galileo','normal',2),('bds3','storm_100',3))
    folder=args.fixtures_dir or ROOT/'results/dynamic_development'
    names=[f'20250710_{system}_{scenario}_0000.npz' for system,scenario,_ in cases]
    archived=args.fixtures_dir is not None or any((folder/name).exists() for name in names)
    if not archived and args.dev_dir is None:
        # A clean public checkout contains no original NPZ observations.
        from test_observer_contract import fixture
        _,obs=fixture()
        verify_observer(obs,cfg)
        print('Deterministic synthetic fixture only. Use --dev-dir or --fixtures-dir for development data.')
    else:
        for (system,scenario,code),name in zip(cases,names):
            saved=None
            if archived:
                with np.load(folder/name,allow_pickle=False) as f:
                    saved={k:f[k] for k in f.files}
                obs=normalize(saved,saved['network0_available'],cfg)
            if args.dev_dir:
                # Recreate the zero-delay observations as in run_dynamic_development.execute.
                from product_observations import make_raw
                sc=next(x for x in protocol['scenarios'] if x['name']==scenario)
                with np.load(args.dev_dir/f'20250710_{system}.npz',allow_pickle=False) as f:
                    product={k:f[k] for k in ('x','time_s','positions_km','satellites')}
                raw=make_raw(cfg,20250710*10+code,sc,0,product)
                rebuilt=normalize(raw,raw['available'],cfg)
                if archived:
                    for k,v in rebuilt.items():
                        np.testing.assert_array_equal(v,obs[k],err_msg=k)
                obs=rebuilt
            verify_observer(obs,cfg,saved)
            print(name,'archived comparison' if archived else 'local development replay')
    print('COHERENCE_HISTORY_CONTRACT_PASS exact local regression, support, sign, missing round, future/prefix and weight bounds')


def normalize(data,mask,cfg):
    scale=cfg['public_protocol']['reference_ns']
    return dict(ij=data['ij'],time_s=data['time_s'],available=mask,
                z=np.where(mask,data['z']/scale,np.nan),
                sigma=np.where(mask,data['sigma']/scale,np.nan),
                geom=np.zeros(mask.shape),hw=np.zeros(mask.shape))


def compare_archive(key,value,expected):
    if key!='spectral':
        np.testing.assert_array_equal(value,expected,err_msg=key)
        return
    # Only eigenvalues and their ratio depend on the eigensolver build.
    # Preserve the tolerances of run_dynamic_development.py --verify.
    assert value.shape==expected.shape and value.ndim==2 and value.shape[1]==6
    np.testing.assert_array_equal(value[:,[0,4,5]],expected[:,[0,4,5]],err_msg=key)
    np.testing.assert_allclose(value[:,1:4],expected[:,1:4],rtol=1.e-10,atol=1.e-11,
                               equal_nan=True,err_msg=key)
    print('Maximum absolute changes in lambda2, lambda_max, ratio:',
          np.nanmax(np.abs(value[:,1:4]-expected[:,1:4]),axis=0))


def verify_observer(obs,cfg,saved=None):
    # Compare the two independent implementations locally, including the spectrum.
    baseline=original_observer(deepcopy(obs),deepcopy(cfg),'ea_adts')
    disabled=run(deepcopy(obs),deepcopy(cfg),release_enabled=False)
    assert set(baseline)=={k for k in disabled if not k.startswith('history_release_')}
    for key,value in baseline.items():
        np.testing.assert_array_equal(disabled[key],value,err_msg=key)
        if saved is not None:
            compare_archive(key,value,saved['network0_method0_'+key])
    cut=min(200,len(obs['time_s'])//2)
    assert 0<cut<len(obs['time_s'])
    actual=run(obs,cfg)
    altered=deepcopy(obs)
    altered['available'][cut:]=False
    altered['z'][cut:]=np.nan
    changed=run(altered,cfg)
    prefix={key:(value if key=='ij' else value[:cut]) for key,value in obs.items()}
    short=run(prefix,cfg)
    for key in ('estimate','weights','events','history_release_nodes','history_release_edges'):
        np.testing.assert_array_equal(actual[key][:cut],changed[key][:cut],err_msg=key)
        np.testing.assert_array_equal(actual[key][:cut],short[key],err_msg=key)
    pairs=obs['ij'];n=actual['estimate'].shape[1]
    for w in actual['weights']:
        degree=np.bincount(pairs[0],weights=w,minlength=n)+np.bincount(pairs[1],weights=w,minlength=n)
        assert np.all(w>=0) and degree.max()<1+1e-6
    assert actual['history_final'].min()>=cfg['algorithm']['history_floor']
    assert actual['history_final'].max()<=1.


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--fixtures-dir',type=Path,help='Directory with both archived dynamic_development NPZ records')
    cli.add_argument('--dev-dir',type=Path,help='Prepared code_development directory containing the July 10 products')
    main(cli.parse_args())
