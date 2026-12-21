"""Statistics and figure input overlays on the randomized compound correction."""
from service import R,DIR,ROOT,PKG,pd,np
from pathlib import Path
import argparse,json,shutil
from reproduce_2026_statistics import verify_directory

def holm(p):
    order=np.argsort(p)
    out=np.empty_like(p)
    out[order]=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    return out

def stats(x,plan):
    n,m=x.shape
    obs=x.mean(axis=0)
    count=plan["bootstrap_resamples"]
    rng=np.random.default_rng(plan["bootstrap_seed"])
    means=x[rng.integers(0,n,(count,n))].mean(axis=1)
    lo,hi=np.quantile(means,[.025,.975],axis=0)
    # Repeat each column evaluation individually to match public summation order.
    p=np.maximum(np.asarray([(abs(b[:,0]-c)>=abs(c)).mean() for b,c in
                    zip(np.split(means,m,axis=1),obs)]),1/(count+1))
    threshold=abs(obs)-1.e-12
    ex=np.zeros(m,dtype=int)
    for start in range(0,1<<n,4096):
        steps=np.arange(start,min(1<<n,start+4096),dtype=np.uint32)
        signs=np.where((steps[:,None]>>np.arange(n))&1,1.,-1.)
        ex+=(abs(signs@x/n)>=threshold).sum(axis=0)
    flips=ex/(1<<n)
    return pd.DataFrame(dict(mean=obs,median=np.median(x,axis=0),low=lo,high=hi,raw_p=p,
                             bootstrap_holm=holm(p),flip=flips,flip_holm=holm(flips)))

def checked_inputs(out):
    runs=pd.read_csv(out/'compound_and_fixed.csv.gz',float_precision='round_trip')
    assert runs.groupby('suite').size().to_dict()=={'core_4h':2700,'rand_4h':7920,'long_24h':396}
    assert not runs.duplicated(['date','system','method','network','repetition','scenario','suite']).any()
    for suite,file in [('compound','复合故障全工况逐次.csv.gz'),('fixed','S18固定情景逐次.csv.gz')]:
        path=ROOT/'review/06_复核数据'/file
        if not path.exists():continue
        old=pd.read_csv(path,float_precision='round_trip')
        if suite=='compound':old=old.assign(scenario='rand_compound')
        else:old=old.assign(suite='core_4h')
        keys=['suite','date','system','network','scenario','method','repetition']
        cmp=old.merge(runs,on=keys,validate='one_to_one',suffixes=('_old','_new'))
        assert len(cmp)==len(old)
        print('Audit against earlier calculation',suite,len(old))
        for col in ('offline_attained','tail_mean_rmse_ns','restricted_confirmation_s',
            'post_fault_mean_rmse_ns','total_outage_post_s','tdev_tau3600s_ns'):
            if col+'_old' in cmp:
                a,b=cmp[col+'_old'],cmp[col+'_new']
                print(col,abs(a-b).max())
                assert np.allclose(a,b,atol=2e-11,rtol=1e-11,equal_nan=True)
    return runs

def main(out):
    runs=checked_inputs(out)
    cfg=json.loads((PKG/'configs/external_2026_freeze.json').read_text())
    plan=cfg['statistical_plan']
    target=out/'overlay'
    target.mkdir(exist_ok=True)
    keys=['network','scenario','method']
    short=out/'repair_by_regime.csv'
    sr=[]
    for suite,name in [('rand_4h','random_fault_summary'),('long_24h','24h_summary')]:
        file='external_2026_'+name+'.csv'
        old=pd.read_csv(PKG/'results_summary'/file,float_precision='round_trip')
        pick=runs[runs.suite==suite]
        new=R.aggregate_summary(pick,keys)
        orig=old[old.scenario=='rand_compound'].copy()
        assert set(map(tuple,new[keys].values))==set(map(tuple,orig[keys].values))
        allrows=pd.concat([old[old.scenario!='rand_compound'],new[old.columns]],ignore_index=True).sort_values(keys)
        allrows.to_csv(target/file,index=False)
        comp=orig.merge(new,on=keys,suffixes=('_archived','_repaired'),validate='one_to_one')
        sr.append(comp.assign(suite=suite))
    pd.concat(sr,ignore_index=True).to_csv(short,index=False)
    arms=runs[runs.suite!='long_24h']
    public=R.date_cluster_bootstrap(arms,plan['primary_contrasts'],plan['bootstrap_resamples'],plan['bootstrap_seed'])
    public.to_csv(target/'external_2026_hierarchical_bootstrap_holm.csv',index=False)
    R.build_rand_compound_by_date(arms[arms.suite=='rand_4h']).to_csv(target/'external_2026_rand_compound_by_date.csv',index=False)
    shutil.copyfile(PKG/'results_summary/external_2026_by_date.csv',target/'external_2026_by_date.csv')
    verify_directory(target)
    dates=[]
    for c in plan['primary_contrasts']:
        pick=arms[(arms.scenario==c['scenario'])&(arms.network==c['network'])]
        v=pick.pivot(index=['date','system','repetition'],columns='method',values=c['metric'])
        paired=v[c['method']]-v[c['comparator']]
        assert len(paired)==180 and paired.notna().all()
        dates.append(paired.groupby(level=0).mean())
    d=pd.concat(dates,axis=1); d.columns=['C'+str(i) for i in range(1,len(dates)+1)]
    d.to_csv(out/'contrast_differences_by_date.csv')
    m=d.groupby(d.index.str[:7]).mean()
    assert len(m)==10 and len(d)==20
    # Public single-column bootstrap values take precedence if an exact tie rounds differently.
    day=stats(d.to_numpy(),plan)
    assert np.allclose(day[['mean','low','high']],public[['mean_diff','ci95_low','ci95_high']],atol=1e-10,rtol=0)
    day['raw_p']=public['p_raw']
    day['bootstrap_holm']=public['p_holm']
    result=pd.concat([pd.DataFrame(plan['primary_contrasts']),day.add_prefix('date_'),
                      stats(m.to_numpy(),plan).add_prefix('month_')],axis=1)
    result.to_csv(out/'S18_recomputed.csv',index=False)
    print(result[['date_mean','date_median','date_bootstrap_holm','date_flip','month_bootstrap_holm','month_flip']])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    main(p.parse_args().out.resolve())
