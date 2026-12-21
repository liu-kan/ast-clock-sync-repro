"""Summarize exploratory panels, preserve paired units and test matching identity."""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
DIR=Path(__file__).resolve().parents[1]
N0,N14,N11,N24,N21=NETS=['T0_geometry','T1_cap4','T1_cap1','T2_cap4','T2_cap1']
TRACKS=['ea_adts','H1','bdsr','bdsr_async_plus','rdif']
MIX='storm_100'
MET=['offline_attained','restricted_confirmation_s','tail_mean_rmse_ns','post_fault_mean_rmse_ns']
def summary(df,groups):
    q=df.groupby(groups,dropna=False)
    agg=q.agg(runs=('date','size'),days=('date','nunique'),attained=('offline_attained','sum'),
            tail_ns=('tail_mean_rmse_ns','mean'),median_tail=('tail_mean_rmse_ns','median'),
            q95_tail=('tail_mean_rmse_ns',lambda x:x.quantile(.95)),post_ns=('post_fault_mean_rmse_ns','mean'),
            confirmation_s=('restricted_confirmation_s','mean'),mean_degree=('fresh_degree','mean'),
            three=('fresh_ge3','mean'),three_short=('short_ge3','mean'),zero=('fresh_zero','mean'),
            exceed=('re_loss_after_attain','sum'),mean_above_s=('total_outage_post_s','mean'),
            offset_ps_s=('drift_tail_mean_rmse_ns_s',lambda x:x.mean()*1000))
    if 'added_rms' in df:
        agg['mean_actual_rms']=q['added_rms'].mean()
    return agg
def paired(x,keys):
    sub=x[x.method.isin(['ea_adts','H1'])]
    p=sub.pivot(index=keys,columns='method',values=MET)
    d=p.xs('H1',axis=1,level=1)-p.xs('ea_adts',axis=1,level=1)
    assert d.notna().all().all() and len(d)*2==len(sub)
    m=d[d.index.get_level_values('network').isin([N11,N21])]
    assert m.abs().to_numpy().max()<1e-12, m.abs().max()
    return p,d,len(m)
def report_intervals(x,keys,out,labels):
    # Identical date draws for all comparisons. No independent resampling of arms or replicates.
    stats=[]
    rng=np.random.default_rng(20261218)
    draw=rng.integers(0,32,(10000,32))
    for key,sub in x.groupby(keys,sort=True):
        z=sub.groupby('date')[MET].mean()
        assert len(z)==32
        y=z.to_numpy()
        lo,hi=np.quantile(y[draw].mean(axis=1),[.025,.975],axis=0)
        diff=sub[MET[0]]
        row=dict(zip(keys,key if isinstance(key,tuple) else (key,)))
        row.update(n=len(sub),num_improved=int((diff>0).sum()),num_worse=int((diff<0).sum()),
                   days_positive=int((y[:,0]>0).sum()),days_negative=int((y[:,0]<0).sum()),
                   days_with_any_improvement=sub.loc[diff>0,'date'].nunique(),days_with_any_loss=sub.loc[diff<0,'date'].nunique())
        for k,avg,l,h in zip(['attainment','confirmation_s','tail_ns','post_ns'],y.mean(axis=0),lo,hi):
            row.update({k:avg,k+'_lo':l,k+'_hi':h})
        stats.append(row)
    pd.DataFrame(stats).to_csv(out/(labels+'.csv'),index=False)
def direction(out):
    a=pd.read_csv(out/'history_trajectory.csv')
    b=pd.read_csv(out/'rayleigh_probe.csv')
    keys=['date','rep','variant']
    v=b.merge(a[a.method=='ea_adts'],on=keys,validate='many_to_one')
    assert len(v)==960
    v['mass_ratio']=v.weight/v.weight_cf
    v['direction_ratio']=v.rho_ratio/v.mass_ratio
    assert np.allclose(v.rho/v.rho_cf,v.rho_ratio,rtol=1e-10)
    v['mass_higher']=v.mass_ratio>1
    v['E14_higher']=v.E14_w>v.E14_w1
    v['weaker']=v.rho_ratio<1
    v['E14_largest']=v.largest=='E14'
    z=v.groupby(['variant','attained','block']).agg(
        runs=('rep','size'),days=('date','nunique'),med_q=('rho','median'),med_q1=('rho_cf','median'),
        med_q_ratio=('rho_ratio','median'),med_total_ratio=('mass_ratio','median'),
        med_q_per_weight_ratio=('direction_ratio','median'),more_total=('mass_higher','sum'),
        more_E14=('E14_higher','sum'),less_directional=('weaker','sum'),most_often_E14=('E14_largest','sum'))
    z.to_csv(out/'direction_summary.csv')
    y=v[v.block=='evaluation'].copy()
    y.to_csv(out/'direction_evaluation.csv',index=False)
    assert len(y)==192
    if (out/'mass_cap.csv').exists():
        u=pd.read_csv(out/'mass_cap.csv')
        assert len(u)==192
        j=y.merge(u,on=keys,validate='one_to_one')
        assert (j.attained==j.base_hit).all()
        j.groupby(['variant','base_hit']).agg(runs=('date','size'),days=('date','nunique'),
            limited_attainment=('limited_hit','sum'),tail_ns=('limited_tail','mean'),
            min_mass_share=('share','min'),mean_mass_share=('share','mean'),max_mass_share=('share','max'),
            largest_excess=('largest_excess','max')).to_csv(out/'mass_summary.csv')
def service(out,diag):
    a=pd.read_csv(out/'service.csv.gz',float_precision='round_trip')
    assert len(a)==57600
    g=['network','scenario','variant']
    keys=g+['date','repetition']
    assert not a.duplicated(keys+['method']).any()
    assert a.groupby(['network','scenario','date','repetition'])[['fresh_degree','fresh_ge3','short_ge3','fresh_zero']].nunique().max().max()==1
    summary(a,g+['method']).to_csv(out/'service_summary.csv')
    p,d,n=paired(a,keys)
    diag['service_matches']=n
    assert n==1920
    extra=[]
    for panel,count in [('link',13824),('planning',7680)]:
        f=pd.read_csv(out/(panel+'.csv.gz'),float_precision='round_trip')
        assert len(f)==count and not f.duplicated(keys+['method']).any()
        extra.append(f)
    f=pd.concat(extra)
    assert f[f.variant=='limb'].changed_vs_base.max()==0
    assert f[f.variant=='plan60limb'].changed_vs_plan60.max()==0
    g=['network','scenario','method']
    u=['date','repetition']+g
    base=a[(a.variant=='frozen')&a.network.isin([N0,N24])&a.scenario.isin(['normal',MIX])&a.method.isin(f.method.unique())].copy()
    base['added_rms']=0.
    base['variant']='baseline'
    f=pd.concat([f,base],ignore_index=True)
    assert len(f)==23040 and not f.duplicated(keys+['method']).any()
    for v,b in [('limb','baseline'),('plan60limb','plan60')]:
        cmp=lambda x:f[f.variant==x].set_index(u)[MET].sort_index()
        diff=(cmp(v)-cmp(b)).abs()
        assert not diff.isna().to_numpy().any() and diff.max().max()==0
    summary(f,g+['variant']).to_csv(out/'link_summary.csv')

def ramp(out,diag):
    x=pd.read_csv(out/'ramp.csv.gz',float_precision='round_trip')
    assert len(x)==69120 and x.date.nunique()==32
    x['amplitude']=x.A.abs()
    x['sign']=np.sign(x.A)
    g=['network','pattern','amplitude','method']
    summary(x,g).to_csv(out/'ramp_summary.csv')
    summary(x,g+['sign']).to_csv(out/'ramp_signed.csv')
    summary(x,['network','amplitude','method']).to_csv(out/'ramp_pooled.csv')
    z=x.groupby(['network','amplitude','method','date']).offline_attained.mean().reset_index()
    z['perfect']=z.offline_attained==1
    z['none']=z.offline_attained==0
    z.groupby(['network','amplitude','method']).agg(perfect=('perfect','sum'),none=('none','sum')).to_csv(out/'ramp_days.csv')
    p,d,n=paired(x,['date','repetition','network','pattern','amplitude','sign'])
    diag['ramp_matches']=n
    assert n==6912
    diag['targets']=sorted(x['first'].unique().tolist())
    report_intervals(d.reset_index(),['network','amplitude'],out,'ramp_H1_minus_full')
    a=pd.read_csv(out/'graph_excitation.csv')
    b=x[(x.network==N0)&(x.method=='ea_adts')].groupby(['date','pattern','A']).offline_attained.agg(['sum','size']).reset_index()
    assert len(b)==1152 and (b['size']==3).all()
    b=b.merge(a[a.variant=='ramp'],on=['date','pattern','A'],validate='one_to_one')
    assert len(b)==1152
    b['miss']=b['sum']<3
    b['signal']=b.excitation_ns>=7.21
    b.to_csv(out/'ramp_graph.csv',index=False)
    diag['excitation']={f'{signal}_{miss}':int(v) for (signal,miss),v in b.groupby(['signal','miss']).size().items()}
    diag['miss_by_repeats']={str(int(3-k)):int(v) for k,v in b.groupby('sum').size().items()}
    h=pd.read_csv(out/'history_trajectory.csv')
    z=h[(h.variant=='raw')&(h.method=='ea_adts')].groupby('date').attained.sum().reset_index()
    m=a[a.variant=='all_raw'].merge(z,on='date',validate='one_to_one')
    m['miss']=m.attained<3
    m['signal']=m.excitation_ns>=7.21
    m.to_csv(out/'observed_graph.csv',index=False)
    diag['original_excitation_correct']={str(y):int((g.miss==g.signal).sum()) for y,g in m.groupby(m.date.str[:4])}

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--out',type=Path,default=DIR/'results')
    a.add_argument('--skip-ramp',action='store_true')
    opt=a.parse_args()
    diag={}
    direction(opt.out)
    service(opt.out,diag)
    if not opt.skip_ramp:ramp(opt.out,diag)
    (opt.out/'paired_checks.json').write_text(json.dumps(diag,indent=2,ensure_ascii=False)+'\n')
    print(diag,flush=True)
if __name__=='__main__':main()
