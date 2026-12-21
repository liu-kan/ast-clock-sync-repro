"""Disentangle hold duration, acquisition and capture age with one contact per node."""
from run_panels import *
ARMS=('ea_adts','student_t_q0.001_a0.5')
def task(pair):
    day,rep=pair
    prod,x,ij,vis,dist=prepare(day)
    n=len(prod['satellites'])
    cfg=R._G['cfg']
    horizon=480
    rows=[]
    for sc in ['normal','storm_100']:
        raw,du=observe(day,sc,rep,'frozen')
        u=transmit(day,raw,du,'T1_cap1')
        v=transmit(day,raw,du,'T2_cap1')
        assert np.array_equal(u['capture'],u['available'])
        selected=v['selected']&raw['available']
        assert np.array_equal(v['capture'],selected&~v['acquisition_blocked'])
        delayed=du>=.8
        assert np.array_equal(v['available'],v['capture']&~delayed)
        # An offline control. Choose the same number of fresh links without using errors.
        count=int(v['available'].sum())
        cand=np.flatnonzero(u['capture'])
        thinning=np.zeros_like(delayed)
        order=np.argsort(du.ravel()[cand],kind='stable')
        thinning.flat[cand[order[:count]]]=True
        assert thinning.sum()==count
        arms={'hold1':u['capture'],'hold1_loss':u['capture']&~delayed,
              'hold3':selected,'hold3_loss':selected&~delayed,'hold3_setup':v['capture'],
              'hold3_setup_loss':v['available'],'hold1_matched':thinning}
        for arm,a in arms.items():
            q=np.arange(horizon)[:,None]
            last=np.maximum.accumulate(np.where(a,q,-10000),axis=0)
            gap=(q[1:]-last[:-1])[a[1:]]
            valid=gap<=cfg['algorithm']['history_max_gap_steps']
            m=gap[valid]
            assert len(m)>0 and m.min()>=1
            labels=dict(date=day,repetition=rep,network=arm,scenario=sc,variant='frozen',
                        fresh=int(a.sum()),usable_pairs=int(valid.sum()),mean_gap=m.mean(),
                        inverse_square_gap=np.mean(1./m**2),unit_gap_fraction=np.mean(m==1),
                        sample_ratio=len(m)/a.sum(),usable_degree=2*len(m)/(horizon*n))
            rows.extend(run_methods(raw,a,ARMS,labels))
    return rows
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    rows=[]
    tasks=list(itertools.product(DATES,range(3)))
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for j,x in enumerate(pool.imap(task,tasks),1):
            rows.extend(x)
            if j%8==0:print(j,len(tasks),flush=True)
    y=pd.DataFrame(rows)
    assert len(y)==2688
    h=pd.read_csv(a.out/'service.csv.gz',float_precision='round_trip')
    h=h[(h.variant=='frozen')&h.method.isin(ARMS)&h.scenario.isin(['normal','storm_100'])]
    for arm,net in [('hold1','T1_cap1'),('hold3_setup_loss','T2_cap1')]:
        both=y[y.network==arm].merge(h[h.network==net],on=['date','scenario','method','repetition'],validate='one_to_one')
        assert len(both)==384
        for col in ['offline_attained','tail_mean_rmse_ns','restricted_confirmation_s','post_fault_mean_rmse_ns']:
            assert (both[col+'_x']==both[col+'_y']).all()
    y.to_csv(a.out/'slot.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    g=y.groupby(['scenario','method','network']).agg(attained=('offline_attained','sum'),tail=('tail_mean_rmse_ns','mean'),
        confirmation_s=('restricted_confirmation_s','mean'),contacts=('fresh','mean'),fresh=('fresh_degree','mean'),
        updates=('usable_degree','mean'),gap=('mean_gap','mean'),unit_fraction=('unit_gap_fraction','mean'),inverse_square=('inverse_square_gap','mean'))
    g.to_csv(a.out/'slot_summary.csv')
    print(g.to_string())
if __name__=='__main__':main()
