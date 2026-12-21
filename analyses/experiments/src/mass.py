"""Control the per-epoch total weight in a counterfactual closed-loop replay.
Only the baseline total and epoch number cross arms. No truth is fed back.
This is an offline diagnostic, using original predictions only in the control.
"""
from run_panels import *
from service import PKG
import inspect
def constrained():
    key='        update = np.zeros((n, 2))'
    code=inspect.getsource(R.orig_run).replace('ws = np.zeros((K, m), np.float32)', 'ws = np.zeros((K, m), np.float64)')
    assert code.count(key)==1
    code=code.replace(key,'''        total = float(w.sum())
        if total>sum_cap_audit[k]:
            w=w*(sum_cap_audit[k]/total)
'''+key)
    ns=dict(R.orig_run.__globals__)
    exec(compile(code,'<replay with joint weight cap>','exec'),ns)
    return ns['run']

def job(task):
    day,mode=task
    c=deepcopy(R._G['cfg']);scale=R._G['scale']
    prod,_=rp.product_variant(day,'galileo',mode,PROC,RAW,NAV)
    sim=constrained()
    data=[]
    for rep in range(3):
        raw=rp.construct_observations(c,seed_day(day),R._G['scenarios']['normal'],rep,prod)
        meas=raw['z']/scale
        null=np.zeros_like(meas)
        obs=dict(ij=raw['ij'],time_s=raw['time_s'],available=raw['available'],z=meas,sigma=raw['sigma']/scale,geom=null,hw=null)
        sim.__globals__['sum_cap_audit']=np.full(480,np.inf)
        original=sim(obs,c,'ea_adts')
        budget=original['weights'].sum(axis=1)
        assert len(budget)==480
        sim.__globals__['sum_cap_audit']=budget
        modified=deepcopy(c)
        modified['algorithm']['history_rate']=0.0
        alt=sim(obs,modified,'ea_adts')
        mass=alt['weights'].sum(axis=1)
        assert np.all(mass<=budget+1e-12)
        row=dict(date=day,variant=mode,rep=rep,at_cap=int(np.isclose(mass,budget,atol=1e-12,rtol=0).sum()),
            positive=int((budget>0).sum()),share=mass.sum()/budget.sum(),early_share=mass[:60].sum()/budget[:60].sum(),
            eval_share=mass[240:].sum()/budget[240:].sum(),largest_excess=(mass-budget).max())
        for name,res in [('base',original),('limited',alt)]:
            v=rp.compute_aerospace_metrics(res['estimate']*scale,raw['x'],raw['time_s'],c,extra_result=res)
            row[name+'_hit']=int(v['offline_attained'])
            row[name+'_tail']=v['tail_mean_rmse_ns']
            row[name+'_confirmation']=v['restricted_confirmation_s']
            row[name+'_events']=v['detection_events']
        data.append(row)
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    rows=[]
    tasks=list(itertools.product(DATES,('raw','frozen')))
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for j,x in enumerate(pool.imap(job,tasks),1):
            rows.extend(x)
            if j%8==0:print(j,len(tasks),flush=True)
    y=pd.DataFrame(rows)
    h=pd.read_csv(a.out/'history_trajectory.csv')
    h=h[h.method=='ea_adts']
    tmp=y.merge(h,on=['date','variant','rep'],validate='one_to_one')
    assert len(tmp)==192 and (tmp.base_hit==tmp.attained).all() and (tmp.tail_ns-tmp.base_tail).abs().max()<1e-9
    y.to_csv(a.out/'mass_cap.csv',index=False)
    print(y.groupby(['variant','base_hit']).agg({'share':['count','mean','min','max'],'limited_hit':'sum','limited_tail':'mean','largest_excess':'max'}).to_string())
if __name__=='__main__':main()
