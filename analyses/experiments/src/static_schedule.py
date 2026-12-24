"""Deterministic schedule-only policy from already evaluated fixed estimators.
A descriptive secondary comparison. It requires the schedule class in advance.
"""
from service import *
def main(out):
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for year,tabs in [('2025',['results/final_study/summary','results/extension_study/summary',
                               'results_summary/reserved_2025_extended_methods']),
                      ('2026',['results_summary/external_2026_core_summary'])]:
        x=pd.concat([pd.read_csv(PKG/(t+'.csv')) for t in tabs],ignore_index=True)
        if 'not_attained' in x:
            x['attained_count']=x.attained_count.fillna(x.records-x.not_attained)
        for (network,sc),sub in x.groupby(['network','scenario']):
            m='bdsr_async' if network in ['T0_geometry','T1_cap4'] else 'student_t_q0.001_a0.5'
            def get(method):
                a=sub[sub.method==method]
                assert len(a)==1,(method,year,network,sc,len(a))
                return a.iloc[0]
            active=get('bdsr_async_plus')
            ref=get(m)
            fields=('attained_count','tail_mean_ns','post_mean_ns','restricted_confirmation_s')
            assert active.records==ref.records
            row=dict(year=year,network=network,scenario=sc,lookup=m,records=ref.records)
            for f in fields:
                row['lookup_'+f]=ref[f]
                row['gated_'+f]=active[f]
                row['difference_'+f]=active[f]-ref[f]
            rows.append(row)
    df=pd.DataFrame(rows)
    df.to_csv(out/'static_schedule.csv',index=False)
    print(df.groupby(['year','network']).agg({k:lambda v:float(np.max(abs(v))) for k in df if k.startswith('difference_')}).to_string())
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    main(p.parse_args().out.resolve())
