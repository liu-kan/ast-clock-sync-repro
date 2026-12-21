"""Independent CSV checks for the principal claims. Python standard library only.
No raw orbit or clock file is required. --public adds an independent 900-record join.
"""
from pathlib import Path
import csv,itertools,gzip,statistics,json,argparse,math,hashlib,sys
from collections import Counter

E=Path(__file__).resolve().parents[1]
T0='T0_geometry'
FULL='ea_adts'
MIX='storm_100'
def read(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)
def key(r,cols):return tuple(r[c] for c in cols.split())
def index(rows,cols):
    d={}
    for row in rows:
        k=key(row,cols)
        if k in d:raise ValueError(('Duplicate',k))
        d[k]=row
    return d
def csvs(root,label):
    p=root/(label+'.csv')
    return read(p if p.exists() else root/(label+'.csv.gz'))
def sumcol(x,k):return sum(int(a[k]) for a in x)
def check_prior(root,pub):
    cols='date system scenario network repetition method'
    raw=index((z for label in ['nominal_broadcast','fault_scenarios'] for z in csvs(pub/'prior_sensitivity/results',label)
               if z['variant']=='raw'),cols)
    core=index((z for z in csvs(root,'compound_and_fixed') if z['suite']=='core_4h' and z['system']=='galileo'),cols)
    assert len(core)==900 and core.keys()<=raw.keys() and len(set(v['method'] for v in core.values()))==8
    event=Counter((z['scenario'] for z in core.values()))
    deltas={c:max(abs(float(z[c])-float(raw[k][c])) for k,z in core.items()) for c in [
        'offline_attained','tail_mean_rmse_ns','post_fault_mean_rmse_ns','restricted_confirmation_s']}
    assert max(deltas.values())<=1.e-9
    return dict(rows=len(core),conditions=event,max_abs_difference=deltas)
def counts(root):
    n=dict(diagnostic=996,service=57600,link=13824,planning=7680,ramp=69120,slot=2688,increments=4608,
           spacing_prior=5760,transport=7200,oosm_limits=2160,oosm_packets=360,release_paths=4500,
           cached_releases=2237,compound_and_fixed=11016,gain=9000,sensitivity=4176,quality_probe=1440,
           switch_tracks=2448,history_trajectory=384,mass_cap=192,feedback=10848,finite_window=2208)
    for name,count in n.items():
        m=sum(1 for _ in csvs(root,name))
        assert m==count,(name,m,count)
    return n
def check(root,pub):
    rows=lambda f:csvs(root,f)
    report={'row_counts':counts(root)}
    x=list(rows('service_dates'))
    v=[e for e in rows('service_records') if e['retained']=='1']
    assert len(x)==32 and sumcol(x,'product')==932 and len(v)==sumcol(x,'retained')==851
    assert set(s for a in x for s in a['excluded'].split())=={'E14','E18','E28','E32'}
    excluded=Counter(s for a in x for s in a['excluded'].split())
    assert excluded=={'E14':32,'E18':32,'E28':6,'E32':11}
    assert all(float(z['health'])==0 for z in v) and sum(int(float(z['tx_known'])) for z in v)==28
    assert min(float(z['age_min']) for z in v)==10 and max(float(z['age_min']) for z in v)==410
    report['roster']=dict(days=len(x),satellite_days=len(v),excluded=excluded,missing_tx=823)
    m=index(rows('event_steps'),'end_GPST')
    steps=[float(m[('2026-02-10 '+h,)]['E14']) for h in ('09:12:30','09:13:00','09:13:30')]
    assert [round(v,3) for v in steps]==[14.364,0.766,-13.068]
    m=index(rows('diagnostic'),'date variant rep center')
    misses=Counter(z['variant']+'_'+z['center'] for z in m.values() if z['attained']=='0')
    assert [misses[x+'_CODE'] for x in ['original','frozen_all','frozen_E14','frozen_E11','drop_E14','drop_E11','drop_E18']]==[33,3,3,30,0,21,21]
    assert {z['date'] for z in m.values() if z['variant'] in ('frozen_all','frozen_E14') and z['attained']=='0'}=={'2026-02-10'}
    assert misses['matched_CODE']==misses['matched_GFZ']==3
    assert '2026-02-10' not in {z['date'] for z in m.values() if z['variant']=='matched'}
    report['event']=dict(steps_ns=steps,misses=misses)
    q=[z for z in rows('direction_evaluation') if z['variant']=='raw' and z['attained']=='0']
    assert len(q)==33
    assert all(float(z['weight'])>float(z['weight_cf']) and float(z['rho'])<float(z['rho_cf'])
               and float(z['E14_w'])>float(z['E14_w1']) for z in q)
    med={f:statistics.median(float(z[f]) for z in q) for f in ['rho','rho_cf','rho_ratio','mass_ratio']}
    assert round(med['rho_ratio'],3)==.295 and round(med['mass_ratio'],3)==1.090
    assert sumcol((z for z in rows('mass_cap') if z['variant']=='raw'),'limited_hit')==96
    assert sumcol((z for z in rows('mass_cap') if z['variant']=='frozen'),'limited_hit')==95
    proj=[z for z in rows('feedback') if z['roster']=='all' and z['variant']=='raw']
    assert len(proj)==96
    for arm,expected in [('0',33),('1',34)]:
        assert sum(float(z['second_squared_gap'])< -1.e-12 for z in proj if z['attained']==arm)==expected
    assert all(float(z['second_projection_gap'])<0 and float(z['second_mass'])>0 and float(z['second_redistribution'])<0 for z in proj if z['attained']=='0')
    for z in rows('feedback'):
        for t in ('initial_','second_'):
            assert abs(float(z[t+'projection_gap'])-sum(float(z[t+f]) for f in ['mass','redistribution','noise']))<1.e-9
    report['directional_medians_in_raw_misses']=med
    for f,cases,identity in [('service','date repetition scenario variant network',1920),('ramp','date repetition pattern A network',6912)]:
        x=[z for z in rows(f) if z['method'] in (FULL,'H1') and z['network'] in ('T1_cap1','T2_cap1')]
        a,b=[index([z for z in x if z['method']==method],cases) for method in (FULL,'H1')]
        assert len(a)==identity and a.keys()==b.keys()
        assert all(float(a[k][f])==float(b[k][f]) for k in a for f in ['offline_attained','tail_mean_rmse_ns','post_fault_mean_rmse_ns','restricted_confirmation_s'])
        report[f+'_matching_pairs']=len(a)
    z=index(rows('service_summary'),'network scenario variant method')
    assert [int(z[T0,'normal',v,FULL]['attained']) for v in ['raw','frozen']]==[96,96]
    mixed={m:int(z[T0,MIX,'frozen',m]['attained']) for m in (FULL,'H1','bdsr','bdsr_async_plus','rdif')}
    assert list(mixed.values())==[79,94,96,96,96]
    report['screened_mixed_T0']=mixed
    z=index(rows('ramp_pooled'),'network amplitude method')
    r={n:[int(z[n,str(a),FULL]['attained']) for a in range(4,25,4)] for n in [T0,'T1_cap4','T2_cap4','T1_cap1','T2_cap1']}
    assert [r[T0][i] for i in (1,2,5)]==[576,552,48] and [v[-1] for v in r.values()]==[48,532,334,576,0]
    assert all(int(z[T0,str(a),'H1']['attained'])==576 for a in range(4,25,4))
    assert len({x['first'] for x in rows('ramp')})==24
    report['ramp_attained_4_to_24']=r
    diagnostics=[]
    for mag in (8,24):
        per_day=Counter()
        target=Counter()
        for v in rows('ramp'):
            if v['network']==T0 and v['method']==FULL and abs(int(v['A']))==mag:
                per_day[v['date']]+=1-int(v['offline_attained'])
                target[int(v['A'])]+=int(v['offline_attained'])
        assert len(per_day)==32
        select=[v for v in rows('feedback') if v['network']==T0 and v['roster']=='screened' and abs(int(v['A']))==mag]
        assert len(select)==576
        assert all(float(v['initial_projection_gap'])< -1.e-12 and float(v['initial_squared_gap'])< -1.e-12 for v in select)
        assert sumcol(select,'attained')==576-sum(per_day.values())
        change=100*(1-sum(float(v['initial_pH']) for v in select)/sum(float(v['initial_p1']) for v in select))
        diagnostics.append(dict(amplitude=mag,initial_loss_pct=change,hit_by_sign=target,
             days_with_misses=sum(x>0 for x in per_day.values()),all_missed_days=sum(x==18 for x in per_day.values())))
    assert diagnostics[0]['days_with_misses']==0 and diagnostics[1]['days_with_misses']==32
    assert diagnostics[1]['all_missed_days']==26 and list(diagnostics[1]['hit_by_sign'].values())==[24,24]
    report['effect_by_magnitude']=diagnostics
    z=index(rows('slot_summary'),'scenario method network')
    a,b=[z['normal',FULL,k] for k in ('hold1_matched','hold3_setup_loss')]
    assert a['contacts']==b['contacts'] and [a['attained'],b['attained']]==['96','0']
    z=index(rows('increment_summary'),'scenario network variant')
    assert [int(z[s,'hold3_setup_loss','long_only']['attained']) for s in ('normal','clock_jump',MIX)]==[96,95,0]
    assert int(z['normal','hold3_setup_loss','long_only']['reloss'])==14
    z=index(rows('transport_summary'),'network scenario variant')
    assert [int(z['T2_cap1','normal',s]['attained']) for s in ['original','long_only']]==[0,49]
    assert int(z['T2_cap1','normal','long_only']['reloss'])==27
    z=index(rows('link_summary'),'network scenario method variant')
    h={m:[int(z[T0,MIX,m,c]['attained']) for c in ('endpoint20','cycle20')] for m in ('bdsr_async_plus','rdif')}
    assert list(h.values())==[[11,96],[96,89]]
    assert [z[T0,'normal',FULL,k]['attained'] for k in ('cone60','plan60')]==['0','96']
    report['same_complete_graph_rms_0.2ns']=h
    traces=list(rows('finite_window'))
    totals=Counter()
    largest=0.
    for record in traces:
        totals[key(record,'roster variant A network method')]+=1
        lo,actual,hi,limit=map(float,key(record,'min_peak_lower min_peak_actual min_peak_upper condition_ns'))
        assert lo-1.e-8<=actual<=hi+1.e-8 and abs(limit-0.16678204759907603)<1.e-14
        largest=max(largest,*map(float,key(record,'phase_error increment_error reverse_error')))
        attained,hit,miss,other=map(int,key(record,'attained cert_hit cert_miss open_case'))
        assert hit+miss+other==1 and hit==int(hi<=limit-1.e-8) and miss==int(lo>limit+1.e-8)
        assert hit<=attained==int(actual<=limit)<=1-miss
        if record['variant']=='exact':
            assert float(record['phase_tail'])==float(record['difference_tail'])==0.
            if record['runs_with_release']=='0':
                assert float(record['reset_tail'])==0.
                assert abs(float(record['tail_ns'])-float(record['signal_tail']))<1.e-8
        assert all(int(record[t+'_miss'])<=miss for t in ['signal','phase','difference','reset'])
    assert largest<1.e-8 and len(totals)==23 and set(totals.values())=={96}
    report['finite_products']=dict(controls=sum(q['A']!='0' for q in traces),existing=sum(q['A']=='0' for q in traces),
        max_reconstruction_error=largest,classified=len(traces)-sumcol(traces,'open_case'))
    z=index(rows('switch_tracks_summary'),'transition scenario strategy')
    for g,c,v in [('T0_to_T2_cap1','clock_jump',[35,26]),('T1_boundary_q050',MIX,[19,36])]:
        assert [round(.36*float(z[g,c,s]['attained_pct'])) for s in ('dynamic_bdsr_async_plus','switch_rdif')]==v
    checks=list(rows('switch_track_checks'))
    assert len(checks)==61 and max(abs(float(q[k])) for q in checks for k in ('attained_pct','tail_mean_ns','post_mean_ns','conf_s','toggles_mean'))<=1.e-8
    z=list(rows('phase2_theory_verification'))
    assert len(z)==11 and sumcol(z,'prop2_checks')==5239 and sumcol(z,'prop2_violations')==0
    x=list(rows('reset_candidates'))
    assert len(x)==17 and sum(r['applied']=='True' for r in x)==6
    x=[r for r in rows('ten_nodes') if r['case']=='balanced' and r['k2']=='92']
    assert len(x)==2 and all(float(r['raw_error'])==.5 and float(r['corrected_error'])==float(r['bound'])==0 for r in x)
    z=next(rows('DKCF_product'))
    assert (float(z['first_100_ns']),float(z['first_1000_ns']))==(44.,62.)
    x=list(rows('release_paths'))
    assert (sumcol(x,'cache'),sumcol(x,'via_sync'),sum(int(r['via_sync'])>0 for r in x))==(2237,616,390)
    z=list(rows('S18_recomputed'))
    assert len(z)==9 and round(float(z[0]['month_flip']),4)==.1172
    a=[x for x in z if x['scenario']=='rand_compound'][0]
    assert [round(float(a[k]),4) for k in ['date_mean','date_low','date_high']]==[.0615,.0395,.0848]
    assert Counter(x['suite'] for x in rows('compound_and_fixed'))=={'core_4h':2700,'rand_4h':7920,'long_24h':396}
    if pub:report['overlap_with_prior']=check_prior(root,pub)
    return report

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--results',type=Path,default=E/'results')
    a.add_argument('--public',type=Path,help='Optional path to the public reference checkout')
    a.add_argument('--save',type=Path)
    args=a.parse_args()
    if not __debug__:raise RuntimeError('Assertions are required')
    report=check(args.results,args.public)
    content=json.dumps(report,indent=2,ensure_ascii=False)+'\n'
    if args.save:args.save.write_text(content,encoding='utf8')
    print(content)
if __name__=='__main__':main()
