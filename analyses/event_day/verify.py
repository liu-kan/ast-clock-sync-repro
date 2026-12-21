"""Validate the single-day comparison using only the Python standard library.

Checks the released product summaries, recomputes 6,000 cells and 4,200 paired
cells from 18,000 outputs, and matches the repeated controls by full key.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import product
import json
import math
from pathlib import Path
import re
import statistics as st

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parents[1]
DATE = '2026-02-10'
CENTRES = ('CODE', 'GFZ', 'ESA', 'GRG')
SIZES = {'unfiltered': 28, 'common': 27, 'service': 26}
ROSTERS = [(k,c) for k in SIZES for c in CENTRES
           if k!='unfiltered' or c in ('CODE','GRG')]
MODES = ('raw','frozen')
NETS = ('T0_geometry','T1_cap4','T1_cap1','T2_cap4','T2_cap1')
CASES = ('normal','clock_jump','frequency_010','bias_5sigma','storm_100')
METHODS = ('H1','bdsr','bdsr_async','bdsr_async_plus','dkcf','ea_adts','fixed',
           'kalman_q0.001_a0.5','rdif','recovery_huber','robust','student_t_q0.001_a0.5')
REPS = ('0','1','2')
METRICS = 'offline_attained restricted_confirmation_s tail_mean_rmse_ns post_fault_mean_rmse_ns'.split()
CELL = 'roster product variant network scenario method'


def require(ok, reason):
    if not ok:
        raise ValueError(str(reason))


def close(actual, expected, key, tol=1.e-9):
    require(math.isclose(float(actual),float(expected),abs_tol=tol,rel_tol=1.e-11),
            (key,actual,expected))


def rows(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt',newline='',encoding='utf-8-sig') as f:
        yield from csv.DictReader(f)


def key(row, fields):
    return tuple(row[k] for k in fields.split())


def unique(path, fields):
    answer = {}
    for row in rows(path):
        k = key(row, fields)
        require(k not in answer, (path.name, k, 'duplicate'))
        answer[k] = row
    return answer


def check_clocks(root):
    manifest = json.loads((HERE/'products.json').read_text())
    source = json.loads((root/'sources.json').read_text())
    audit = json.loads((root/'decimal_check.json').read_text())
    coverage = unique(root/'coverage.csv', 'product prn')
    focal = unique(root/'focal.csv','centre target window')
    common = unique(root/'common.csv','centre window')
    trial = unique(root/'common_trial.csv','product')
    adj = unique(root/'adjacent.csv','product end_GPST')
    event = unique(root/'event.csv','centre target end_GPST')
    require(set(source)==set(CENTRES) and len(coverage)==112 and len(focal)==24 and
            len(common)==12 and len(trial)==4 and len(adj)==60 and len(event)==18, 'rosters')
    sats = {s for c,s in coverage if c=='CODE'}
    peers = sorted(sats-{'E14'})
    require(len(sats)==28 and 'E11' in peers, 'satellites')
    gap = ('09:12:00','09:12:30','09:13:00')
    require(audit['GRG_E14_missing_epochs_GPST']==list(gap[:2]), 'E14 gap')
    require(audit['checks']==147 and audit['max_abs_difference_ns']<1.e-7,'Decimal audit')
    require(not audit['GFZ']['E14_in_GfzFinalOrbit'] and
            not audit['GFZ']['E14_in_GfzRapidClock'], 'GFZ auxiliary coverage')
    for c,expected in zip(CENTRES, (2880,0,0,2878)):
        info = source[c]
        require(info['sha256']==manifest[c]['sha256'] and info['size']==manifest[c]['bytes']
                and info['file']==manifest[c]['file'],(c,'source'))
        require(info['E14_AS_epochs']==expected and info['E14_in_prn_list']==bool(expected)
                and info['galileo_records']==27*2880+expected==audit['satellite_records'][c],c)
        for sat in sats:
            v = coverage[c,sat]
            present = sat!='E14' or bool(expected)
            require(int(v['day'])==(expected if sat=='E14' else 2880)
                    and int(v['trial'])==(480 if present else 0)
                    and v['header']==str(present),(c,sat))
        z = trial[c,]
        require(int(z['n'])==27 and int(z['steps'])==479 and int(z['satellite_steps'])==12933
                and z['prns'].split()==peers, (c,'fixed roster'))
        close(z['projected_rms_ps'],dict(CODE=0,GFZ=4.313802,ESA=2.637632,GRG=3.124529)[c],c,1.e-6)
        for (name,t),v in adj.items():
            if name==c:
                present_e14=bool(expected and (c=='CODE' or t not in gap))
                require(bool(v['relative_E14_ns'])==present_e14, (c,t,'support',present_e14))
        if c=='CODE':
            continue
        for w,nsteps in [('day',2879),('pre',239),('post',239),('trial',479)]:
            z=common[c,w]
            n=28 if c=='GRG' and w!='day' else 27
            require(int(z['n'])==n and int(z['n_steps'])==nsteps and
                    int(z['satellite_steps'])==n*nsteps, (c,w,'steps'))
            close(z['pair_increment_rms_ns'],
                  math.sqrt(2*n/(n-1))*float(z['projected_increment_rms_ns']), (c,w,'pair RMS'))
            if w=='trial' and n==27:
                close(float(z['projected_increment_rms_ns'])*1000,trial[c,]['projected_rms_ps'],c)
            for sat in ('E14','E11'):
                v=focal[c,sat,w]
                covered=nsteps if sat=='E11' else (0 if not expected else nsteps-3*(w=='day'))
                require(int(v['paired_steps'])==covered and int(v['n_peers'])==len(peers)-int(sat=='E11')
                        and v['peers'].split()==[k for k in peers if k!=sat], (c,sat,w,'coverage'))
                for field in ('other_median_ns','median_abs_difference_ns'):
                    require(bool(v[field])==(covered==nsteps), (c,sat,w,field))
        for sat,t in product(('E14','E11'),('09:12:30','09:13:00','09:13:30')):
            v=event[c,sat,t]
            paired=(sat=='E11' or (c=='GRG' and t=='09:13:30'))
            require(v['paired']==str(paired) and bool(v['other_ns'])==bool(v['difference_ns'])==paired,
                    (c,sat,t,'unavailable increments'))
            if sat=='E14':
                close(v['CODE_ns'],adj['CODE',t]['relative_E14_ns'],t)
                require(v['other_ns']==adj[c,t]['relative_E14_ns'],(c,sat,t))
    for w,z in zip(('pre','post','trial'),(14.389414,-13.044480,-13.005411)):
        close(focal['GRG','E14',w]['other_median_ns'],z,w,1.e-6)
    close(focal['GRG','E14','trial']['median_abs_difference_ns'],0.002104,'paired MAD',1.e-8)
    endpoint=audit['E14_endpoints_091130_to_091300_GPST']
    for name,k in [('CODE',29.7494082),('GRG',29.9214686)]:
        close(endpoint[name]['endpoint_difference_ns'],k,name,1.e-6)
    return sats,source,focal,trial


def check_controls(all_runs):
    """Look up the two overlapping CODE subsets independently of the simulation."""
    folder = PUBLIC/'prior_sensitivity/results'
    control_paths = {
        'unfiltered':[folder/'nominal_broadcast.csv',folder/'fault_scenarios.csv'],
        'service':[HERE.parent/'experiments/results/service.csv.gz']}
    totals = {}
    for roster,paths in control_paths.items():
        seen = set()
        maxd = 0.
        for path in paths:
            for row in rows(path):
                if row['date']!=DATE or row['variant'] not in MODES:
                    continue
                k=(roster,'CODE',*key(row,'variant network scenario method repetition'))
                require(k in all_runs and k not in seen, ('control',k))
                seen.add(k)
                for field in METRICS:
                    x,y = float(row[field]),float(all_runs[k][field])
                    if field in METRICS[:2]:
                        require(x==y,(k,field))
                    else:
                        close(x,y,(k,field))
                        maxd=max(maxd,abs(x-y))
        expected = {k for k in all_runs if k[:2]==(roster,'CODE')
                    and (roster!='unfiltered' or k[5]!='H1')}
        require(seen==expected, 'incomplete controls')
        totals[roster] = {'matched':len(seen),'max_abs_rmse_difference_ns':maxd}
    require([totals[k]['matched'] for k in control_paths]==[1650,1800], 'reference counts')
    return totals


def check_paths(path,runs):
    """Score from the 5 cm target and 15 samples, without the flight-metrics helper."""
    series=defaultdict(dict)
    limit=0.05*1.e9/299792458
    for row in rows(path):
        c,v,m,r=key(row,'product variant method repetition')
        k=('unfiltered',c,v,'T0_geometry','normal',m,r)
        base=runs[k]
        require(base['mask_sha256']==row['mask_sha256'],(k,'path mask'))
        j=int(row['s_after_anchor'])
        close(row['threshold_ns'],limit,'5 cm',1.e-13)
        require(j not in series[k],(k,'duplicate epoch',j))
        series[k][j]=float(row['phase_rmse_ns'])
    outcome=[]
    for c,v,m,r in product(('CODE','GRG'),MODES,('ea_adts','H1'),REPS):
        k=('unfiltered',c,v,'T0_geometry','normal',m,r)
        z=runs[k]
        require(sorted(series[k])==list(range(0,7200,30)), (k,'time axis'))
        x=[series[k][j] for j in range(0,7200,30)]
        require(all(math.isfinite(i) and i>=0 for i in x),k)
        good=[i<=limit for i in x]
        onset=next((i for i in range(226) if all(good[i:i+15])),None)
        hit=onset is not None
        require(int(z['offline_attained'])==int(hit), (k,'hold'))
        close(z['restricted_confirmation_s'],(onset+14)*30 if hit else 7170, (k,'time'))
        close(z['post_fault_mean_rmse_ns'],st.fmean(x),(k,'post'))
        close(z['tail_mean_rmse_ns'],st.fmean(x[-100:]),(k,'tail'))
        outcome.append(dict(product=c,variant=v,method=m,repetition=int(r),
                            first_interval_s=onset*30 if hit else None,
                            confirmation_s=(onset+14)*30 if hit else None,
                            later_exceedance=not all(good[onset+15:]) if hit else None,
                            tail_exceedances=100-sum(good[-100:]),last_rmse_ns=x[-1]))
    require(len(series)==24,'error path count')
    return outcome


def check_replay(root, sats):
    inputs = unique(root/'inputs.csv','roster product variant')
    runs = unique(root/'runs.csv.gz',CELL+' repetition')
    summary = unique(root/'summary.csv',CELL)
    pairs = unique(root/'pairs.csv',CELL)
    require([len(t) for t in (inputs,runs,summary,pairs)]==[20,18000,6000,4200],'panel sizes')
    masks = {}
    paired = Counter()
    mis = Counter()
    mismatches = []
    for (subset,name),variant in product(ROSTERS,MODES):
        roster = inputs[subset,name,variant]
        expected = sats - dict(unfiltered=set(),common={'E14'},service={'E14','E18'})[subset]
        require(roster['satellites'].split()==sorted(expected) and
                int(roster['n'])==len(expected)==SIZES[subset], (subset,name,'PRNs'))
        require(bool(roster['E14_mean_increment_ns'])==(subset=='unfiltered'), 'E14 absence')
        for net,case,method in product(NETS,CASES,METHODS):
            cell = subset,name,variant,net,case,method
            z = summary[cell]
            group = [runs[(*cell,k)] for k in REPS]
            require(int(z['runs'])==len(group),cell)
            for row in group:
                token = key(row,'roster network scenario repetition')
                mask = key(row,'delivered mask_sha256')
                require(masks.setdefault(token, mask)==mask and int(mask[0])>0 and
                        re.fullmatch('[0-9a-f]{64}',mask[1]), (cell,'contacts'))
                require(row['offline_attained'] in ('0','1') and
                        all(math.isfinite(float(row[f])) and float(row[f])>=0 for f in METRICS),cell)
            counts = sum(int(i['offline_attained']) for i in group)
            require(int(z['attained'])==counts,(cell,'attainment'))
            for target,field in zip(('mean_restricted_confirmation_s','mean_tail_ns','mean_post_fault_ns'),
                                    METRICS[1:]):
                close(z[target],st.fmean(float(i[field]) for i in group), (cell,target))
            if net==NETS[0] and case==CASES[0] and method in ('H1','ea_adts'):
                want = 0 if subset=='unfiltered' and method=='ea_adts' else 3
                require(counts==want,(cell,'nominal'))
            if name=='CODE':
                continue
            p = pairs[cell]
            delta = []
            disagree = 0
            for k,row in enumerate(group):
                code = runs[subset,'CODE',variant,net,case,method,str(k)]
                delta.append(float(row['tail_mean_rmse_ns'])-float(code['tail_mean_rmse_ns']))
                if row['offline_attained']!=code['offline_attained']:
                    disagree+=1
                    mismatches.append({**{j:row[j] for j in (CELL+' repetition').split()},
                                      'CODE_attained':int(code['offline_attained']),
                                      'other_attained':int(row['offline_attained'])})
            pid = subset+'/'+name
            paired[pid]+=3
            mis[pid]+=disagree
            require(int(p['n'])==3 and int(p['disagreements'])==disagree,cell)
            close(p['delta_tail_ns'],st.fmean(delta),cell)
            close(p['mean_abs_diff_ns'],st.fmean(map(abs,delta)),cell)
            close(p['max_abs_diff_ns'],max(map(abs,delta)),cell)
    require(len(masks)==225 and sum(paired.values())==12600, 'incomplete pairing')
    transitions = Counter((x['scenario'], x['network'], x['CODE_attained'], x['other_attained'])
                          for x in mismatches)
    require(transitions == {('bias_5sigma','T2_cap4',1,0):3, ('bias_5sigma','T2_cap1',1,0):3,
                            ('storm_100','T1_cap4',0,1):5}, 'event-day attainment transitions')
    require(dict(+mis) == {'unfiltered/GRG':3, 'common/ESA':3, 'service/GFZ':3, 'service/GRG':2},
            'attainment disagreements by roster')
    refs = check_controls(runs)
    prior = json.loads((root/'reference_check.json').read_text())
    for k,expected in [('prior',1650),('service',1800)]:
        require(prior[k]['runs']==expected and max(prior[k]['max_abs_differences'].values())<1.e-9,
                (k,'reference'))
    receipt = {'outputs':len(runs),'mask_groups':len(masks),'cells':len(summary),
               'control_comparison':refs,'paired_outputs':sum(paired.values()),
               'attainment_disagreements':len(mismatches),
               'by_roster_and_product':{k:{'pairs':v,'disagreements':mis[k]} for k,v in paired.items()},
               'transitions':[dict(scenario=s, network=n, CODE_attained=a, other_attained=b, pairs=m)
                              for (s,n,a,b),m in sorted(transitions.items())],
               'discordant_keys':mismatches}
    receipt['nominal_paths']=check_paths(root/'paths.csv.gz',runs)
    return summary,receipt


def verify(root):
    sats,source,focal,trial=check_clocks(root)
    summary,report=check_replay(root/'replay',sats)
    report['date_GPST']=DATE
    report['E14_day_counts']={name:source[name]['E14_AS_epochs'] for name in CENTRES}
    report['GRG_CODE_median_absolute_E14_difference_ps']=float(
        focal['GRG','E14','trial']['median_abs_difference_ns'])*1000
    return report


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=HERE/'results')
    parser.add_argument('--save',type=Path,help='Write a new JSON receipt')
    args=parser.parse_args()
    report=verify(args.results)
    if args.save:
        with args.save.open('x',encoding='utf-8') as f:
            json.dump(report,f,indent=2)
            f.write('\n')
    print('Checked',report['outputs'],'outputs,',report['paired_outputs'],'pairs,',
          report['attainment_disagreements'],'attainment disagreements.')
    for name,r in report['by_roster_and_product'].items():
        print(name,r['disagreements'],'/',r['pairs'])
