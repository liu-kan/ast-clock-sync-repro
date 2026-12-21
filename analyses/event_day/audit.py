"""Independent event-day check with Python's standard library.

Read RINEX clock text again as Decimal numbers. Do not import the main parser
or use the prepared NPZ, NumPy or pandas. Verify paired support, peer medians
and all unordered pair increments, and inspect the GFZ explanatory records.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timedelta
from decimal import Decimal
import gzip
from itertools import combinations
import json
import math
from pathlib import Path
import re
import statistics as st
from collections import defaultdict

from products import files

DATE = datetime(2026, 2, 10)
WINDOWS = {'day':(0,2880), 'pre':(840,1080), 'post':(1200,1440), 'trial':(1440,1920)}
CENTRES = ('CODE','GFZ','ESA','GRG')
GAP = (1104,1105)
NANO = Decimal('1e9')


def require(test, msg):
    if not test:
        raise AssertionError(msg)


def time(key):
    return (DATE+timedelta(seconds=key*30)).strftime('%H:%M:%S')


def raw(path):
    data = defaultdict(dict)
    pattern = re.compile(r'^AS\s+(E\d\d)\s+(\d{4})\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+'
                         r'(\d+\.\d+)\s+\d+\s+([+\-.\dED]+)')
    with gzip.open(path,'rt',encoding='ascii') as fp:
        for line in fp:
            if not line.startswith('AS E'):
                continue
            m = pattern.match(line)
            require(m, 'Bad record '+line)
            prn, *epoch, seconds, bias = m.groups()
            require(Decimal(seconds) in (0,30), seconds)
            t = datetime(*map(int,epoch), int(Decimal(seconds)))
            idx = int((t-DATE).total_seconds())//30
            require(0<=idx<=2880 and idx not in data[prn], (t,prn))
            data[prn][idx] = Decimal(bias.replace('D','E'))*NANO
    return dict(data)


def gfz_aux(paths, peers):
    # The filename says 30S, but every Galileo series is at 300 s here.
    rapid = raw(paths['GFZrapid'])
    require(set(rapid)==set(peers), 'GFZ rapid roster')
    require(all(list(row)==list(range(0,2880,10)) for row in rapid.values()), 'GFZ rapid grid')
    times = []
    sats = defaultdict(int)
    with gzip.open(paths['GFZorbit'],'rt',encoding='ascii') as f:
        for row in f:
            if row.startswith('*'):
                k = row.split()
                require(Decimal(k[-1])==0, 'Non-zero seconds in orbit grid')
                times.append(datetime(*map(int,k[1:6])))
            if row.startswith('PE'):
                sats[row[1:4]] += 1
    require(times==[DATE+timedelta(minutes=5*j) for j in range(289)], 'GFZ orbit grid')
    require(set(sats)==set(peers) and set(sats.values())=={289}, 'GFZ SP3 membership')
    with gzip.open(paths['GFZreport'],'rt',encoding='ascii') as f:
        rows = f.readlines()
    lines = [i+1 for i,z in enumerate(rows) if re.fullmatch(
        r'2026-041\s+E14\s+modelling problems \(deleted from SP3\)',z.strip())]
    require(lines==[578], ('GFZ weekly report',lines))
    return dict(rapid_galileo=len(rapid), rapid_epochs=288, rapid_sampling_s=300,
                orbit_galileo=len(sats), orbit_epochs_including_next_midnight=len(times),
                orbit_sampling_s=300, E14_in_GfzFinalOrbit=False, E14_in_GfzRapidClock=False,
                gfz_report_remark_line=lines[0], remark_scope='SP3 deletion for modelling problems')


def entries(root, name, key):
    with (root/(name+'.csv')).open(newline='',encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    table = {tuple(r[k] for k in key.split()):r for r in rows}
    require(len(table)==len(rows),name+' duplicate')
    return table


def verify(paths, root):
    products = {k:raw(paths[k]) for k in CENTRES}
    code = products['CODE']
    sats = sorted(code)
    peers = [k for k in sats if k!='E14']
    require(len(sats)==28 and all(set(products[k])==set(peers) for k in ('GFZ','ESA')), 'Peer mismatch')
    require(set(products['GRG'])==set(sats),'GRG roster')
    cov = entries(root,'coverage','product prn')
    require(len(cov)==112,'Coverage rows')
    count = {}
    for name,product in products.items():
        count[name] = 0
        for sat in sats:
            samples = product.get(sat,{})
            want = set(range(2881 if name=='GRG' else 2880))
            if sat=='E14':
                if name=='GRG':
                    want -= set(GAP)
                if name in ('GFZ','ESA'):
                    want.clear()
            require(set(samples)==want, (name,sat,'unexpected clock epochs'))
            n = len(want-{2880})
            row=cov[name,sat]
            require(int(row['day'])==n and int(row['trial'])==(480 if n else 0)
                    and row['header']==str(bool(n)), (name,sat,'coverage'))
            count[name] += n

    report = dict(satellite_records=count, GRG_next_midnight_records_discarded=28,
                  GRG_E14_missing_epochs_GPST=[time(k) for k in GAP],
                  GFZ=gfz_aux(paths,peers))
    diff = {}
    for name,product in products.items():
        diff[name] = {sat:{k:v-x[k-1] for k,v in x.items() if k-1 in x and k<2880}
                      for sat,x in product.items()}

    def contrast(name, sat, k):
        x=diff[name]
        if k not in x.get(sat,{}):
            return None
        return x[sat][k]-st.median(x[s][k] for s in peers if s!=sat)

    # The 90 s bridge is an endpoint difference. It is never divided into
    # synthetic samples or used to determine a time of change.
    bridge = {}
    for name in ('CODE','GRG'):
        x = products[name]
        differences = {sat:x[sat][1106]-x[sat][1103] for sat in sats}
        v = differences['E14']-st.median(differences[s] for s in peers)
        bridge[name] = dict(endpoint_difference_ns=float(v),
                            before_ns=float(contrast(name,'E14',1103)),
                            after_ns=float(contrast(name,'E14',1107)))
    report['E14_endpoints_091130_to_091300_GPST']=bridge

    errors=[]
    def validate(value, field):
        if value is None:
            require(field=='','Expected explicit blank')
        else:
            d=abs(float(value)-float(field))
            require(d<1e-8,(value,field,d))
            errors.append(d)

    contrasts = entries(root,'focal','centre window target')
    e = entries(root,'event','centre target end_GPST')
    common = entries(root,'common','centre window')
    require((len(contrasts),len(e),len(common))==(24,18,12),'Table shape')
    for (name,sat,t),row in e.items():
        k=next(i for i in range(1105,1108) if time(i)==t)
        u=contrast('CODE',sat,k)
        v=contrast(name,sat,k)
        validate(u,row['CODE_ns'])
        validate(v,row['other_ns'])
        validate(None if v is None else u-v,row['difference_ns'])
        require(row['paired']==str(v is not None),'Paired flag')
    for (name,win,sat),row in contrasts.items():
        a,b=WINDOWS[win]
        steps=range(a+1,b)
        u=[contrast('CODE',sat,k) for k in steps]
        v=[contrast(name,sat,k) for k in steps]
        validate(st.median(u),row['CODE_median_ns'])
        n=sum(z is not None for z in v)
        require(n==int(row['paired_steps']), 'Paired support')
        validate(st.median(v) if n==len(steps) else None,row['other_median_ns'])
        validate(st.median(abs(x-y) for x,y in zip(u,v)) if n==len(steps) else None,
                 row['median_abs_difference_ns'])
    pair_counts = {}
    for (name,win),row in common.items():
        lo,hi=WINDOWS[win]
        group=sats if name=='GRG' and win!='day' else peers
        pairs=list(combinations(range(len(group)),2))
        require(row['prns'].split()==group,'Complete roster')
        sums=[]
        for t in range(lo+1,hi):
            d=[float(diff['CODE'][k][t]-diff[name][k][t]) for k in group]
            sums.append(math.fsum((d[i]-d[j])**2 for i,j in pairs))
        n=len(pairs)*len(sums)
        pair_counts[name+'_'+win]=n
        rms=math.sqrt(math.fsum(sums)/n)
        validate(rms,row['pair_increment_rms_ns'])
        validate(rms*math.sqrt((len(group)-1)/(2*len(group))),row['projected_increment_rms_ns'])
    fixed = entries(root,'common_trial','product')
    adj = entries(root,'adjacent','product end_GPST')
    require(len(fixed)==4 and len(adj)==60, 'Unexpected fixed panel size')
    for name in CENTRES:
        for t in range(1099,1114):
            validate(contrast(name,'E14',t),adj[name,time(t)]['relative_E14_ns'])
        values = []
        for k in range(1441,1920):
            x = [diff['CODE'][s][k] - diff[name][s][k] for s in peers]
            mu = sum(x)/len(x)
            values.extend((u-mu)**2 for u in x)
        row = fixed[name,]
        require(row['prns'].split()==peers and len(values)==int(row['satellite_steps'])==12933,'Trial support')
        validate(float((sum(values)/len(values)).sqrt()),float(row['projected_rms_ps'])/1000)
    report.update(checks=len(errors),max_abs_difference_ns=max(errors),unordered_pair_steps=pair_counts)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--data',type=Path)
    p.add_argument('--results',type=Path,required=True)
    p.add_argument('--save',type=Path)
    a=p.parse_args()
    out=json.dumps(verify(files(a.inputs,a.data),a.results),indent=2)
    print(out)
    if a.save:
        with a.save.open('x',encoding='utf-8') as f:
            f.write(out+'\n')
