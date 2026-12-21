"""Check the sensitivity of the reference used in relative clock increments.

All arithmetic on clock biases is decimal. A sample is used only if both
endpoints lie in the requested half-open window. Single reference choices
and leave-one-out medians share observations and are not independent trials.
"""
from decimal import Decimal
from statistics import median
from pathlib import Path
import csv
import gzip
import json
import hashlib
import argparse

CENTRES={'E14':('CODE','GRG'),'E11':('CODE','GRG','GFZ','ESA')}
TIMES={'pre':(7,9),'post':(10,12),'trial':(12,16)}


def load_clock(f,metadata):
    if hashlib.sha256(f.read_bytes()).hexdigest()!=metadata['sha256']:
        raise ValueError('Incorrect source bytes for '+f.name)
    data={}
    with gzip.open(f,'rt',encoding='ascii') as stream:
        for line in stream:
            if not line.startswith('AS'):
                continue
            tokens=line.replace('D-','E-').replace('D+','E+').split()
            if tokens[0]!='AS' or not tokens[1].startswith('E'):
                continue
            name=tokens[1]
            day=tuple(map(int,tokens[2:5]))
            h,m=int(tokens[5]),int(tokens[6])
            sec=Decimal(tokens[7])
            assert sec in (0,30)
            if day==(2026,2,11) and (h,m,sec)==(0,0,0):
                continue
            assert day==(2026,2,10)
            t=(60*h+m)*2+int(sec//30)
            assert 0<=t<2880
            row=data.setdefault(name,{})
            assert t not in row
            row[t]=Decimal(tokens[9])*Decimal(10)**9
    return data


def descriptors(r,a):
    return dict(minimum=str(min(r)),maximum=str(max(r)),median=str(median(r)),
                centres_and_references=len(r),paired_reference_count=len(a),
                paired_median_abs_difference_min_ps=str(min(a)*1000),
                paired_median_abs_difference_max_ps=str(max(a)*1000),
                positive=sum(v>0 for v in r),negative=sum(v<0 for v in r))


def check_summary(rows,summary):
    # Independently reconstruct the counts and extrema from output rows.
    peers={row['peer'] for row in rows if row['target']=='E14'}
    assert len(peers)==27 and 'E11' in peers and 'E14' not in peers
    assert len(rows)==948 and len(summary)==12
    for target,centres in CENTRES.items():
        for period,(lo,hi) in TIMES.items():
            steps=(hi-lo)*120-1
            for rule in ('single_peer','omit_one_peer'):
                keys={(c,s) for c in centres for s in peers-{target}}
                values=[]
                differences=[]
                for row in rows:
                    if (row['target'],row['window'],row['reference_rule'])!=(target,period,rule):
                        continue
                    c=row['product']
                    keys.remove((c,row['peer']))
                    v=Decimal(row['median_target_minus_reference_ns'])
                    d=Decimal(row['median_abs_difference_from_CODE_ps'])
                    plus=target=='E11' or period=='pre'
                    assert (v>0 if plus else v<0) and int(row['steps'])==steps
                    assert int(row['positive_steps'])==(steps if plus else 0)
                    assert int(row['negative_steps'])==(0 if plus else steps)
                    values.append(v)
                    if c=='CODE':
                        assert not d
                    else:
                        assert d>=0 and d.is_finite()
                        differences.append(d/1000)
                assert not keys
                expected=descriptors(values,differences)
                current=summary[target+'_'+period+'_'+rule]
                assert expected.keys()==current.keys()
                assert all(Decimal(expected[k])==Decimal(current[k]) for k in expected)


def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--package',type=Path,default=Path(__file__).resolve().parents[2],
                     help='Path to the distribution when running a copy of this script')
    cli.add_argument('--products',type=Path,help='Directory containing the four original final clock files')
    cli.add_argument('--code',type=Path,help='Use an existing CODE file elsewhere')
    cli.add_argument('--out',type=Path,help='Fresh directory for a replay from original clocks')
    args=cli.parse_args()
    if not __debug__:
        raise SystemExit('Use assertions')
    day=args.package/'analyses/event_day'
    files=json.loads((day/'products.json').read_text())
    ref=day/'results/references'
    with (ref/'reference_choices.csv').open(encoding='utf-8',newline='') as fp:
        frozen=list(csv.DictReader(fp))
    published=json.loads((ref/'reference_sensitivity.json').read_text(encoding='utf-8'))
    check_summary(frozen,published)
    print('Checked 948 reference choices across three windows and two targets.')
    if args.products is None:
        if args.out or args.code:
            cli.error('--products is required with --out or --code')
        return
    if not args.out or (args.out.exists() and any(args.out.iterdir())):
        cli.error('Choose a new or empty --out for the clock replay')
    if args.out.resolve().is_relative_to(args.package.resolve()):
        cli.error('Keep new results outside the distribution')
    known={}
    with (day/'results/focal.csv').open() as f:
        for z in csv.DictReader(f):
            known[z['centre'],z['target'],z['window']]=z
    clocks={c:load_clock(args.code if c=='CODE' and args.code else args.products/files[c]['file'],files[c])
            for c in CENTRES['E11']}
    peers=set(clocks['CODE'])-{'E14'}
    assert len(peers)==27 and set(clocks['GRG'])==peers|{'E14'}
    assert set(clocks['GFZ'])==set(clocks['ESA'])==peers
    assert set(range(2880))-set(clocks['GRG']['E14'])=={1104,1105}
    summary={}
    rows=[]
    for target,centres in CENTRES.items():
        names=sorted(peers-{target})
        for period,(start,end) in TIMES.items():
            indices=list(range(start*120+1,end*120))
            direct={}
            loo={}
            for c in centres:
                data=clocks[c]
                def steps(prn):
                    return [data[prn][k]-data[prn][k-1] for k in indices]
                inc=steps(target)
                delta={prn:[s-v for s,v in zip(inc,steps(prn))] for prn in names}
                direct[c]=delta
                # For n even the median is the arithmetic mean of the middle order statistics.
                full=median([median(v) for v in zip(*delta.values())])
                base=known['GRG' if c=='CODE' else c,target,period]
                want=Decimal(base['CODE_median_ns' if c=='CODE' else 'other_median_ns'])
                assert abs(full-want)<Decimal('0.00000001'),(period,c,target,full,want)
                loo[c]={skip:[median(v) for v in zip(*(delta[j] for j in names if j!=skip))]
                        for skip in names}
            for label,values in [('single_peer',direct),('omit_one_peer',loo)]:
                r=[]
                a=[]
                for c in centres:
                    for ref in names:
                        v=values[c][ref]
                        g=median(v)
                        r.append(g)
                        absolute=median([abs(x-y) for x,y in zip(v,values['CODE'][ref])])
                        if c!='CODE':
                            a.append(absolute)
                        rows.append(dict(target=target,window=period,product=c,reference_rule=label,
                             peer=ref,steps=len(v),median_target_minus_reference_ns=str(g),
                             median_abs_difference_from_CODE_ps=str(absolute*1000),
                             positive_steps=sum(i>0 for i in v),negative_steps=sum(i<0 for i in v)))
                summary[target+'_'+period+'_'+label]=descriptors(r,a)
    assert len(rows)==3*2*(2*27+4*26)
    check_summary(rows,summary)
    assert summary==published,'Reference summary differs from the supplied results'
    assert [{k:str(v) for k,v in r.items()} for r in rows]==frozen,'Replayed reference rows differ'
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'reference_choices.csv').open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    (args.out/'reference_sensitivity.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(len(rows),'replayed reference/window rows matched on GPS day 2026-02-10')
    for name,v in summary.items():
        print(name,v['minimum'],v['maximum'],v['positive'],v['negative'])


if __name__=='__main__':
    main()
