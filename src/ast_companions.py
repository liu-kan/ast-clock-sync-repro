"""Build the two interactive sensitivity panels using local inputs and Plotly.js."""
import csv
from html import escape
import json
from pathlib import Path

from ast_data import require

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "analyses/experiments"


def companion_pages(dest, plotly):
    model_html(dest, plotly)
    hold_html(dest, plotly)


def model_html(dest,plotly):
    p=Path(__file__).with_name('regular.html')
    html=p.read_text(encoding='utf8')
    with (DATA/'regular/critical.csv').open(encoding='utf8') as f:
        records=list(csv.DictReader(f))
    ranges={}
    opts=[]
    rows=[]
    for row in records:
        n_in,n_out=int(row['internal']),int(row['cross'])
        key=f'{n_in}-{n_out}'
        ranges.setdefault(key,dict(n_in=n_in,n_out=n_out))['on' if row['history']=='1' else 'off']=[row['last_pass'],row['first_fail']]
    for key,v in ranges.items():
        n_in,n_out=v['n_in'],v['n_out']
        def limits(a,b):
            return a+'–'+b if b else 'Above 24'
        sel=' selected' if key=='3-1' else ''
        opts.append(f'<option value="{key}"{sel}>{n_in} within + {n_out} across ({n_in+n_out} total)</option>')
        rows.append(f'<tr id="row-{key}"><td>{n_in}</td><td>{n_out}</td><td>{n_in+n_out}</td>'
            f'<td>{limits(*v["on"])}</td><td>{limits(*v["off"])}</td>'
            f'<td><button id="load-{key}" type="button" aria-label="Select {n_in} within and {n_out} across">Select</button></td></tr>')
    require(len(ranges) == 6, "Expected six two-group designs")
    for k,s in [('OPTIONS',''.join(opts)), ('TABLE',''.join(rows)),('RANGES',json.dumps(ranges,separators=(',',':'))),
                ('PLOTLY_LICENSE',escape((ROOT/'licenses/Plotly-js-MIT.txt').read_text(encoding='utf8'))),('PLOTLY_JS',plotly)]:
        require(html.count('{{'+k+'}}') == 1, 'Invalid template key ' + k)
        html=html.replace('{{'+k+'}}',s)
    (dest/'recovery.html').write_text(html,encoding='utf8',newline='\n')

def hold_html(dest,plotly):
    html=Path(__file__).with_name('hold.html').read_text(encoding='utf8')
    with (DATA/'criteria/scores.csv').open(encoding='utf8') as f:
        raw=list(csv.DictReader(f))
    dates=sorted(set(d['date'] for d in raw))
    require(len(dates) == 32 and len(raw) == 8256, "Incomplete hold scores")
    packed={}
    align={}
    for r in raw:
        tag=r['arm']
        ident=(r['date'],int(r['rep']),r['pattern'],int(r['A']))
        align.setdefault(tag,[]).append(ident)
        packed.setdefault(tag,[]).append([dates.index(ident[0])]+[float(r[f'peak_{h}']) for h in (5,15,30)])
    desc={}
    def case(key,title,a,b,first,second,note):
        require(align[a] == align[b] and len(align[a]) == len(set(align[a])), 'Unpaired arms ' + key)
        desc[key]=dict(a=a,b=b,first=first,second=second,note=note,title=title)
    for amp in (24,20,16,12,8,4):
        k='ramp'+str(amp)
        case(k,f'Imposed ±{amp} ns per 30 s',k,k+'_H1','Adaptive history','History fixed at 1',
             f'Service screen, fixed prior, T0. The leading imposed increment has magnitude {amp} ns per 30 s. Compare history settings on identical perturbations.')
    for sc,name in [('normal','nominal'),('clock_jump','phase step'),('storm_100','mixed stress')]:
        case(sc,'T2/1 under '+name,'T2_'+sc,'long_'+sc,'Original difference','Difference over 3–20 epochs',
             'Service screen, fixed prior, T2/1. Under '+name+' conditions the restricted rule keeps the phase correction but updates the increment only if a sample 3–20 epochs old is available.')
    for sat in ('E14','E11'):
        case(sat,sat+' prior alone','raw',sat,'No prior','Prior on '+sat,
             'Full product roster, nominal T0. Change the clock input for '+sat+' alone. All satellites and inter-satellite errors remain in the experiment.')
    case('prior','Prior on the full roster','raw','frozen','No prior','Fixed prior',
         'Full product roster, nominal T0. Compare clock inputs with the observer history active. The selected broadcast record is held for the full window.')
    for k,p in [('raw','no prior'),('frozen','fixed prior')]:
        case(k,'History with '+p,k,k+'_H1','Adaptive history','History fixed at 1',
             'Full product roster, nominal T0, '+p+'. Keep the instantaneous robust weight in both runs.')
    case('contacts','Geometry and T1/1','screen','T1','T0','T1/1',
         'Service screen, fixed prior, nominal inputs. T0 uses the geometry schedule. T1/1 allows at most one contact per node and epoch.')
    case('interval','T1/1 and T2/1','T1','T2_normal','T1/1','T2/1',
         'Service screen, fixed prior, nominal inputs. The two one-contact schedules differ in persistence, setup and delivery. This contrast does not isolate one of those factors.')
    require({v[s] for v in desc.values() for s in ('a', 'b')} == set(packed), 'Unmatched arms')
    def serial(q):
        return json.dumps(q,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<',r'\u003c')
    def opts(q):
        return ''.join(f'<option value="{k}">{escape(n)}</option>' for k,n in q.items())
    for k,s in [('CASES',opts({k:v['title'] for k,v in desc.items()})),
                ('DAYS',opts({'all':'All 32 dates',**{k:k for k in dates}})),
                ('DATES',serial(dates)),('DESIGN',serial(desc)),('SCORES',serial(packed)),
                ('PLOTLY_LICENSE',escape((ROOT/'licenses/Plotly-js-MIT.txt').read_text(encoding='utf8'))),('PLOTLY_JS',plotly)]:
        require(html.count('{{'+k+'}}') == 1, 'Invalid template key ' + k)
        html=html.replace('{{'+k+'}}',s)
    (dest/'hold.html').write_text(html,encoding='utf8',newline='\n')
