"""Identify products by exact digest and content. No downloads or reference writes.
An independent inventory of the 166 archived inputs, including unused screening days.
"""
import argparse,csv,datetime as dt,gzip,hashlib,json,re
from collections import Counter
from pathlib import Path

CODE_24='10.48350/197028'
CODE_26='10.48620/97775'

def table(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def sources(pkg,study):
    for row in table(pkg/'reports/Data_Manifest.csv'):
        if not row['file'].endswith('.npz'):
            yield '2025',study/row['file'],row['sha256'],row['role']
    data=study/'data/raw'
    for row in json.loads((pkg/'configs/external_2026_provenance.json').read_text(encoding='utf-8-sig')):
        yield '2026',data/'external_2026'/row['file'],row['sha256'],'external'
    for row in table(pkg/'prior_sensitivity/broadcast_navigation_files.csv'):
        yield 'navigation',data/'broadcast_navigation'/row['file'],row['sha256'],'prior'

def read_one(group,file,expected,role):
    sha=hashlib.sha256(file.read_bytes()).hexdigest()
    if sha!=expected:raise ValueError('Changed input '+file.name)
    item=dict(group=group,role=role,filename=file.name,sha256=sha)
    if file.suffix=='.snx':
        h=file.read_text(encoding='latin1')
        release=re.search(r'satellite meta data.*?release (\d+)',h,re.I)[1]
        return dict(item,kind='metadata',release=release)
    with gzip.open(file,'rt',encoding='latin1') as f:
        # Headers are short for the archived SP3 and clock files. Only read the
        # program record of each potentially long broadcast navigation header.
        a,b=next(f),next(f)
        if group=='navigation':
            return dict(item,kind='navigation',producer=b[20:40].strip(),program=b[:20].strip())
        if file.name.endswith('SP3.gz'):
            header=[a,b]
            stamp=[]
            for line in f:
                if line.startswith('*'):
                    fields=line.split()
                    stamp.append(dt.datetime(*map(int,fields[1:6]))+dt.timedelta(seconds=float(fields[6])))
                elif not stamp:header.append(line)
            gaps={(y-x).total_seconds() for x,y in zip(stamp,stamp[1:])}
            assert len(stamp)==int(a.split()[-5]) and gaps=={float(b.split()[3])}=={300.}
            scale=next(x.split()[3] for x in header if x.startswith('%c'))
            item.update(kind='orbit',frame=a.split()[-3],epochs=len(stamp),interval_s=300,time_header=scale)
        else:
            assert file.name.endswith('CLK.gz')
            header=[a,b]
            for line in f:
                header.append(line)
                if 'END OF HEADER' in line:break
            assert 'END OF HEADER' in header[-1]
            scale=next((x.split()[0] for x in header if 'TIME SYSTEM ID' in x),'')
            if not scale and any('broadcast GPS time' in x for x in header):scale='GPS (comment)'
            item.update(kind='clock',time_header=scale)
    if file.name.startswith('COD'):
        ids=set(re.findall(r'10\.\d{4,}/\d+', ''.join(header)))
        assert len(ids)==1
        item['code_header_doi']=ids.pop()
        day=file.name.split('_')[1][:7]
        assert item['code_header_doi']==(CODE_24 if day<='2026130' else CODE_26)
    return item

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--public',type=Path,required=True)
    p.add_argument('--study',type=Path,required=True,help='Directory containing data and baseline')
    p.add_argument('--csv',type=Path,help='Optional file to create outside the input trees')
    a=p.parse_args()
    if not __debug__:raise ValueError('Enable Python assertions')
    rows=[read_one(*parts) for parts in sources(a.public,a.study)]
    assert len(rows)==len({x['filename'] for x in rows})==166
    assert Counter(x['kind'] for x in rows)==dict(orbit=50,clock=50,metadata=2,navigation=64)
    assert Counter(x['code_header_doi'] for x in rows if 'code_header_doi' in x)=={CODE_24:50,CODE_26:22}
    assert {x['release'] for x in rows if x['kind']=='metadata'}=={'2441','2446'}
    assert sum('15M_ORB' in x['filename'] and x.get('interval_s')==300 for x in rows)==14
    for key in ('kind','code_header_doi','time_header','frame','producer','release'):
        print(key,dict(Counter(row[key] for row in rows if key in row)))
    if a.csv:
        cols='group role filename kind program producer release frame interval_s epochs time_header code_header_doi sha256'
        with a.csv.open('x',encoding='utf8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=cols.split(),lineterminator='\n')
            w.writeheader()
            w.writerows(sorted(rows,key=lambda x:(x['group'],x['filename'])))
if __name__=='__main__':main()
