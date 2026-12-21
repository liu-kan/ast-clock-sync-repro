"""Compare 30 s CODE/GFZ products on a common 24 h Galileo roster.
Default mode validates six available days against the prepared 4 h matched clocks.
Optional mode reads the 10 February GFZ product from a specified path or downloads
it from the primary archive. Keep that new diagnostic outside the frozen inputs.
"""
import gzip,hashlib,argparse,os,urllib.request
from pathlib import Path
from datetime import date,datetime
import numpy as np
import pandas as pd
DIR=Path(__file__).resolve().parents[1]
DATA=Path(os.environ.get('AST_DATA',DIR.parents[1]/'data')).resolve()
EVENT='2026-02-10'
FILENAME='GFZ0OPSFIN_20260410000_01D_30S_CLK.CLK.gz'
URL='https://isdc-data.gfz.de/gnss/products/final/w2405/'+FILENAME
def parse(file,day):
    # Parse AS records by civil date on the GPS time scale, no interpolation.
    day0=date.fromisoformat(day)
    data=[]
    with gzip.open(file,'rt',errors='strict') as clk:
        for s in clk:
            if not s.startswith('AS E'):continue
            v=s.split()
            if date(*map(int,v[2:5]))!=day0:continue
            sod=int(v[5])*3600+int(v[6])*60+float(v[7])
            if not (0<=sod<86400) or sod%30:continue
            data.append((int(sod//30),v[1],float(v[9].replace('D','E'))*1e9))
    if not data:raise ValueError(f'No 30 s Galileo AS records for {day} in {file}')
    q=pd.DataFrame(data,columns=['epoch','prn','ns']).pivot(index='epoch',columns='prn',values='ns')
    return q.reindex(np.arange(2880)).replace([np.inf,-np.inf],np.nan)
def compare(day,gfz=None):
    start=datetime.fromisoformat(day)
    token=start.strftime('%Y%j')+'0000_01D_30S_CLK.CLK.gz'
    root=DATA/'raw/external_2026'
    paths={'CODE':root/('COD0MGXFIN_'+token),'GFZ':gfz or root/('GFZ0OPSFIN_'+token)}
    raw={k:parse(p,day) for k,p in paths.items()}
    meta=dict(date=day)
    for k,file in paths.items():
        meta[k+'_sha256']=hashlib.sha256(file.read_bytes()).hexdigest()
    if day!=EVENT:
        z=DATA/'processed/external_2026_matched'/(day.replace('-','')+'_galileo.npz')
        with np.load(z,allow_pickle=False) as npz:
            for key,x in raw.items():
                m=x[npz['satellites'].tolist()].values[1440:1920]
                y=m-m[:1]
                y-=y.mean(axis=1,keepdims=True)
                er=np.max(abs(y-npz[key+'_x'][:,:,0]))
                assert er<1e-6,(er,key,day)
                meta[key+'_max_4h_diff_ns']=er
    sats=sorted(set.intersection(*(set(q.dropna(axis=1).columns) for q in raw.values())))
    peers=[s for s in sats if s!='E14']
    if 'E14' not in sats or len(peers)<4:
        raise ValueError('E14 or peer coverage incomplete. No physical inference is possible.')
    meta['n']=len(sats)
    meta['peers']=' '.join(peers)
    z=pd.DataFrame({'end_GPST':pd.date_range(start,periods=2880,freq='30s')})
    for key,x in raw.items():
        d=x[sats].diff()
        z[key]=d.E14-d[peers].median(axis=1)
        for st,en in [(7,9),(10,12),(12,16)]:
            meta[f'{key}_{st}_{en}']=z[key].iloc[120*st+1:120*en].median()
        for k in [9*120+25,9*120+26,9*120+27]:
            meta[f'{key}_{z.end_GPST[k]:%H%M%S}']=z[key][k]
    z['difference_ns']=z.CODE-z.GFZ
    meta['median_abs_diff_ns']=z.difference_ns.abs().median()
    meta['median_abs_12_16_ns']=z.difference_ns.iloc[1441:1920].abs().median()
    return meta,z
def main():
    a=argparse.ArgumentParser(description=__doc__)
    mode=a.add_mutually_exclusive_group()
    mode.add_argument('--gfz',type=Path)
    mode.add_argument('--fetch-event',action='store_true')
    a.add_argument('--out',type=Path,default=DIR/'results')
    arg=a.parse_args()
    event=bool(arg.gfz or arg.fetch_event)
    out=(arg.out/'event_check' if event else arg.out)
    out.mkdir(exist_ok=True,parents=True)
    if event:
        path=arg.gfz
        if arg.fetch_event:
            path=out/FILENAME
            if not path.is_file():
                with urllib.request.urlopen(URL,timeout=60) as z:
                    binary=z.read(10000000)
                if not binary.startswith(b'\x1f\x8b') or len(binary)>=10000000: raise ValueError('Unexpected payload')
                tmp=path.with_suffix('.part')
                tmp.write_bytes(binary)
                parse(tmp,EVENT)
                tmp.replace(path)
        # The event-day GFZ final product omits E14. Compare all complete peers
        # without fabricating a missing target. Keep the six controls unchanged.
        import subprocess,sys
        code=DATA/'raw/external_2026'/FILENAME.replace('GFZ0OPSFIN','COD0MGXFIN')
        subprocess.run([sys.executable,'-B',str(DIR.parent/'event_day/compare.py'),
                        '--code',str(code),'--gfz',str(path),'--out',str(out/'comparison')],check=True)
    else:
        rows=[]
        for m in [1,3,5,7,9,10]:
            day=f'2026-{m:02d}-10'
            summary,x=compare(day)
            rows.append(summary)
        a=pd.DataFrame(rows)
        a.to_csv(out/'control_centres.csv',index=False)
        print(a[['date','n','CODE_12_16','GFZ_12_16','median_abs_12_16_ns']].to_string(index=False))
if __name__=='__main__':main()
