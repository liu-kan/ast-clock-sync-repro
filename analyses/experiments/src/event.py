"""Timing, common-mode and coarse-grid checks for the 2026-02-10 input. All times GPST."""
from service import *
import gzip

def main(out):
    day='2026-02-10'
    key='20260410000'
    base=RAW/'external_2026'
    file=next(base.glob('COD*'+key+'*CLK.gz'))
    sp3=next(base.glob('COD*'+key+'*SP3.gz'))
    prod,_=inputs(day)
    start=datetime.fromisoformat(day)
    def epoch(t):
        return datetime(*map(int,t[:5]),int(float(t[5])))
    z=[]
    with gzip.open(file,'rt') as f:
        for line in f:
            if not line.startswith('AS E'):continue
            v=line.split()
            z.append((epoch(v[2:8]),v[1],float(v[9])*1e9))
    clk=pd.DataFrame(z,columns=['end','prn','phase_ns']).pivot(index='end',columns='prn',values='phase_ns')
    grid=pd.date_range(start,periods=2880,freq='30s')
    case=clk.reindex(grid)[prod['satellites'].tolist()]
    assert np.max(abs(case.to_numpy()[1440:1920]-prod['clock_product_ns']))<1e-6
    # A constant set of peers with complete CLK support. The median is computed per increment.
    case=case.dropna(axis=1)
    diff=case.diff()
    peer=diff.drop(columns='E14').median(axis=1)
    with gzip.open(sp3,'rt') as f:
        z=[]
        for line in f:
            if line.startswith('* '):now=epoch(line.split()[1:])
            if line.startswith('PE14 '):z.append((now,float(line.split()[4])*1e3))
    coarse=pd.Series(dict(z))
    coarse=coarse[(coarse.index>=grid[0])&(coarse.index<=grid[-1])]
    assert len(coarse)==288 and np.isfinite(coarse).all() and coarse.abs().max()<1e8
    nav=bp.nav_records(NAV,day)
    rec=bp.select(nav,'E14',start+timedelta(hours=12))
    alt=[r for r in nav if r['sat']=='E14' and r['src']&bp.INAV_BITS]
    meta=pd.DataFrame([dict(toc=str(r['toc']),tx=str(r['trans'] or ''),src=r['src'],iod=r['iod'],
                        health=r['health'],af1_ns_per_step=r['af'][1]*30e9,af2_s_per_s2=r['af'][2],
                        used=int(r==rec)) for r in alt])
    print('retained, peer n',len(prod['satellites']),len(case.columns)-1)
    print('I/NAV',len(alt),'selected',rec)
    print(meta[meta.toc.str.contains(' [01][890]:| 1[12]:')].head(7))
    pred=pd.Series(bp.clock_ns(rec,grid.to_pydatetime()),index=grid)
    df=pd.DataFrame(dict(E14=diff.E14,E11=diff.E11,peer=peer,E14_vs_peers=diff.E14-peer,
                E11_vs_peers=diff.E11-peer,prior=pred.diff(),residual=diff.E14-pred.diff(),
                sp3_mean_per_step=coarse.diff()/10,clk_mean_per_step=case.E14.reindex(coarse.index).diff()/10))
    print(df.loc['2026-02-10 09:12:30':'2026-02-10 09:13:30'].iloc[:,:7].to_string())
    print(df.loc['2026-02-10 09:10:00':'2026-02-10 09:20:00'].dropna().iloc[:,7:].to_string())
    result=[]
    for a,b in [(7,9),(10,12),(12,16),(16,18)]:
        seg=df[(df.index>start+timedelta(hours=a))&(df.index<start+timedelta(hours=b))]
        stats=seg[['E14','E11','peer','E14_vs_peers','E11_vs_peers','prior','residual']].median()
        result.append(dict(start_h=a,end_h=b,peers=len(case.columns)-1,n=len(seg),**stats))
    print(pd.DataFrame(result).round(5).to_string(index=False))
    out.mkdir(exist_ok=True,parents=True)
    df.to_csv(out/'event_steps.csv',index_label='end_GPST')
    pd.DataFrame(result).to_csv(out/'event_windows.csv',index=False)
    meta.to_csv(out/'event_records.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    main(p.parse_args().out.resolve())
