"""Run selected S21 and S22 cases unchanged and retain post-epoch-239 phase errors."""
import argparse
import csv
import lzma
import hashlib
import json
import os
import sys
import time
from multiprocessing import get_context
from pathlib import Path

for var in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[var]='1'
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'src'))
from run_panels import (DATES, R, rp, PROC, RAW, NAV, DIR, np, init, seed_day,
                        observe, transmit, ramp_data, PATTERNS, deepcopy)
from increments import replay

H=(5,15,30)
SCALE=0.08339102379953801
KEY=['date','rep','arm','pattern','A']
# Every imposed magnitude uses both signs and all three spatial patterns.
AMPS=(4,8,12,16,20,24)
ARMS=['raw','raw_H1','frozen','frozen_H1','E14','E11','screen','T1',
      *[f'ramp{a}{s}' for a in AMPS for s in ('','_H1')],
      'T2_normal','long_normal','T2_clock_jump','long_clock_jump','T2_storm_100','long_storm_100']
D={
    'raw':'Full roster, raw, Full', 'raw_H1':'Full roster, raw, H1',
    'frozen':'Full roster, fixed, Full', 'frozen_H1':'Full roster, fixed, H1',
    'E14':'Prior on E14 only', 'E11':'Prior on E11 only',
    'screen':'Screened, T0, Full', 'T1':'Screened, T1/1, Full'}
for x in AMPS:
    for method in ('','_H1'):
        D[f'ramp{x}'+method]=f'Imposed ±{x}, '+('H1' if method else 'Full')
for sc,name in [('normal','nominal'),('clock_jump','step'),('storm_100','mixed')]:
    for pref,label in [('T2_','original'),('long_','3–20')]:
        D[pref+sc]=f'T2/1, {name}, '+label

def phase(raw,mask,h1):
    g=R._G
    sc,cfg=g['scale'],g['cfg']
    obs=dict(ij=raw['ij'],available=mask,z=np.where(mask,raw['z']/sc,np.nan),
             sigma=np.where(mask,raw['sigma']/sc,np.nan),time_s=raw['time_s'],
             hw=np.zeros_like(raw['sigma']),geom=np.zeros_like(raw['sigma']))
    if h1:
        cfg=deepcopy(cfg)
        cfg['algorithm']['history_rate']=0.
    extra=R.orig_run(obs,cfg,'ea_adts')
    if h1:
        assert np.all(extra['history_final']==1.)
    return extra['estimate']*sc

def isolated(raw,day,prn):
    names=list(raw['satellites'])
    path=PROC/rp.FOLDER[day]/(day.replace('-','')+'_galileo.npz')
    with np.load(path,allow_pickle=False) as f:
        sod=f['gps_seconds_of_day']
        assert np.array_equal(sod,43200+raw['time_s'])
        pr,meta=rp.bp.prior(rp.bp.nav_records(NAV,day),[],day,names,sod,'frozen')
        assert meta[prn].get('source') and np.isfinite(pr[:,names.index(prn)]).all()
        pr[:,np.array(names)!=prn]=0.
        x=rp.bp.residual_x(f['clock_product_ns'],pr)
    i,j=raw['ij']
    delta=x[:,:,0]-raw['x'][:,:,0]
    return dict(raw,x=x,z=raw['z']+(delta[:,i]-delta[:,j]))

def task(args):
    day,rep,wd,resume=args
    file=wd/f'{day}_{rep}.csv'
    if file.is_file() and resume:
        return file
    rows=[]
    def add(name,a,state,pattern='',amp=0):
        assert name in ARMS
        error=state[:,:,0]-a['x'][:,:,0]
        rmse=np.sqrt(np.mean((error-error.mean(axis=1,keepdims=True))**2,axis=1))
        assert np.array_equal(a['time_s'],np.arange(480)*30.) and np.isfinite(rmse).all()
        rows.append([day,rep,name,pattern,amp,*rmse[240:].tolist()])
    cfg=R._G['cfg']
    assert R._G['scale']==SCALE and cfg['metrics']['hold_steps']==15 and cfg['metrics']['tail_steps']==100
    assert cfg['metrics']['threshold_ns']==2. and cfg['fault']['epoch_s']==7200.
    for variant in ('raw','frozen'):
        p=rp.product_variant(day,'galileo',variant,PROC,RAW,NAV)[0]
        a=rp.construct_observations(cfg,seed_day(day),R._G['scenarios']['normal'],rep,p)
        for h1 in (False,True):
            add(variant+('_H1' if h1 else ''),a,phase(a,a['available'],h1))
        if variant=='raw':
            for prn in ('E14','E11'):
                c=isolated(a,day,prn)
                add(prn,c,phase(c,c['available'],False))
    for scenario in ('normal','clock_jump','storm_100'):
        a,du=observe(day,scenario,rep,'frozen')
        if scenario=='normal':
            mask=transmit(day,a,du,'T0_geometry')['available']
            add('screen',a,phase(a,mask,False))
            add('T1',a,phase(a,transmit(day,a,du,'T1_cap1')['available'],False))
            for A in (s*v for v in AMPS for s in (-1,1)):
                for pattern in PATTERNS:
                    c=ramp_data(a,DATES.index(day),A,pattern)[0]
                    for h1 in (False,True):
                        tag='ramp'+str(abs(A))+('_H1' if h1 else '')
                        add(tag,c,phase(c,mask,h1),pattern,A)
        states,_=replay(a,transmit(day,a,du,'T2_cap1')['available'])
        add('T2_'+scenario,a,states[0])
        add('long_'+scenario,a,states[3])
    assert len(rows)==86
    with file.with_suffix('.part').open('w',newline='') as f:
        csv.writer(f,lineterminator='\n').writerows(rows)
    file.with_suffix('.part').replace(file)
    return file

def save(path,header,rows):
    opener=lzma.open if path.suffix=='.xz' else open
    with opener(path,'wt',encoding='utf-8',newline='') as f:
        cw=csv.writer(f,lineterminator='\n')
        cw.writerow(header)
        cw.writerows(rows)

def summarise(files,out):
    rows=[]
    for file in sorted(files):
        with file.open() as f:
            rows.extend(csv.reader(f))
    assert len(rows)==8256
    save(out/'errors.csv.xz',KEY+['k'+str(k) for k in range(240,480)],rows)
    arr=np.array([r[5:] for r in rows],float)
    scores={h:np.lib.stride_tricks.sliding_window_view(arr,h,axis=1).max(2).min(1) for h in H}
    v=np.array([x[2] for x in rows])
    assert set(v)==set(ARMS)
    save(out/'scores.csv',KEY+['tail_ns']+['peak_'+str(h) for h in H],
         (r[:5]+[arr[j,-100:].mean().item()]+[scores[h][j].item() for h in H] for j,r in enumerate(rows)))
    levels=[(m,h) for m in (1,2,4) for h in H]
    save(out/'summary.csv',['arm','name','n']+[f't{m}_h{h}' for m,h in levels],
         ([arm,D[arm],(v==arm).sum()]+[(scores[h][v==arm]<=m*SCALE).sum() for m,h in levels] for arm in ARMS))

def main():
    import check
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--results',type=Path,default=DIR/'results')
    ap.add_argument('--resume',action='store_true')
    a=ap.parse_args()
    out=a.out.resolve()
    assert out!=HERE and out!=a.results.resolve() and __debug__ and a.workers>0
    tmp=out/'work'
    tmp.mkdir(exist_ok=True,parents=True)
    init()
    assert not R.frozen_source_mismatches(R._G['freeze'])
    fp=hashlib.sha256()
    for p in sorted((HERE.parent/'src').glob('*.py'))+[Path(__file__),PROC,NAV,RAW,rp.__file__]:
        path=Path(p).resolve()
        if path.is_file():
            fp.update(path.read_bytes())
        fp.update(str(path).encode('utf-8'))
    sig=tmp/'run.sha256'
    if a.resume and any(tmp.iterdir()):
        assert sig.read_text()==fp.hexdigest(),'Use a fresh output path for a different design'
    sig.write_text(fp.hexdigest())
    t=time.monotonic()
    jobs=[(day,rep,tmp,a.resume) for day in DATES for rep in range(3)]
    files=[]
    with get_context('fork' if os.name=='posix' else 'spawn').Pool(a.workers,initializer=init) as pool:
        for k,f in enumerate(pool.imap_unordered(task,jobs),1):
            files.append(f)
            if k%4==0:
                print(f'{k} of {len(jobs)} in {time.monotonic()-t:.0f} s',flush=True)
    summarise(files,out)
    receipt=check.verify(out,a.results)
    (out/'report.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(receipt)

if __name__=='__main__':
    main()
