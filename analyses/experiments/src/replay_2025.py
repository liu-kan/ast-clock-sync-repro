"""Numerical reproduction of 2025 results using a separate scratch copy.

The design and protocol checks use the exact public files. Local products must
match *all* uncompressed non-metadata members. The two baseline task functions
receive the hashes of the new products. They still check them before each run.
No historical NPZ archive, registration, source file or re-run result is edited.
"""
import os,sys,json,shutil,argparse,hashlib,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from verify_inputs import REGISTRY,inside,sha,csvrows
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np
import pandas as pd

MODES=['matched','baseline','extension','extended']
KEY='day system scenario repetition network method'
def digest(f):return sha(f.read_bytes())
def prepare(public,data,out):
    copy=out/'working'
    copy.mkdir(exist_ok=True)
    for k in ('configs','src','baseline/experiment/src'):
        if (public/k).is_dir():
            shutil.copytree(public/k,copy/k,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.npz','*.pyc'))
    for k in ('data/raw/code_matched_prior_provenance.json','results/final_study/records.csv',
              'results/final_study/metrics.csv','results_summary/extension_summary.csv',
              'results/validation_selection/selection.json','results/validation_selection/verification.json'):
        dst=copy/k
        dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(public/k,dst)
    (copy/'results/matched_centers').mkdir(exist_ok=True)
    # Reproduce 2025 input entries after checking the per-member reference fingerprints.
    reg=json.loads(REGISTRY.read_text())
    counts={}
    for case in ('matched','final'):
        rows=csvrows(copy/f'configs/{case}_products.csv')
        for row in rows:
            key=row['file'].split('processed/')[-1]
            src=data/'processed'/key
            assert row['sha256']==reg[key]['container']
            old=reg[key]['members']
            new=inside(src)
            assert set(old)==set(new)
            diff=[k for k in new if new[k]!=old[k]]
            assert not diff or diff==['metadata_json.npy'],(key,diff)
            counts[key]=dict(identical_data_members=len(old)-1,metadata_changed=bool(diff),
                             reference_sha256=row['sha256'],local_sha256=digest(src))
            target=copy/row['file']
            target.parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(src,target)
            assert digest(target)==counts[key]['local_sha256']
    assert len(counts)==20
    return copy,counts

def init_worker(copy):
    sys.path[:0]=[str(copy/'src'),str(copy)]
    global F,C,X,A
    import run_final_study as F,run_matched_center_study as C,run_extension_study as X,run_reserved_2025_extended_methods as A
    for m in (F,C,X,A):assert Path(m.__file__).resolve().parent==copy/'src'
    A._init_w(str(copy/'data/processed/code_reserved'))

def schedule(mode,copy,counts):
    init_worker(copy)
    d,entries,_=F.context(False)
    if mode=='matched':
        p=C.protocol()
        for e in csvrows(copy/'configs/matched_products.csv'):
            e['sha256']=counts[e['file'].split('processed/')[-1]]['local_sha256']
            for case in d['scenarios']:
                if case['name'] in p['scenarios']:
                    for rep in range(p['repetitions']):yield e,case,rep,False
    elif mode=='baseline':
        for e in entries:
            e['sha256']=counts[e['file'].split('processed/')[-1]]['local_sha256']
            for case in d['scenarios']:
                for rep in range(case['repetitions_per_date_system']):yield e,case,rep,False,False
    else:
        if mode=='extension':
            X.check_contract()
            # Only the disposable copy uses paths and hashes of local products.
            import csv
            for e in entries:e['sha256']=counts[e['file'].split('processed/')[-1]]['local_sha256']
            with (copy/'configs/final_products.csv').open('w',encoding='utf-8-sig',newline='') as stream:
                writer=csv.DictWriter(stream,fieldnames=entries[0].keys())
                writer.writeheader()
                writer.writerows(entries)
            F.require_freeze()
        for e in entries:
            for c in d['scenarios']:
                yield e['date'],e['system'],c['name'],c['repetitions_per_date_system']

def scenario_task(design,task):
    # One complete scenario per job. Keep the original repetitions, seeds, dates and options.
    cases=[c for c in design['scenarios'] if c['name']==task[2]]
    assert len(cases)==1 and cases[0]['repetitions_per_date_system']==task[3]
    return {**design,'scenarios':cases}

def one(mode,task):
    if mode=='extended':
        full=A._G['design']
        try:
            A._G['design']=scenario_task(full,task)
            return A._run_shard(task[:2])
        finally:A._G['design']=full
    if mode=='extension':
        design=scenario_task(X.require_freeze(),task)
        config=json.loads((X.ROOT/'configs/dynamic_development_protocol.json').read_text(encoding='utf-8-sig'))
        return X._run_shard(design,config,None,{task[0].replace('-','')},{task[1]}),[]
    name,rows,status=(C if mode=='matched' else F).execute(task)
    folder=C.OUT if mode=='matched' else F.ROOT/'results/final_study'
    # Keep only metrics from these disposable replays, not multi-GB trajectory files.
    f=folder/name
    assert f.parent==folder and f.suffix=='.npz' and f.is_file()
    f.unlink()
    return rows,[]

def pair(frame,name,out,ref,key,n):
    path=out/(name+'.csv')
    frame.to_csv(path,index=False)
    def load(f):return pd.read_csv(f,float_precision='round_trip',low_memory=False).set_index(key.split()).sort_index()
    x,y=load(path),load(ref)
    assert len(x)==n and x.index.is_unique and x.index.equals(y.index),(name,x.shape,y.shape)
    assert set(x.columns)==set(y.columns),(name,set(x.columns)^set(y.columns))
    y=y[x.columns]
    assert x.isna().equals(y.isna()),name
    result=dict(rows=len(x),columns=len(x.columns)+x.index.nlevels,
                reference_sha256=digest(ref),different_numeric_columns={})
    idx=pd.Series(True,index=x.index)
    for k in x:
        a,b=x[k],y[k]
        if a.equals(b):continue
        if a.dtype.kind in 'iuf' and b.dtype.kind in 'iuf':
            error=(a-b).abs().fillna(0)
            if error.max():
                result['different_numeric_columns'][k]=dict(max_abs=float(error.max()),records=int((error>0).sum()))
                idx&=error==0
            np.testing.assert_allclose(a,b,atol=1e-11,rtol=1e-10,equal_nan=True,err_msg=f'{name} {k}')
        else:pd.testing.assert_series_equal(a,b,check_dtype=False,check_exact=True,obj=f'{name}/{k}')
    result['exact_numeric_rows']=int(idx.sum())
    return result


def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--public',type=Path,required=True,help='Clean reference checkout')
    p.add_argument('--data',type=Path,required=True,help='Contains processed/code_reserved and processed/matched_centers')
    p.add_argument('--out',type=Path,required=True,help='Dedicated external scratch directory')
    p.add_argument('--mode',choices=MODES,required=True)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    if not __debug__ or a.workers<1:raise ValueError('Enable assertions and supply positive workers')
    public,data,out,mode=a.public.resolve(),a.data.resolve(),a.out.resolve(),a.mode
    for other in [public,data,REGISTRY.parents[1]]:
        if out==other or out in other.parents or other in out.parents:
            raise ValueError('Choose a new scratch folder')
    out.mkdir(parents=True,exist_ok=True)
    run=out/'run.json'
    if any(out.iterdir()) and not (run.exists() and a.resume):raise FileExistsError('Use a fresh folder or --resume')
    sig=dict(mode=mode,data=str(data),public=str(public),inputs=digest(REGISTRY),
        sources={str(f.relative_to(public)):digest(f) for root in ['src','configs','baseline/experiment/src']
              for f in sorted((public/root).rglob('*')) if f.is_file() and f.suffix!='.pyc'})
    if run.exists():
        assert json.loads(run.read_text())==sig
    else:run.write_text(json.dumps(sig,indent=2))
    copy,inputs=prepare(public,data,out)
    tasks=list(schedule(mode,copy,inputs))
    assert len(tasks)==dict(matched=120,baseline=1200,extended=96,extension=96)[mode]
    work=out/'work'
    work.mkdir(exist_ok=True)
    def path(task):return work/(sha(json.dumps([mode,task],sort_keys=True).encode())+'.json')
    jobs=[t for t in tasks if not (a.resume and path(t).is_file())]
    print(len(jobs),'pending of',len(tasks),mode,flush=True)
    start=time.monotonic()
    with ProcessPoolExecutor(a.workers,initializer=init_worker,initargs=(copy,)) as pool:
        futures={pool.submit(one,mode,t):t for t in jobs}
        for n,future in enumerate(as_completed(futures),1):
            result=future.result()
            file=path(futures[future])
            if mode in ('matched','baseline'):
                assert len(result[0])==dict(matched=14,baseline=55)[mode]
            else:
                assert len(result[0])==(10 if mode=='extension' else 15)*futures[future][3]
                if mode=='extended':assert len(result[1])==5*8*3
            temp=file.with_suffix('.tmp')
            temp.write_text(json.dumps(result,default=lambda y:y.item()))
            temp.replace(file)
            if n%10==0 or n==len(jobs) or len(jobs)<13:
                print(n,'of',len(jobs),'in',round(time.monotonic()-start),'s',flush=True)
    rows,side=[],[]
    for t in tasks:
        x,y=json.loads(path(t).read_text())
        rows.extend(x)
        side.extend(y)
    info=dict(mode=mode,inputs=inputs,tasks=len(tasks))
    if mode=='extended':
        from run_external_2026_study import aggregate_summary
        key='network scenario method'
        for frame,name,n in [(rows,'extended_methods',120),(side,'aerospace_metrics',320)]:
            result=aggregate_summary(pd.DataFrame(frame),key.split())
            info[name]=pair(result,name,out,public/'results_summary'/('reserved_2025_'+name+'.csv'),key,n)
            info[name]['runs']=len(frame)
    else:
        case,n={'baseline':('final_study',66000),'matched':('matched_centers',1680),'extension':('extension_study',12000)}[mode]
        key=KEY if mode!='matched' else KEY.replace('network','center')
        frame=pd.DataFrame(rows)
        if mode=='extension' and 'not_attained' not in frame:frame['not_attained']=1-frame.offline_attained
        info['metrics']=pair(frame,mode,out,public/'results'/case/'metrics.csv',key,n)
    (out/'comparison.json').write_text(json.dumps(info,indent=2)+'\n')
    print('Verified',len(rows),mode,'outputs and',len(side),'additional metric records',flush=True)

if __name__=='__main__':run()
